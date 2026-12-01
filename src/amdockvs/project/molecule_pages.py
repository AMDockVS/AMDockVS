"""ID-ordered pages of typed molecules using the Strata container and shard indexes."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import replace
from itertools import accumulate
import json

import pyarrow.compute as pc

from ms_flow.core.data import catalog, container
from ms_flow.strata import active_role_overrides, is_entity_id, unpack_entity_id

from amdockvs.project.strata_store import MOLECULE_COLLECTIONS, ROLE_LIGAND, ROLE_RECEPTOR, StrataMoleculeStore


PAGE_FILTER_FIELDS = frozenset(("is_ligand", "is_receptor", "usage_class", "excluded"))


class MoleculePageIndex:
    """The files' counts are in the project catalog. A page opens only its files' shard indexes."""

    def __init__(self, store, filters):
        self.store, self.filters = store, filters
        self.overlays = (*store._state_map(), active_role_overrides(store.db))
        self.shard_counts: dict[tuple[int, int], int] = {}

    @classmethod
    def open(cls, project, filters):
        store = StrataMoleculeStore(project)
        instance = cls(store, filters)
        files = []
        for role, _ in MOLECULE_COLLECTIONS.values():
            version = catalog.active_version_id(project, role)
            if version is None:
                continue
            spec = catalog.shard_spec(role=role, generation_id=version)
            spec = replace(spec, fields=(*spec.fields, "summary_json"))
            for row in catalog.files(project, spec):
                if not row["n_records"]:
                    continue
                if (not row["summary_json"] or row["n_retired"] or row["location"]
                        or row["status"] not in catalog.READABLE):
                    return None
                summary = json.loads(row["summary_json"])
                files.append((summary["first_id"], summary["last_id"], row, instance._count(summary["facets"])))
        files.sort(key=lambda item: item[0])
        if any(a[1] >= b[0] for a, b in zip(files, files[1:])):
            return None
        instance.files = instance._apply_changes(files)
        instance.last_ids = [item[1] for item in instance.files]
        instance.ends = list(accumulate(item[3] for item in instance.files))
        instance.total = instance.ends[-1] if instance.ends else 0
        return instance

    def _apply_changes(self, files):
        # Recount only shards where a delta can change membership in the requested view.
        state, deleted, roles = self.overlays
        changes = set(deleted.to_pylist()) if deleted is not None else set()
        if state is not None and {"usage_class", "excluded"} & self.filters.keys():
            changes.update(state["id"].to_pylist())
        role_changes = defaultdict(set)
        if {"is_ligand", "is_receptor"} & self.filters.keys():
            for identifier in roles:
                if is_entity_id(identifier):  # sidecars written before sequential-id keys
                    cid, shard, _ = unpack_entity_id(identifier)
                    role_changes[cid].add(shard)
                else:
                    changes.add(identifier)
        changes = sorted(changes)
        visible = []
        for first, last, file, count in files:
            cid, path = file["id"], file["path"]
            start = bisect_left(changes, first)
            if (start < len(changes) and changes[start] <= last) or cid in role_changes:
                info, entries = container.read_index(path)
                touched = []
                for entry in entries:
                    summary = json.loads(entry["meta"])
                    at = bisect_left(changes, summary["first_id"], lo=start)
                    if ((at < len(changes) and changes[at] <= summary["last_id"])
                            or entry["shard"] in role_changes.get(cid, ())):
                        touched.append((entry, self._count(summary["facets"])))
                for entry, old_count in touched:
                    new_count = sum(table.num_rows for table in self._filtered(
                        [(cid, path, info, [entry])], columns=tuple(self.filters),
                    ))
                    self.shard_counts[(cid, entry["shard"])] = new_count
                    count += new_count - old_count
            if count:
                visible.append((first, last, file, count))
        return visible

    def _count(self, facets) -> int:
        return sum(count for mask, usage, excluded, count in facets if all(
            value == expected for field, value in (
                ("is_ligand", bool(mask & ROLE_LIGAND)),
                ("is_receptor", bool(mask & ROLE_RECEPTOR)),
                ("usage_class", usage),
                ("excluded", excluded),
            ) if (expected := self.filters.get(field)) is not None
        ))

    def _shard_count(self, cid, entry, summary):
        count = self.shard_counts.get((cid, entry["shard"]))
        return self._count(summary["facets"]) if count is None else count

    def _filtered(self, sources, columns=None):
        for table in self.store._molecule_batches(sources=sources, include_excluded=True,
                                                  columns=columns, overlays=self.overlays):
            mask = None
            for field, value in self.filters.items():
                matches = pc.equal(table[field], value)
                mask = matches if mask is None else pc.and_(mask, matches)
            yield table if mask is None else table.filter(mask)

    def offset_after(self, identifier: int) -> int:
        at = bisect_right(self.last_ids, identifier)
        offset = self.ends[at - 1] if at else 0
        if at == len(self.files):
            return offset
        first, _, file, _ = self.files[at]
        if identifier < first:
            return offset
        info, entries = container.read_index(file["path"])
        for entry in entries:
            summary = json.loads(entry["meta"])
            if summary["last_id"] <= identifier:
                offset += self._shard_count(file["id"], entry, summary)
            elif summary["first_id"] <= identifier:
                for table in self._filtered([(file["id"], file["path"], info, [entry])]):
                    offset += pc.sum(pc.less_equal(table["id"], identifier)).as_py() or 0
                break
            else:
                break
        return offset

    def page(self, offset: int, size: int) -> list[dict] | None:
        if offset >= self.total:
            return []
        at = bisect_right(self.ends, offset)
        skip = offset - (self.ends[at - 1] if at else 0)
        sources = []
        available = 0
        leading = 0
        for position in range(at, len(self.files)):
            _, _, file, _ = self.files[position]
            info, entries = container.read_index(file["path"])
            wanted = []
            for entry in entries:
                count = self._shard_count(file["id"], entry, json.loads(entry["meta"]))
                if count <= skip:
                    skip -= count
                    continue
                if not available:
                    leading = skip
                wanted.append(entry)
                available += count - skip
                skip = 0
                if available >= size:
                    break
            if wanted:
                sources.append((file["id"], file["path"], info, wanted))
            if available >= size:
                break

        rows = []
        remaining = size
        for table in self._filtered(sources):
            used = min(leading, table.num_rows)
            leading -= used
            page = table.slice(used, remaining)
            rows.extend(page.to_pylist())
            remaining -= page.num_rows
            if not remaining:
                break
        return rows if len(rows) == min(size, max(0, self.total - offset)) else None
