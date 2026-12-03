"""ID-ordered pages of typed molecules using the Strata container and shard indexes."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import accumulate
import json

import pyarrow.compute as pc

from ms_flow.core.data import catalog, container
from ms_flow.strata import active_role_overrides, is_entity_id, unpack_entity_id

from amdockvs.project.strata_store import MOLECULE_COLLECTIONS, ROLE_LIGAND, ROLE_RECEPTOR, StrataMoleculeStore


PAGE_FILTER_FIELDS = frozenset(("is_ligand", "is_receptor", "usage_class", "excluded"))


class MoleculePageIndex:
    """Id-ordered pages over every shard of the active molecule versions.

    Import parts commit in completion order, so a container's shards are disjoint but not sorted:
    the index sorts all shards by their id bounds (from the shard metas; no data is read).
    """

    def __init__(self, store, filters):
        self.store, self.filters = store, filters
        self.overlays = (*store._state_map(), active_role_overrides(store.db))
        self.shard_counts: dict[tuple[int, int], int] = {}

    @classmethod
    def open(cls, project, filters):
        store = StrataMoleculeStore(project)
        instance = cls(store, filters)
        shards = []
        # ponytail: reads every container index (~130k shard metas at 33M); persist a sorted
        # shard list per version if opening the table gets slow.
        for role, _ in MOLECULE_COLLECTIONS.values():
            version = catalog.active_version_id(project, role)
            if version is None:
                continue
            for row in catalog.files(project, catalog.shard_spec(role=role, generation_id=version)):
                if not row["n_records"]:
                    continue
                if row["location"] or row["status"] not in catalog.READABLE:
                    return None
                info, entries = container.read_index(row["path"])
                for entry in entries:
                    if entry["retired"]:
                        continue
                    summary = json.loads(entry["meta"] or "{}")
                    if "facets" not in summary:
                        return None
                    shards.append((summary["first_id"], summary["last_id"], row["id"], row["path"], info,
                                   entry, instance._count(summary["facets"])))
        shards.sort(key=lambda item: item[0])
        if any(a[1] >= b[0] for a, b in zip(shards, shards[1:])):
            return None
        instance.shards = instance._apply_changes(shards)
        instance.last_ids = [item[1] for item in instance.shards]
        instance.ends = list(accumulate(item[6] for item in instance.shards))
        instance.total = instance.ends[-1] if instance.ends else 0
        return instance

    def _apply_changes(self, shards):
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
        for first, last, cid, path, info, entry, count in shards:
            at = bisect_left(changes, first)
            if (at < len(changes) and changes[at] <= last) or entry["shard"] in role_changes.get(cid, ()):
                count = sum(table.num_rows for table in self._filtered(
                    [(cid, path, info, [entry])], columns=tuple(self.filters),
                ))
                self.shard_counts[(cid, entry["shard"])] = count
            if count:
                visible.append((first, last, cid, path, info, entry, count))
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
        if at == len(self.shards):
            return offset
        first, _, cid, path, info, entry, _ = self.shards[at]
        if identifier >= first:
            for table in self._filtered([(cid, path, info, [entry])]):
                offset += pc.sum(pc.less_equal(table["id"], identifier)).as_py() or 0
        return offset

    def page(self, offset: int, size: int) -> list[dict] | None:
        if offset >= self.total:
            return []
        at = bisect_right(self.ends, offset)
        leading = offset - (self.ends[at - 1] if at else 0)
        sources = []
        available = -leading
        for _, _, cid, path, info, entry, count in self.shards[at:]:
            sources.append((cid, path, info, [entry]))
            available += count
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
