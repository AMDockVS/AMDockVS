"""ID-ordered pages of typed molecules using the Strata container and shard indexes."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import accumulate
import json

import pyarrow.compute as pc

from ms_flow.core.data import catalog, container
from ms_flow.strata import active_role_overrides, is_entity_id, pack_entity_id, unpack_entity_id

from amdockvs.project.molecule_scan import page_state, visibility_state_matches
from amdockvs.project.strata_store import (
    MOLECULE_COLLECTIONS, MOLECULE_STATE_SCHEMA, ROLE_LIGAND, ROLE_RECEPTOR, StrataMoleculeStore,
)


PAGE_FILTER_FIELDS = frozenset(("is_ligand", "is_receptor", "usage_class", "excluded"))


class MoleculePageIndex:
    """Id-ordered pages over every shard of the active molecule versions.

    Import parts commit in completion order, so a container's shards are disjoint but not sorted:
    the index sorts all shards by their id bounds (from the shard metas; no data is read).
    """

    def __init__(self, store, filters):
        self.store, self.filters = store, filters
        self.roles = active_role_overrides(store.db)
        self.shard_counts: dict[tuple[int, int], int] = {}
        self._keeps: dict[tuple, bool] = {}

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
                for entry in entries[:row["n_rows"]]:
                    if entry["retired"]:
                        continue
                    summary = json.loads(entry["meta"] or "{}")
                    if "facets" not in summary:
                        return None
                    shards.append((summary["first_id"], summary["last_id"], row["id"], row["path"], info,
                                   entry, instance._count(summary["facets"]), summary["facets"]))
        shards.sort(key=lambda item: item[0])
        if any(a[1] >= b[0] for a, b in zip(shards, shards[1:])):
            return None
        instance.shards = instance._apply_changes(shards)
        instance.last_ids = [item[1] for item in instance.shards]
        instance.ends = list(accumulate(item[6] for item in instance.shards))
        instance.total = instance.ends[-1] if instance.ends else 0
        return instance

    def _apply_changes(self, shards):
        fields = sorted({"usage_class", "excluded"} & self.filters.keys())
        indexes = {"usage_class": 1, "excluded": 2}
        first_facet = next((facet for shard in shards for facet in shard[-1]), None)
        baseline = {field: first_facet[indexes[field]] for field in fields} if first_facet is not None else {}
        uniform = all(facet[indexes[field]] == value
                      for shard in shards for facet in shard[-1] for field, value in baseline.items())
        if uniform and visibility_state_matches(self.store, baseline):
            state = deleted = None
        else:
            state, deleted = page_state(self.store, fields, sort_ids=True)
        state_ids = state["id"].to_numpy() if state is not None and fields else ()
        gone_ids = deleted.to_numpy() if deleted is not None else ()
        logical_roles = {}
        role_changes = defaultdict(set)
        if {"is_ligand", "is_receptor"} & self.filters.keys():
            for identifier, mask in self.roles.items():
                if is_entity_id(identifier):  # sidecars written before sequential-id keys
                    cid, shard, _ = unpack_entity_id(identifier)
                    role_changes[cid].add(shard)
                else:
                    logical_roles[identifier] = mask
        role_ids = sorted(logical_roles)
        visible = []
        for first, last, cid, path, info, entry, count, facets in shards:
            lo, hi = bisect_left(state_ids, first), bisect_right(state_ids, last)
            gone_lo = bisect_left(gone_ids, first)
            role_lo = bisect_left(role_ids, first)
            has_deletion = gone_lo < len(gone_ids) and gone_ids[gone_lo] <= last
            has_role = (
                (role_lo < len(role_ids) and role_ids[role_lo] <= last)
                or entry["shard"] in role_changes.get(cid, ())
            )
            local = state.slice(lo, hi - lo) if lo < hi else None
            if has_deletion or has_role or self._changes_visibility(local, facets):
                gone = deleted.slice(gone_lo, bisect_right(gone_ids, last) - gone_lo) if has_deletion else None
                dense = not entry["n_dropped"] and last - first + 1 == entry["n_records"]
                if len(facets) == 1 and not has_role and dense:
                    count = self._count_uniform(count, facets[0][0], local, gone)
                else:
                    roles = {mid: logical_roles[mid] for mid in role_ids[role_lo:bisect_right(role_ids, last)]}
                    if entry["shard"] in role_changes.get(cid, ()):
                        start = pack_entity_id(cid, entry["shard"], 0)
                        for identifier in range(start, start + entry["n_records"] + entry["n_dropped"]):
                            if identifier in self.roles:
                                roles[identifier] = self.roles[identifier]
                    count = sum(table.num_rows for table in self._filtered(
                        [(cid, path, info, [entry])], columns=tuple(self.filters),
                        overlays=(local, gone, roles),
                    ))
                self.shard_counts[(cid, entry["shard"])] = count
            if count:
                visible.append((first, last, cid, path, info, entry, count))
        return visible

    def _changes_visibility(self, state, facets):
        if state is None:
            return False
        if len(facets) != 1:
            return True
        _, usage, excluded, _ = facets[0]
        return any(
            pc.any(pc.fill_null(pc.not_equal(state[name], value), True)).as_py()
            for name, value in (("usage_class", usage), ("excluded", excluded))
            if name in state.column_names
        )

    def _count_uniform(self, base_count, role, state, deleted):
        # Every ID in this interval belongs to this shard. State rows replace its common facet.
        edited = state.num_rows if state is not None else 0
        if base_count:
            base_count -= edited + (len(deleted) if deleted is not None else 0)
        if not edited:
            return base_count
        for name, flag in (("is_ligand", ROLE_LIGAND), ("is_receptor", ROLE_RECEPTOR)):
            if name in self.filters and bool(role & flag) != self.filters[name]:
                return base_count
        mask = None
        for name in ("usage_class", "excluded"):
            if name in self.filters:
                matches = pc.equal(state[name], self.filters[name])
                mask = matches if mask is None else pc.and_(mask, matches)
        added = edited if mask is None else (pc.sum(mask).as_py() or 0)
        return base_count + added

    def _count(self, facets) -> int:
        # Called once per shard (hundreds of thousands on a big library) from a reader thread that
        # shares the GIL with the GUI: the few distinct facets are judged once each.
        keep, total = self._keeps, 0
        for mask, usage, excluded, count in facets:
            key = (mask, usage, excluded)
            matches = keep.get(key)
            if matches is None:
                matches = keep[key] = self._matches(*key)
            if matches:
                total += count
        return total

    def _matches(self, mask, usage, excluded) -> bool:
        return all(
            value == expected for field, value in (
                ("is_ligand", bool(mask & ROLE_LIGAND)),
                ("is_receptor", bool(mask & ROLE_RECEPTOR)),
                ("usage_class", usage),
                ("excluded", excluded),
            ) if (expected := self.filters.get(field)) is not None
        )

    def _filtered(self, sources, columns=None, overlays=None):
        if overlays is None:
            def overlays(ids, _entities):
                return (*page_state(self.store, MOLECULE_STATE_SCHEMA.names, ids=ids.to_pylist()), self.roles)

        for table in self.store._molecule_batches(sources=sources, include_excluded=True,
                                                  columns=columns, overlays=overlays, derive_ro5=columns is None):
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
