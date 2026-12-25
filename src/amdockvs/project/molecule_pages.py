"""ID-ordered pages of typed molecules using the Strata container and shard indexes."""
from __future__ import annotations

from collections import defaultdict
from functools import cached_property

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from ms_flow.strata import IdSet, ShardPages, Table, active_exclusions, active_role_overrides, is_entity_id, pack_entity_id, unpack_entity_id
from ms_flow.table_reads import PageCache

from amdockvs.project import molecule_marks
from amdockvs.project.strata_store import (
    HAS, MOLECULE_COLLECTIONS, ROLE_LIGAND, ROLE_RECEPTOR, STATE_GROUP_OF,
    StrataMoleculeStore, state_batches, state_overlay,
)


_VISIBILITY: dict = {}  # (project, baseline) -> (state version, visibility_state_matches)
_overlap_pages = PageCache()
_COUNTS: dict = {}  # (project, filters, molecule files, state version) -> (cuts, roles, total)


def visibility_state_matches(store, baseline):
    """Stream the overlay and check whether its visibility fields agree with a common base facet.
    Remembered per project and baseline. While a job appends state writes (a prep run publishing
    every few seconds), a True is carried forward by checking only the rows written since, so the
    answer stays exact without re-reading the whole overlay at every publish."""
    if store.db.publication is not None:
        return _visibility_state_matches(store, baseline)
    key = (str(store.db.db_path), tuple(sorted(baseline.items())))
    version = store.state.version()
    known = _VISIBILITY.get(key)
    if known is not None and known[0] == version:
        return known[1]
    written = store.state.written_since(known[0], list(baseline)) if known is not None and known[1] else None
    if written is not None:
        matches = not written or _visibility_state_matches(store, baseline, ids=written)
    else:
        matches = _visibility_state_matches(store, baseline)
    if len(_VISIBILITY) >= 64:  # ponytail: wholesale reset, an LRU if many projects stay open
        _VISIBILITY.clear()
    _VISIBILITY[key] = version, matches
    return matches


def _visibility_state_matches(store, baseline, *, ids=None):
    if store.state.deleted():
        return False
    for batch in state_batches(store.state, list(baseline), ids=ids):
        for name, value in baseline.items():
            differs = pc.fill_null(pc.not_equal(batch[name], value), True)
            if pc.any(pc.and_(batch[HAS + STATE_GROUP_OF[name]], differs)).as_py():
                return False
    return True


PAGE_FILTER_FIELDS = frozenset(("is_ligand", "is_receptor", "usage_class", "excluded", "molecule_type"))


class MoleculePageIndex(ShardPages):
    """Id-ordered pages over every shard of the active molecule versions.

    Import parts commit in completion order, so a container's shards are disjoint but not sorted:
    the index sorts all shards by their id bounds (from the shard metas; no data is read). Shards
    are kept as parallel arrays (position k in id order); a shard's index entry is built only when
    a page reads it.
    """

    def __init__(self, store, filters):
        super().__init__()
        self.store, self.filters = store, filters
        # molecule_type picks the collections; the rows are filtered on the rest.
        self.row_filters = {field: value for field, value in filters.items() if field != "molecule_type"}
        self.roles = active_role_overrides(store.db)
        self._keeps: dict[tuple, bool] = {}

    @classmethod
    def count(cls, project, filters) -> int | None:
        """``open(...).total``, remembered until what it reads changes: the molecule files, the
        state overlay, the cuts or the role overrides. Not keyed by `change_stamp`: a docking run
        publishes every few seconds without touching molecules."""
        store = StrataMoleculeStore(project)
        if store.db.publication is not None:
            index = cls.open(project, filters)
            return None if index is None else index.total
        files = tuple(tuple(sorted(row.items())) for _mtype, (role, _) in MOLECULE_COLLECTIONS.items()
                      for row in Table.versioned(project, role).files())
        key = (str(store.db.db_path), tuple(sorted(filters.items())), files, store.state.version())
        cuts, roles = active_exclusions(project), active_role_overrides(project)
        known = _COUNTS.get(key)
        # The same cut union object means the same cut files (`active_exclusions` keeps it per key).
        if known is not None and (known[0] is cuts or not (known[0].parts or cuts.parts)) and known[1] == roles:
            return known[2]
        index = cls.open(project, filters)
        if index is None:
            return None
        if len(_COUNTS) >= 64:  # ponytail: wholesale reset, an LRU if many filters stay in use
            _COUNTS.clear()
        _COUNTS[key] = cuts, roles, index.total
        return index.total

    @classmethod
    def open(cls, project, filters):
        wanted_type = filters.get("molecule_type")
        if wanted_type is not None and wanted_type not in MOLECULE_COLLECTIONS:
            return None  # "unknown" and the like live inside the small-molecule collection: rows decide
        store = StrataMoleculeStore(project)
        instance = cls(store, filters)
        files = (row for mtype, (role, _) in MOLECULE_COLLECTIONS.items()
                 if wanted_type is None or mtype == wanted_type
                 for row in Table.versioned(project, role).files())
        loaded = instance._load_shards(files, instance._count, allow_overlaps=True)
        if loaded is None:
            return None
        shards, facets = loaded
        instance._set_shards(instance._apply_changes(shards, facets) if facets else shards)
        if np.any(shards["last"][:-1] >= shards["first"][1:]):
            return _overlap_pages.index(project, project.change_stamp(), tuple(sorted(filters.items())),
                                        lambda: _MoleculeIdPages(instance, instance.ids_for_overlapping_shards()))
        return instance

    def ids_for_overlapping_shards(self):
        """Read IDs only from ranges that cannot be represented as dense, visible shards."""
        shards = self._shards
        first, last = shards["first"], shards["last"]
        n = shards["n_records"]
        whole = (shards["count"] == n) & (last - first + 1 == n) & (shards["n_dropped"] == 0)
        lo, hi = int(first[0]), int(last.max()) + 1
        visible = np.zeros(hi - lo, dtype=bool)
        for start, end in zip(first[whole], last[whole]):
            visible[start - lo:end - lo + 1] = True
        read = np.flatnonzero(~whole & (shards["count"] > 0))
        for batch in self._scan(self._sources(read), columns=()):
            visible[batch["id"].to_numpy() - lo] = True
        return IdSet.from_mask(visible, lo)

    def _apply_changes(self, shards, facets):
        fields = sorted({"usage_class"} & self.filters.keys())
        indexes = {"usage_class": 1}
        used = [facets[code] for code in np.unique(shards["facet"])]
        first_facet = next((facets[code][0] for code in shards["facet"] if facets[code]), None)
        baseline = {field: first_facet[indexes[field]] for field in fields} if first_facet is not None else {}
        uniform = all(facet[indexes[field]] == value
                      for listed in used for facet in listed for field, value in baseline.items())
        if uniform and visibility_state_matches(self.store, baseline):
            state = deleted = None
        else:
            state, deleted = state_overlay(self.store.state, fields)
        state_ids = state["id"].to_numpy() if state is not None and fields else np.zeros(0, np.int64)
        gone_ids = deleted.to_numpy() if deleted is not None else np.zeros(0, np.int64)
        logical_roles = {}
        role_changes = defaultdict(set)
        if {"is_ligand", "is_receptor"} & self.filters.keys():
            for identifier, mask in self.roles.items():
                if is_entity_id(identifier):  # sidecars written before sequential-id keys
                    cid, shard, _ = unpack_entity_id(identifier)
                    role_changes[cid].add(shard)
                else:
                    logical_roles[identifier] = mask
        role_ids = np.array(sorted(logical_roles), dtype=np.int64)
        first, last = shards["first"], shards["last"]
        lo, hi = np.searchsorted(state_ids, first, "left"), np.searchsorted(state_ids, last, "right")
        gone_lo, gone_hi = np.searchsorted(gone_ids, first, "left"), np.searchsorted(gone_ids, last, "right")
        role_lo, role_hi = np.searchsorted(role_ids, first, "left"), np.searchsorted(role_ids, last, "right")
        sidecar_role = np.zeros(len(first), dtype=bool)
        for cid, numbers in role_changes.items():
            sidecar_role |= (shards["cid"] == cid) & np.isin(shards["shard"], list(numbers))
        has_role = (role_hi > role_lo) | sidecar_role
        count = shards["count"].copy()
        # Facets never count a molecule excluded: the cuts (one bitset) are counted per shard here.
        want = self.filters.get("excluded")
        n_cut = np.zeros(len(first), dtype=np.int64)
        if want is not None:
            n_cut = molecule_marks.excluded(self.store.db).counts(first, last + 1)
            if want:
                count[n_cut == 0] = 0
        # Only shards some change reaches are judged one by one; the rest keep their facet count.
        changed = (hi > lo) | (gone_hi > gone_lo) | has_role
        # A dense shard of one facet that only the cuts reach: a subtraction, for all of them at once.
        single = np.array([len(listed) == 1 for listed in facets], dtype=bool)
        passes = np.array([len(listed) == 1 and self._matches(listed[0][0], listed[0][1], want) for listed in facets],
                          dtype=bool)
        records = shards["n_records"]
        only_cut = (n_cut > 0) & ~changed & single[shards["facet"]] \
            & (shards["n_dropped"] == 0) & (last - first + 1 == records)
        left = n_cut if want else records - n_cut
        count[only_cut] = np.where(passes[shards["facet"]], left, 0)[only_cut]
        for k in np.flatnonzero(changed | ((n_cut > 0) & ~only_cut)):
            if want and not n_cut[k]:
                continue
            local = state.slice(int(lo[k]), int(hi[k] - lo[k])) if lo[k] < hi[k] else None
            listed = facets[shards["facet"][k]]
            n_records, n_dropped = int(shards["n_records"][k]), int(shards["n_dropped"][k])
            dense = not n_dropped and last[k] - first[k] + 1 == n_records
            # State rows that leave the facet's usage alone (prep flags on every shard) do not
            # change what this shard counts: no need to read it.
            if n_cut[k] and len(listed) == 1 and dense and not has_role[k] and gone_hi[k] == gone_lo[k] \
                    and not self._changes_visibility(local, listed):
                mask, usage, _excluded, _n = listed[0]
                count[k] = (n_cut[k] if want else n_records - n_cut[k]) if self._matches(mask, usage, want) else 0
                continue
            if n_cut[k]:
                gone = deleted.slice(int(gone_lo[k]), int(gone_hi[k] - gone_lo[k])) if gone_hi[k] > gone_lo[k] else None
                count[k] = self._recount(shards, k, local, gone, role_ids[role_lo[k]:role_hi[k]], logical_roles,
                                         sidecar_role[k], n_records + n_dropped)
                continue
            if not (gone_hi[k] > gone_lo[k] or has_role[k] or self._changes_visibility(local, listed)):
                continue
            gone = deleted.slice(int(gone_lo[k]), int(gone_hi[k] - gone_lo[k])) if gone_hi[k] > gone_lo[k] else None
            if len(listed) == 1 and not has_role[k] and dense:
                count[k] = self._count_uniform(int(count[k]), listed[0][0], local, gone)
                continue
            count[k] = self._recount(shards, k, local, gone, role_ids[role_lo[k]:role_hi[k]], logical_roles,
                                     sidecar_role[k], n_records + n_dropped)
        shards["count"] = count
        visible = count > 0
        return {name: values[visible] for name, values in shards.items()}

    def _recount(self, shards, k, local, gone, role_ids, logical_roles, sidecar_role, n_rows):
        """Shard ``k`` read and filtered: its rows that pass, with these state changes applied."""
        roles = {int(mid): logical_roles[int(mid)] for mid in role_ids}
        if sidecar_role:
            start = pack_entity_id(int(shards["cid"][k]), int(shards["shard"][k]), 0)
            for identifier in range(start, start + n_rows):
                if identifier in self.roles:
                    roles[identifier] = self.roles[identifier]
        return sum(table.num_rows for table in self._scan(
            [self._source_of(shards, k)], columns=tuple(self.row_filters), overlays=(local, gone), roles=roles,
        ))

    def _changes_visibility(self, state, facets):
        if state is None:
            return False
        if len(facets) != 1:
            return True
        _, usage, _, _ = facets[0]
        return any(
            pc.any(pc.fill_null(pc.not_equal(state[name], value), True)).as_py()
            for name, value in (("usage_class", usage),)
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
        for name in ("usage_class",):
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

    def _scan(self, sources, columns=None, overlays=None, roles=None):
        if columns is not None:
            columns = (*self.row_filters, *columns)
        for table in self.store._molecule_batches(
            sources=sources, include_excluded=True, columns=columns, overlays=overlays,
            roles=self.roles if roles is None else roles, derive_ro5=columns is None,
        ):
            mask = None
            for field, value in self.row_filters.items():
                matches = pc.equal(table[field], value)
                mask = matches if mask is None else pc.and_(mask, matches)
            yield table if mask is None else table.filter(mask)


class _MoleculeIdPages:
    """Page previously written, overlapping shards through their sorted live IDs."""

    def __init__(self, source, bits):
        self.source, self.bits = source, bits
        self.total = len(bits)

    def within(self, keep):
        return _MoleculeIdPages(self.source, self.bits & keep)

    def without(self, drop):
        return _MoleculeIdPages(self.source, self.bits - drop)

    def ids(self, keep=None, columns=(), predicate=None, progress=None):
        bits = self.bits if keep is None else self.bits & keep
        if predicate is None:
            return bits
        ids = []
        done = 0
        for table in self.batches(columns):
            table = table.filter(pa.array(bits.contains(table["id"])))
            ids.append(table.filter(predicate(table))["id"].to_numpy())
            done += table.num_rows
            if progress is not None:
                progress(done, len(bits), lambda: IdSet.from_ids(np.concatenate(ids)))
        return IdSet.from_ids(np.concatenate(ids)) if ids else IdSet()

    def batches(self, columns):
        for table in self.source.batches(columns):
            yield table.filter(pa.array(self.bits.contains(table["id"])))

    @cached_property
    def ordered(self):
        return self.bits.ids()

    def offset_after(self, identifier):
        return int(self.ordered.searchsorted(identifier, "right"))

    def page(self, offset, size):
        ids = self.ordered[offset:offset + size]
        if not len(ids):
            return []
        batches = list(self.source.store._molecule_batches(
            ids=IdSet.from_ids(ids), include_excluded=True,
            molecule_types=[self.source.filters["molecule_type"]] if "molecule_type" in self.source.filters else None,
        ))
        return pa.concat_tables(batches).sort_by("id").to_pylist() if batches else []
