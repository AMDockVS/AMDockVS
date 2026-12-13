"""ID-ordered pages of typed molecules using the Strata container and shard indexes."""
from __future__ import annotations

from collections import OrderedDict, defaultdict
import copy
import json
from threading import Lock

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from ms_flow.core.data import catalog, container
from ms_flow.strata import IdSet, active_role_overrides, is_entity_id, pack_entity_id, unpack_entity_id

from amdockvs.project import molecule_marks
from amdockvs.project.strata_store import (
    HAS, MOLECULE_COLLECTIONS, ROLE_LIGAND, ROLE_RECEPTOR, STATE_GROUP_OF,
    StrataMoleculeStore, state_batches, state_overlay,
)


_VISIBILITY: dict = {}  # (project, state files as committed, baseline) -> visibility_state_matches


def _state_signature(store):
    """The state's artifacts as committed: any write to it changes this."""
    return str(store.db.db_path), store.state.version()


def visibility_state_matches(store, baseline):
    """Stream the overlay and check whether its visibility fields agree with a common base facet.
    Remembered per committed state (every table refresh asks; reading the overlay is ~50 ms per
    660k edits)."""
    key = None
    if store.db.publication is None:
        key = (_state_signature(store), tuple(sorted(baseline.items())))
        if (known := _VISIBILITY.get(key)) is not None:
            return known
    matches = _visibility_state_matches(store, baseline)
    if key is not None:
        if len(_VISIBILITY) >= 64:  # ponytail: wholesale reset, an LRU if many projects stay open
            _VISIBILITY.clear()
        _VISIBILITY[key] = matches
    return matches


def _visibility_state_matches(store, baseline):
    if store.state.deleted():
        return False
    for batch in state_batches(store.state, list(baseline)):
        for name, value in baseline.items():
            differs = pc.fill_null(pc.not_equal(batch[name], value), True)
            if pc.any(pc.and_(batch[HAS + STATE_GROUP_OF[name]], differs)).as_py():
                return False
    return True


PAGE_FILTER_FIELDS = frozenset(("is_ligand", "is_receptor", "usage_class", "excluded", "molecule_type"))
# A shard's meta as `molecule_schema.write_part` dumps it, cut at ", " into these three fields; a meta
# written otherwise is parsed as JSON.
_META_FIELDS = ('{"first_id": ', '"last_id": ', '"facets": ')


def _shard_facts(index: pa.Table):
    """``(first, last, facets)`` of each row of a container index: two int64 arrays and the facets
    as JSON text. None when a shard names no facets. Vectorized (string kernels, no regex): an
    index holds thousands of shards and this runs on a reader thread that shares the GIL with the GUI."""
    meta = pc.fill_null(index["meta"], "")
    parts = pc.split_pattern(meta, ", ", max_splits=2)
    fields = []
    if pc.all(pc.equal(pc.list_value_length(parts), 3)).as_py() and pc.all(pc.ends_with(meta, "}")).as_py():
        for at, prefix in enumerate(_META_FIELDS):
            part = pc.list_element(parts, at)
            if not pc.all(pc.starts_with(part, prefix)).as_py():
                break
            fields.append(pc.utf8_slice_codeunits(part, len(prefix)))
    if len(fields) == 3:
        try:
            first, last = (pc.cast(field, pa.int64()).to_numpy(zero_copy_only=False) for field in fields[:2])
        except pa.ArrowInvalid:
            pass
        else:
            return first, last, pc.utf8_slice_codeunits(fields[2], 0, -1)
    first, last, facets = [], [], []
    for text in meta.to_pylist():
        summary = json.loads(text or "{}")
        if "facets" not in summary:
            return None
        first.append(summary["first_id"])
        last.append(summary["last_id"])
        facets.append(json.dumps(summary["facets"]))
    return np.array(first, dtype=np.int64), np.array(last, dtype=np.int64), pa.chunked_array([facets], pa.string())


_PARSED: OrderedDict = OrderedDict()  # (index file as on disk, n_rows, n_retired) -> its live shards as arrays
_PARSED_LOCK = Lock()
_PARSED_MAX = 1024  # ponytail: ~4k shards x 7 int64 each (~230 KB) a container; ~230 MB at 1024


def _container_shards(path, n_rows, n_retired):
    """A container's first ``n_rows`` index rows: the live ones as arrays (index row, id bounds,
    facet code into ``texts``, counts), or None when a shard names no facets. Kept while the index
    file is unchanged, so a container is parsed once, not at every table refresh; the index itself
    is read again (``container.read_index_table``) only for the shards a page reads."""
    stat = container.index_path(path).stat()
    key = (str(path), stat.st_ino, stat.st_mtime_ns, stat.st_size, int(n_rows), int(n_retired or 0))
    with _PARSED_LOCK:
        if key in _PARSED:
            _PARSED.move_to_end(key)
            return _PARSED[key]
    index = container.read_index_table(path)[1].slice(0, n_rows)
    retired = index["retired"]
    retired = (pc.fill_null(retired, False) if retired.null_count else retired).to_numpy()
    live = np.flatnonzero(~retired)
    shards = {name: np.zeros(0, np.int64) for name in ("first", "last", "shard", "n_records", "n_dropped", "code")}
    shards["row"], shards["texts"] = live, []
    if len(live):
        index = index if len(live) == index.num_rows else index.take(live)
        facts = _shard_facts(index)
        if facts is None:
            shards = None
        else:
            shards["first"], shards["last"] = facts[0], facts[1]
            encoded = facts[2].dictionary_encode()
            offsets = np.cumsum([0, *(len(chunk.dictionary) for chunk in encoded.chunks)])
            shards["texts"] = [text for chunk in encoded.chunks for text in chunk.dictionary.to_pylist()]
            shards["code"] = np.concatenate([offset + chunk.indices.to_numpy(zero_copy_only=False)
                                             for offset, chunk in zip(offsets, encoded.chunks)]).astype(np.int64)
            for name in ("shard", "n_records", "n_dropped"):
                column = index[name]
                shards[name] = (pc.fill_null(column, 0) if column.null_count else column).to_numpy().astype(np.int64)
    with _PARSED_LOCK:
        _PARSED[key] = shards
        while len(_PARSED) > _PARSED_MAX:
            _PARSED.popitem(last=False)
    return shards


class MoleculePageIndex:
    """Id-ordered pages over every shard of the active molecule versions.

    Import parts commit in completion order, so a container's shards are disjoint but not sorted:
    the index sorts all shards by their id bounds (from the shard metas; no data is read). Shards
    are kept as parallel arrays (position k in id order); a shard's index entry is built only when
    a page reads it.
    """

    def __init__(self, store, filters):
        self.store, self.filters = store, filters
        # molecule_type picks the collections; the rows are filtered on the rest.
        self.row_filters = {field: value for field, value in filters.items() if field != "molecule_type"}
        self.roles = active_role_overrides(store.db)
        self._drop: IdSet | None = None
        self._keep: IdSet | None = None
        self._keeps: dict[tuple, bool] = {}

    @classmethod
    def open(cls, project, filters):
        wanted_type = filters.get("molecule_type")
        if wanted_type is not None and wanted_type not in MOLECULE_COLLECTIONS:
            return None  # "unknown" and the like live inside the small-molecule collection: rows decide
        store = StrataMoleculeStore(project)
        instance = cls(store, filters)
        containers, columns = [], defaultdict(list)
        codes: dict[str, int] = {}  # facet list (JSON text) -> its position in `facets`
        # ponytail: the first open parses every container index (~130k shards at 33M, ~0.1 s);
        # persist a sorted shard list per version if that ever shows.
        # ponytail: the small-molecule collection also holds rows typed "unknown"; they count as
        # small molecules here. A per-shard type facet would make it exact.
        for mtype, (role, _) in MOLECULE_COLLECTIONS.items():
            if wanted_type is not None and mtype != wanted_type:
                continue
            version = catalog.active_version_id(project, role)
            if version is None:
                continue
            for row in catalog.files(project, catalog.shard_spec(role=role, generation_id=version)):
                if not row["n_records"]:
                    continue
                if row["location"] or row["status"] not in catalog.READABLE:
                    return None
                parsed = _container_shards(row["path"], row["n_rows"], row["n_retired"])
                if parsed is None:
                    return None
                if not len(parsed["row"]):
                    continue
                local = np.array([codes.setdefault(text, len(codes)) for text in parsed["texts"]], dtype=np.int64)
                columns["facet"].append(local[parsed["code"]])
                for name in ("first", "last", "row", "shard", "n_records", "n_dropped"):
                    columns[name].append(parsed[name])
                columns["container"].append(np.full(len(parsed["row"]), len(containers)))
                columns["cid"].append(np.full(len(parsed["row"]), row["id"], dtype=np.int64))
                containers.append((row["id"], row["path"]))
        instance._containers = containers
        if not containers:
            instance._set_shards({name: np.zeros(0, np.int64) for name in (
                "first", "last", "container", "row", "cid", "shard", "n_records", "n_dropped", "count")})
            return instance
        shards = {name: np.concatenate(parts) for name, parts in columns.items()}
        facets = [json.loads(text) for text in codes]
        shards["count"] = np.array([instance._count(facet) for facet in facets], dtype=np.int64)[shards["facet"]]
        order = np.argsort(shards["first"], kind="stable")
        shards = {name: values[order] for name, values in shards.items()}
        if np.any(shards["last"][:-1] >= shards["first"][1:]):
            return None
        instance._set_shards(instance._apply_changes(shards, facets))
        return instance

    def _set_shards(self, shards):
        self._shards = shards
        self.last_ids = shards["last"]
        self.ends = np.cumsum(shards["count"])
        self.total = int(self.ends[-1]) if len(self.ends) else 0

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
        for k in np.flatnonzero((hi > lo) | (gone_hi > gone_lo) | has_role | (n_cut > 0)):
            if want and not n_cut[k]:
                continue
            local = state.slice(int(lo[k]), int(hi[k] - lo[k])) if lo[k] < hi[k] else None
            listed = facets[shards["facet"][k]]
            n_records, n_dropped = int(shards["n_records"][k]), int(shards["n_dropped"][k])
            dense = not n_dropped and last[k] - first[k] + 1 == n_records
            if n_cut[k] and len(listed) == 1 and dense and local is None and not has_role[k] \
                    and gone_hi[k] == gone_lo[k]:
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
        return sum(table.num_rows for table in self._filtered(
            [self._source_of(shards, k)], columns=tuple(self.row_filters), overlays=(local, gone), roles=roles,
        ))

    def ids(self, keep=None, columns=(), predicate=None, progress=None) -> IdSet:
        """The ids passing the filters (and ``predicate`` over ``columns``), from the shards ``keep``
        (an IdSet) touches. A shard whose every row passes and whose ids are dense is a range: it
        is not read unless ``predicate`` needs its columns. ``progress(done, total, found)``: rows
        read, and ``found()`` the ids that passed so far (an IdSet, built when called)."""
        shards = self._shards
        first, last, n = shards["first"], shards["last"], shards["n_records"]
        if not len(first):
            return IdSet()
        hit = np.ones(len(first), dtype=bool) if keep is None else keep.counts(first, last + 1) > 0
        whole = hit & (predicate is None) & (shards["n_dropped"] == 0) & (last - first + 1 == n) & (shards["count"] == n)
        lo = int(first[0])
        mask = np.zeros(int(last[-1]) + 1 - lo, dtype=bool)
        edges = np.zeros(len(mask) + 1, dtype=np.int32)
        np.add.at(edges, first[whole] - lo, 1)
        np.add.at(edges, last[whole] + 1 - lo, -1)
        mask |= np.cumsum(edges[:-1]) > 0
        read = np.flatnonzero(hit & ~whole)
        total, done = int(shards["count"][read].sum()), 0
        for table in self._filtered(self._sources(read), columns=(*self.row_filters, *columns)):
            done += table.num_rows
            if predicate is not None:
                table = table.filter(predicate(table))
            mask[table["id"].to_numpy() - lo] = True
            if progress is not None:
                progress(done, total, lambda: IdSet.from_mask(mask.copy(), lo))
        return IdSet.from_mask(mask, lo)

    def batches(self, columns):
        """Every row of the index (``id`` + ``columns``), as Arrow batches in shard order."""
        return self._filtered(self._sources(range(len(self._shards["first"]))), columns=tuple(columns))

    def _sources(self, ks):
        """Shards at positions ``ks`` as `_filtered` sources, each container's index read once."""
        rows = defaultdict(list)
        for k in ks:
            rows[int(self._shards["container"][k])].append(int(self._shards["row"][k]))
        for at, picked in rows.items():
            cid, path = self._containers[at]
            info, index = container.read_index_table(path)
            yield cid, path, info, index.take(picked).to_pylist()

    def _source_of(self, shards, k):
        """The shard at position ``k`` as a `_filtered` source; its index entry is built here."""
        cid, path = self._containers[shards["container"][k]]
        info, index = container.read_index_table(path)
        return cid, path, info, [index.slice(int(shards["row"][k]), 1).to_pylist()[0]]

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

    def _filtered(self, sources, columns=None, overlays=None, roles=None):
        for table in self.store._molecule_batches(
            sources=sources, include_excluded=True, columns=columns, overlays=overlays,
            roles=self.roles if roles is None else roles, derive_ro5=columns is None,
        ):
            mask = None
            for field, value in self.row_filters.items():
                matches = pc.equal(table[field], value)
                mask = matches if mask is None else pc.and_(mask, matches)
            if self._drop is not None:
                kept = pa.array(~self._drop.contains(table["id"]))
                mask = kept if mask is None else pc.and_(mask, kept)
            if self._keep is not None:
                kept = pa.array(self._keep.contains(table["id"]))
                mask = kept if mask is None else pc.and_(mask, kept)
            yield table if mask is None else table.filter(mask)

    def without(self, drop: IdSet) -> "MoleculePageIndex":
        """This index less the ids in ``drop``: per-shard counts from the bitsets, pages filtered by it."""
        if not drop:
            return self
        out = copy.copy(self)
        out._drop = drop if self._drop is None else self._drop | drop
        shards = dict(self._shards)
        # Only the shards ``drop`` touches are looked at; a shard whose rows all pass is a range.
        gone = (self.ids(keep=drop) & drop).counts(shards["first"], shards["last"] + 1)
        shards["count"] = shards["count"] - gone
        out._set_shards(shards)
        return out

    def within(self, keep: IdSet) -> "MoleculePageIndex":
        """This index cut to the ids of ``keep`` it holds: per-shard counts from the bitset."""
        out = copy.copy(self)
        out._keep = keep if self._keep is None else self._keep & keep
        if self._drop is not None:
            out._keep = out._keep - self._drop
        shards = dict(self._shards)
        shards["count"] = out._keep.counts(shards["first"], shards["last"] + 1)
        out._set_shards(shards)
        return out

    def offset_after(self, identifier: int) -> int:
        at = int(np.searchsorted(self.last_ids, identifier, "right"))
        offset = int(self.ends[at - 1]) if at else 0
        if at == len(self.last_ids):
            return offset
        if identifier >= self._shards["first"][at]:
            for table in self._filtered([self._source_of(self._shards, at)]):
                offset += pc.sum(pc.less_equal(table["id"], identifier)).as_py() or 0
        return offset

    def page(self, offset: int, size: int) -> list[dict] | None:
        if offset >= self.total:
            return []
        at = int(np.searchsorted(self.ends, offset, "right"))
        leading = offset - (int(self.ends[at - 1]) if at else 0)
        sources = []
        available = -leading
        for k in range(at, len(self.ends)):
            if not (count := int(self._shards["count"][k])):
                continue  # a filter's few rows: a short last page must not read every empty shard
            sources.append(self._source_of(self._shards, k))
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
