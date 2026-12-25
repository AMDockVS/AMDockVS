"""Molecule scopes as id bitsets: counts and id streams without scanning the library.

A scope's spec (``molecules.api._molecule_spec``) splits in three:
- marks and sets (``excluded``, ``in_set``, ``source_set_id``) and the relation subqueries
  (activities, boxes, preparations, docked ligands) are id sets combined with ``&`` / ``-``;
  a subquery reads the child store's columns and filters them here (`relation_values`);
- role, usage and type (``is_ligand``, ``is_receptor``, ``usage_class``, ``molecule_type``) come
  from the page index, which knows them per shard (type: per collection) without reading rows;
- the state flags (``has_3d``, ``has_hs``, ``is_minimized``) are cached bitsets, one per value,
  rebuilt when the molecule state or the containers change (`flag_ids`);
- any other column filter streams that column, only from the shards the id sets leave; the tables'
  own filters keep theirs in RAM (`held_ids`).
"""
from __future__ import annotations

import threading
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from ms_flow.query import db_arrow
from ms_flow.strata import IdSet, Table, read_entity_set_bits
from ms_flow.table_reads import HeldColumns, PageCache

from amdockvs.core.constants import TABLE_LIGAND_PREPS, TABLE_MOLECULE_SET_MEMBERS
from amdockvs.project import molecule_marks
from amdockvs.project.strata_store import MARK_FIELDS, MOLECULE_TABLE_SCHEMA, STATE_GROUP_OF

PAGE_FIELDS = frozenset(("is_ligand", "is_receptor", "usage_class", "molecule_type"))
FLAG_FIELDS = ("has_3d", "has_hs", "is_minimized")
_COMPARE = {"eq": pc.equal, "ne": pc.not_equal, "gt": pc.greater, "gte": pc.greater_equal,
            "lt": pc.less, "lte": pc.less_equal}
_TEXT = {"contains": pc.match_substring, "startswith": pc.starts_with, "endswith": pc.ends_with}
_prep_states = PageCache()
_page_ids = PageCache()


class Unsupported(Exception):
    """A filter only SQL can answer (a JSON path, an unknown column): the caller falls back."""


def relation_ids(project_db, spec) -> IdSet:
    if spec.table == TABLE_MOLECULE_SET_MEMBERS and set(spec.filters) == {"set_id"}:
        return read_entity_set_bits(project_db, f"set:{int(spec.filters['set_id'])}")
    if spec.table == TABLE_LIGAND_PREPS and (bits := _ligand_prep_ids(project_db, spec)) is not None:
        return bits
    try:
        column = relation_values(project_db, spec)
    except Unsupported:  # order/limit, the molecules table, an alias column: the Arrow QuerySpec engine
        from amdockvs.project.strata_query import _spec_table

        column = _spec_table(project_db, spec).column(0)
    return IdSet.from_ids(pc.drop_null(column).to_numpy(zero_copy_only=False))


def _ligand_prep_ids(project_db, spec):
    from amdockvs.project.sets import prepared_molecules_spec
    from amdockvs.project.strata_store import LigandPrepStore

    family = spec.filters.get("family")
    if not isinstance(family, str):
        return None
    ready = spec == prepared_molecules_spec(role_type="ligand", engine=family)
    if not ready and spec != prepared_molecules_spec(role_type="ligand", engine=family, is_ready=False):
        return None
    groups = LigandPrepStore(project_db).groups
    if family not in groups.groups:
        return IdSet()

    def build():
        ok, error = f"{family}_ok", f"{family}_error"
        status = groups.read([ok, error])
        # LigandPrepStore.table exposes only rows with a recorded attempt.
        return (IdSet.from_ids(status["id"].filter(status[ok])),
                IdSet.from_ids(status["id"].filter(pc.and_(pc.is_valid(status[ok]), pc.is_valid(status[error])))))

    version = groups.version() if project_db.publication is None else None
    return _prep_states.index(project_db, version, family, build)[0 if ready else 1]


def _flat(values):
    return values.combine_chunks() if isinstance(values, pa.ChunkedArray) else values


def relation_values(project_db, spec):
    """The one column a relation subquery (``QuerySpec(table, fields=(column,), filters)``)
    selects, read directly: the child table's columns the spec names, filtered here with SQL
    semantics; nested ``__in_subquery`` / ``__not_in_subquery`` recurse. Unsupported: raw SQL,
    order/limit, the molecules table, a column the store does not hold as such."""
    from amdockvs.project.strata_query import SQLITE_CONTROL_TABLES, STRATA_TABLES, _load_strata_arrow_table

    if spec.query or len(spec.fields) != 1 or spec.limit is not None or spec.offset or spec.order:
        raise Unsupported(spec.table or "query")
    field = str(spec.fields[0]).split(".")[-1]
    if spec.table in SQLITE_CONTROL_TABLES:  # docking runs: compile() encodes coded values (engine)
        return db_arrow(project_db, spec).column(0)
    if spec.table not in STRATA_TABLES or spec.table == "amd_molecules":
        raise Unsupported(spec.table)
    subs = {key: value for key, value in spec.filters.items() if str(key).endswith("_subquery")}
    columns = list(dict.fromkeys([field, *(str(key).partition("__")[0] for key in spec.filters)]))
    table = _load_strata_arrow_table(project_db, spec.table, columns)
    if missing := set(columns) - set(table.schema.names):
        raise Unsupported(sorted(missing))
    table = table.select(columns)
    mask = _mask(table, _terms({k: v for k, v in spec.filters.items() if k not in subs}, columns))
    for key, value in subs.items():
        name, _, op = str(key).partition("__")
        for sub in _values(value):
            values = _flat(relation_values(project_db, sub))
            if op == "not_in_subquery" and not len(values):
                continue  # NOT IN an empty set holds for every row, a null one too
            hit = pc.fill_null(pc.is_in(table[name], value_set=values.cast(table[name].type)), False)
            hit = hit if op == "in_subquery" else pc.and_(pc.invert(hit), pc.is_valid(table[name]))
            mask = hit if mask is None else pc.and_(mask, hit)
    return table[field] if mask is None else table.filter(mask)[field]


def _values(value) -> list:
    return [] if value is None else list(value) if isinstance(value, (list, tuple, set, frozenset)) else [value]


def _condition(column: pa.ChunkedArray, op: str, value):
    if op in _COMPARE:
        if value is None:
            return pc.is_null(column) if op == "eq" else pc.is_valid(column) if op == "ne" else None
        return _COMPARE[op](column, pa.scalar(value).cast(column.type) if op in ("eq", "ne") else value)
    if op in ("in", "not_in"):
        values = pa.array(_values(value)).cast(column.type) if _values(value) else pa.array([], column.type)
        hit = pc.is_in(column, value_set=values)
        return hit if op == "in" else pc.and_(pc.invert(hit), pc.is_valid(column))
    if op in _TEXT:
        return _TEXT[op](column, str(value))
    if op in ("is_null", "is_not_null"):
        null = pc.is_null(column)
        return null if (op == "is_null") == (True if value is None else bool(value)) else pc.invert(null)
    raise Unsupported(op)


_OPS = (*_COMPARE, *_TEXT, "in", "not_in", "is_null", "is_not_null")


def _terms(filters: dict[str, Any], names) -> list[tuple[str, str, Any]]:
    terms = []
    for key, value in filters.items():
        name, _, op = str(key).partition("__")
        if name not in names or (op or "eq") not in _OPS:
            raise Unsupported(key)
        terms.append((name, op or "eq", value))
    return terms


def _mask(table: pa.Table, terms):
    mask = None
    for name, op, value in terms:
        hit = pc.fill_null(_condition(table[name], op, value), False)
        mask = hit if mask is None else pc.and_(mask, hit)
    return mask


def where(filters: dict[str, Any]):
    """``(columns, predicate)`` for column filters (QuerySpec syntax), predicate(table) -> bool mask
    with SQL semantics (a null never passes). Unsupported when a key is not a plain column."""
    terms = _terms(filters, MOLECULE_TABLE_SCHEMA.names)
    return tuple(dict.fromkeys(name for name, _, _ in terms)), ((lambda table: _mask(table, terms)) if terms else None)


def narrowing(project_db, filters: dict, source_set_id=None):
    """``(keep, drop, rest)``: the ids the marks, sets and relation subqueries of ``filters`` keep
    (None: no limit) and drop, and the filters left for the rows."""
    filters = dict(filters)
    keep: IdSet | None = None
    drop = IdSet()

    def narrow(bits: IdSet):
        nonlocal keep
        keep = bits if keep is None else keep & bits

    if source_set_id is not None:
        narrow(read_entity_set_bits(project_db, f"set:{int(source_set_id)}"))
    for sub in _values(filters.pop("id__in_subquery", None)):
        narrow(relation_ids(project_db, sub))
    for sub in _values(filters.pop("id__not_in_subquery", None)):
        drop = drop | relation_ids(project_db, sub)
    for key in ("id", "id__in"):
        if key in filters:
            narrow(IdSet.from_ids(np.array(_values(filters.pop(key)), dtype=np.int64)))
    for name, read in (("excluded", molecule_marks.excluded), ("in_set", molecule_marks.members)):
        wanted = filters.pop(name, None)
        if wanted is not None:
            if wanted:
                narrow(read(project_db))
            else:
                drop = drop | read(project_db)
    return (None if keep is None else keep - drop), drop, filters


# db path -> (signature, {(flag, value): IdSet}); one lock: two checks asking at once build once.
_flags: dict[str, tuple] = {}
_flags_lock = threading.Lock()


def _flags_signature(store) -> tuple:
    from amdockvs.project.strata_store import MOLECULE_COLLECTIONS

    files = []
    for role, _ in MOLECULE_COLLECTIONS.values():
        library = Table.versioned(store.db, role)
        version = library.version()
        if version is not None:
            files += [(row["id"], row["n_rows"], row["n_retired"]) for row in library.files(version=version)]
        files.append((role, version))
    return store.state.version(), tuple(files)


def _patched(store, cached, signature) -> dict | None:
    """The cached flag sets moved to ``signature`` by reading only the rows the state writes
    since wrote (a running job's chunks); None when anything else changed (a delete, a repack, a
    protocol, the containers): the caller rescans."""
    (old_version, old_files), sets = cached
    _new_version, new_files = signature
    if old_files != new_files:
        return None
    written = store.state.written_since(old_version, FLAG_FIELDS)
    if written is None:
        return None
    if not written:
        return sets
    table = store.table(include_excluded=True, columns=list(FLAG_FIELDS), ids=written)
    ids = table["id"].to_numpy()
    out = {}
    for flag in FLAG_FIELDS:
        column = table[flag]
        for value, mask in ((True, column), (False, pc.invert(column))):
            hit = ids[pc.fill_null(mask, False).to_numpy(zero_copy_only=False)]
            out[flag, value] = (sets[flag, value] - written) | IdSet.from_ids(hit)
    return out


def is_flag_term(key: str, value) -> bool:
    """``has_3d = True`` and the like, also as 1 / 0 (the tables filter the flags as integers)."""
    return key in FLAG_FIELDS and isinstance(value, (bool, int, float)) and value in (0, 1)


def flag_ids(project_db, name: str, value: bool) -> IdSet:
    """The molecules whose state flag ``name`` equals ``value`` (a null matches neither), from one
    scan of the three flag columns, kept until the molecule state or the containers change.
    Unsupported when no page index answers."""
    from amdockvs.project.molecule_pages import MoleculePageIndex
    from amdockvs.project.strata_store import StrataMoleculeStore

    store = StrataMoleculeStore(project_db)
    key = str(store.db.db_path)
    with _flags_lock:
        signature = _flags_signature(store)
        cached = _flags.get(key)
        if cached is not None and cached[0] != signature and (sets := _patched(store, cached, signature)) is not None:
            cached = _flags[key] = signature, sets
        if cached is None or cached[0] != signature:
            index = MoleculePageIndex.open(project_db, {})
            if index is None:
                raise Unsupported("page index")
            hits: dict[tuple, list] = {(flag, v): [] for flag in FLAG_FIELDS for v in (True, False)}
            for table in index.batches(FLAG_FIELDS):
                ids = table["id"].to_numpy()
                for flag in FLAG_FIELDS:
                    column = table[flag]
                    hits[flag, True].append(ids[pc.fill_null(column, False).to_numpy(zero_copy_only=False)])
                    hits[flag, False].append(ids[pc.fill_null(pc.invert(column), False).to_numpy(zero_copy_only=False)])
            cached = signature, {k: IdSet.from_ids(np.concatenate(v) if v else np.zeros(0, np.int64))
                                 for k, v in hits.items()}
            _flags[key] = cached
        return cached[1][name, bool(value)]


_columns = HeldColumns()
# Not values of the molecule rows: `written_since` would not tell when they change.
_NOT_HELD = MARK_FIELDS | {"entity_id", "role_mask", "is_ligand", "is_receptor", "is_reference"}
_DERIVED = {"ro5_violations": ("mw", "logp", "hbd", "hba"), "pains_any": ("pains_any", "pains_matches_json")}


def held_ids(project_db, page: dict, keep: IdSet | None, columns, predicate, progress) -> IdSet | None:
    """The molecules of ``keep`` that pass ``page`` (`PAGE_FILTER_FIELDS`) and ``predicate`` over
    ``columns``, from columns held in RAM: the first filter over a column reads it whole, the next
    ones only the rows written since. None when the scan of the page index is the way: a column
    that is no value of the rows, a publication, or few rows wanted of columns not held yet."""
    from amdockvs.project.molecule_pages import MoleculePageIndex
    from amdockvs.project.strata_store import StrataMoleculeStore

    store = StrataMoleculeStore(project_db)
    if _NOT_HELD & set(columns) or store.db.publication is not None:
        return None
    signature = _flags_signature(store)  # before the containers are opened: a later write is read again
    of_page = {name: value for name, value in page.items() if name != "excluded"}
    wanted = MoleculePageIndex.open(project_db, of_page)
    whole = MoleculePageIndex.open(project_db, {}) if of_page else wanted
    if wanted is None or whole is None:
        return None
    key = str(store.db.db_path)
    rows = wanted.total if keep is None else min(wanted.total, len(keep))
    if not _columns.holds(key, columns) and 10 * rows < whole.total:
        return None
    cut = molecule_marks.excluded(project_db) if page.get("excluded") is not None else None

    def narrowed(found: IdSet) -> IdSet:
        found = found if keep is None else found & keep
        if cut is not None:
            found = found & cut if page["excluded"] else found - cut
        return wanted.ids(keep=found) if of_page else found

    def load(names, ids):
        if ids is None:
            return whole.batches(names)
        return [store.table(include_excluded=True, columns=names, ids=ids)]

    return narrowed(_columns.ids(
        key, signature, columns, predicate, load=load,
        changed=lambda old, names: _changed(store, whole, old, signature, names),
        progress=lambda done, found: progress(done, whole.total, lambda: narrowed(found()))))


def _changed(store, whole, old, new, names) -> IdSet | None:
    """The molecules added, deleted or written in ``names`` between two `_flags_signature`; None
    when a container was replaced or lost rows, or the state was repacked."""
    (old_state, old_files), (new_state, new_files) = old, new
    before, now = ({row[0]: row for row in files} for files in (old_files, new_files))
    if any(name not in now or now[name][-1] != row[-1] for name, row in before.items()):
        return None
    read = [name for held in names for name in _DERIVED.get(held, (held,)) if name in STATE_GROUP_OF]
    out = store.state.written_since(old_state, read, deletes=True)
    if out is None:
        return None
    if old_state[-1] != new_state[-1]:
        out = out | store.state.deleted()
    if old_files != new_files:
        shards = getattr(whole, "source", whole)._shards
        seen = {name: row[1] for name, row in before.items() if len(row) == 3}
        added = shards["row"] >= np.array([seen.get(int(cid), 0) for cid in shards["cid"]], dtype=np.int64)
        spans = [np.arange(a, b + 1) for a, b in zip(shards["first"][added], shards["last"][added])]
        if spans:
            out = out | IdSet.from_ids(np.concatenate(spans))
    return out


def spec_ids(project_db, spec) -> IdSet:
    """The molecules a ``amd_molecules`` QuerySpec selects (limit and order ignored). Raises
    Unsupported when part of it needs SQL."""
    from amdockvs.project.molecule_pages import MoleculePageIndex

    keep, drop, filters = narrowing(project_db, spec.filters)
    if keep is not None and not keep:
        return keep
    if keep is None and not filters.get("is_receptor"):
        for key in [k for k in filters if is_flag_term(k, filters[k])]:
            bits = flag_ids(project_db, key, bool(filters.pop(key)))
            keep = bits if keep is None else keep & bits
    page = {key: filters.pop(key) for key in list(filters) if key in PAGE_FIELDS}
    # A type list is one page index per type (types pick collections): the union of their ids.
    types = [None]
    if "molecule_type__in" in filters:
        listed = list(dict.fromkeys(_values(filters.pop("molecule_type__in"))))
        if "molecule_type" not in page:
            types = listed
        elif page["molecule_type"] not in listed:
            return IdSet()
    columns, predicate = where(filters)
    found = IdSet()
    for mtype in types:
        page_filters = page if mtype is None else {**page, "molecule_type": mtype}

        def ids_for_page():
            index = MoleculePageIndex.open(project_db, page_filters)
            if index is None:
                raise Unsupported("page index")
            return index.ids(keep=keep, columns=columns, predicate=predicate)

        stamp = project_db.change_stamp() if keep is None and predicate is None else None
        found |= _page_ids.index(project_db, stamp, tuple(sorted(page_filters.items())), ids_for_page)
    return found - drop


def count(project_db, spec) -> int:
    from amdockvs.project.molecule_pages import MoleculePageIndex, PAGE_FILTER_FIELDS

    filters = spec.filters
    plain = filters.keys() <= PAGE_FILTER_FIELDS and all(value is not None for value in filters.values())
    n = MoleculePageIndex.count(project_db, filters) if plain else None
    n = n if n is not None else len(spec_ids(project_db, spec))
    return n if spec.limit is None else min(n, int(spec.limit))
