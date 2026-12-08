"""Molecule scopes as id bitsets: counts and id streams without DuckDB over the library.

A scope's spec (``molecules.api._molecule_spec``) splits in three:
- marks and sets (``excluded``, ``in_set``, ``source_set_id``) and the relation subqueries
  (activities, boxes, preparations, docked ligands) are id sets combined with ``&`` / ``-``;
  a subquery reads the child store's columns and filters them here (`relation_values`);
- role, usage and type (``is_ligand``, ``is_receptor``, ``usage_class``, ``molecule_type``) come
  from the page index, which knows them per shard (type: per collection) without reading rows;
- the state flags (``has_3d``, ``has_hs``, ``is_minimized``) are cached bitsets, one per value,
  rebuilt when the molecule state or the containers change (`flag_ids`);
- any other column filter streams that column, only from the shards the id sets leave.
"""
from __future__ import annotations

import threading
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from ms_flow.core.database import resolve_project_store
from ms_flow.strata import IdSet, read_entity_set_bits

from amdockvs.core.constants import TABLE_MOLECULE_SET_MEMBERS
from amdockvs.project import molecule_marks
from amdockvs.project.strata_store import MOLECULE_TABLE_SCHEMA

PAGE_FIELDS = frozenset(("is_ligand", "is_receptor", "usage_class", "molecule_type"))
FLAG_FIELDS = ("has_3d", "has_hs", "is_minimized")
_COMPARE = {"eq": pc.equal, "ne": pc.not_equal, "gt": pc.greater, "gte": pc.greater_equal,
            "lt": pc.less, "lte": pc.less_equal}
_TEXT = {"contains": pc.match_substring, "startswith": pc.starts_with, "endswith": pc.ends_with}


class Unsupported(Exception):
    """A filter only SQL can answer (a JSON path, an unknown column): the caller falls back."""


def relation_ids(project_db, spec) -> IdSet:
    if spec.table == TABLE_MOLECULE_SET_MEMBERS and set(spec.filters) == {"set_id"}:
        return read_entity_set_bits(project_db, f"set:{int(spec.filters['set_id'])}")
    try:
        column = relation_values(project_db, spec)
    except Unsupported:  # raw SQL (a GROUP BY Top-N), an alias column: DuckDB, one projected column
        from amdockvs.project.strata_query import strata_query_table

        sql, params = spec.compile()
        column = strata_query_table(project_db, sql, params).column(0)
    return IdSet.from_ids(pc.drop_null(column).to_numpy(zero_copy_only=False))


def _flat(values):
    return values.combine_chunks() if isinstance(values, pa.ChunkedArray) else values


def relation_values(project_db, spec):
    """The one column a relation subquery (``QuerySpec(table, fields=(column,), filters)``)
    selects, without DuckDB: the child table's columns the spec names, filtered here with SQL
    semantics; nested ``__in_subquery`` / ``__not_in_subquery`` recurse. Unsupported: raw SQL,
    order/limit, the molecules table, a column the store does not hold as such."""
    from amdockvs.project.strata_query import SQLITE_CONTROL_TABLES, STRATA_TABLES, _load_strata_arrow_table

    if spec.query or len(spec.fields) != 1 or spec.limit is not None or spec.offset or spec.order:
        raise Unsupported(spec.table or "query")
    field = str(spec.fields[0]).split(".")[-1]
    if spec.table in SQLITE_CONTROL_TABLES:  # docking runs: compile() encodes coded values (engine)
        sql, params = spec.compile()
        with resolve_project_store(project_db).engine.connect() as conn:
            return pa.array([row[0] for row in conn.exec_driver_sql(sql, tuple(params)).all()])
    if spec.table not in STRATA_TABLES or spec.table == "amd_molecules":
        raise Unsupported(spec.table)
    table = _load_strata_arrow_table(project_db, spec.table)[0]
    subs = {key: value for key, value in spec.filters.items() if str(key).endswith("_subquery")}
    columns = list(dict.fromkeys([field, *(str(key).partition("__")[0] for key in spec.filters)]))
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
    from ms_flow.core.data import catalog

    from amdockvs.project.strata_store import MOLECULE_COLLECTIONS

    files = []
    for role, _ in MOLECULE_COLLECTIONS.values():
        version = catalog.active_version_id(store.db, role)
        if version is not None:
            files += [(row["id"], row["n_rows"], row["n_retired"]) for row in
                      catalog.files(store.db, catalog.shard_spec(role=role, generation_id=version))]
        files.append((role, version))
    return store.state.version(), tuple(files)


def _patched(store, cached, signature) -> dict | None:
    """The cached flag sets moved to ``signature`` by reading only the rows the state runs written
    since wrote (a running job's chunks); None when anything else changed (a delete, a repack, a
    protocol, the containers): the caller rescans."""
    (old_version, old_files), sets = cached
    new_version, new_files = signature
    if old_files != new_files or not set(old_version) <= set(new_version):
        return None
    added = set(new_version) - set(old_version)
    runs = {run.id: run for group in store.state.groups for run in store.state.runs(group)}
    if not added <= runs.keys():
        return None
    written = IdSet()
    for identifier in added:
        if any(flag in runs[identifier].columns for flag in FLAG_FIELDS):
            written = written | IdSet.read(runs[identifier].ids_path)
    if not written:
        return sets
    if len(written) > 500_000:
        return None  # ponytail: a rescan (~2 s) beats a set of millions of Python ints
    table = store.table(include_excluded=True, columns=list(FLAG_FIELDS), ids=set(written.ids().tolist()))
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


def spec_ids(project_db, spec) -> IdSet:
    """The molecules a ``amd_molecules`` QuerySpec selects (limit and order ignored). Raises
    Unsupported when part of it needs SQL."""
    from amdockvs.project.molecule_pages import MoleculePageIndex

    keep, drop, filters = narrowing(project_db, spec.filters)
    if keep is not None and not keep:
        return keep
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
        index = MoleculePageIndex.open(project_db, page if mtype is None else {**page, "molecule_type": mtype})
        if index is None:
            raise Unsupported("page index")
        found = found | index.ids(keep=keep, columns=columns, predicate=predicate)
    return (found & keep if keep is not None else found) - drop


def count(project_db, spec) -> int:
    n = len(spec_ids(project_db, spec))
    return n if spec.limit is None else min(n, int(spec.limit))
