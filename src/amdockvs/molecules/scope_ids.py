"""Molecule scopes as id bitsets: counts and id streams without DuckDB over the library.

A scope's spec (``molecules.api._molecule_spec``) splits in three:
- marks and sets (``excluded``, ``in_set``, ``source_set_id``) and the relation subqueries
  (activities, boxes, preparations, docked ligands) are id sets combined with ``&`` / ``-``;
  a subquery reads the child store's columns and filters them here (`relation_values`);
- role, usage and type (``is_ligand``, ``is_receptor``, ``usage_class``, ``molecule_type``) come
  from the page index, which knows them per shard (type: per collection) without reading rows;
- any other column filter streams that column, only from the shards the id sets leave.
"""
from __future__ import annotations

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


def spec_ids(project_db, spec) -> IdSet:
    """The molecules a ``amd_molecules`` QuerySpec selects (limit and order ignored). Raises
    Unsupported when part of it needs SQL."""
    from amdockvs.project.molecule_pages import MoleculePageIndex

    keep, drop, filters = narrowing(project_db, spec.filters)
    if keep is not None and not keep:
        return keep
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
