"""Molecule scopes as id bitsets: counts and id streams without DuckDB over the library.

A scope's spec (``molecules.api._molecule_spec``) splits in three:
- marks and sets (``excluded``, ``in_set``, ``source_set_id``) and the relation subqueries
  (activities, boxes, preparations) are id sets combined with ``&`` / ``-``;
- role and usage (``is_ligand``, ``is_receptor``, ``usage_class``) come from the page index,
  which knows them per shard without reading rows;
- any other column filter streams that column, only from the shards the id sets leave.
"""
from __future__ import annotations

from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from ms_flow.strata import IdSet, read_entity_set_bits

from amdockvs.core.constants import TABLE_MOLECULE_SET_MEMBERS
from amdockvs.project import molecule_marks
from amdockvs.project.strata_store import MOLECULE_TABLE_SCHEMA

PAGE_FIELDS = frozenset(("is_ligand", "is_receptor", "usage_class"))
_COMPARE = {"eq": pc.equal, "ne": pc.not_equal, "gt": pc.greater, "gte": pc.greater_equal,
            "lt": pc.less, "lte": pc.less_equal}
_TEXT = {"contains": pc.match_substring, "startswith": pc.starts_with, "endswith": pc.ends_with}


class Unsupported(Exception):
    """A filter only SQL can answer (a JSON path, an unknown column): the caller falls back."""


def _relation_ids(project_db, spec) -> IdSet:
    if spec.table == TABLE_MOLECULE_SET_MEMBERS and set(spec.filters) == {"set_id"}:
        return read_entity_set_bits(project_db, f"set:{int(spec.filters['set_id'])}")
    from amdockvs.project.strata_query import strata_query_table

    # ponytail: relations still go through DuckDB, one projected column (plan phase 5).
    sql, params = spec.compile()
    column = strata_query_table(project_db, sql, params).column(0)
    return IdSet.from_ids(pc.drop_null(column).to_numpy(zero_copy_only=False))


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


def where(filters: dict[str, Any]):
    """``(columns, predicate)`` for column filters (QuerySpec syntax), predicate(table) -> bool mask
    with SQL semantics (a null never passes). Unsupported when a key is not a plain column."""
    terms = []
    for key, value in filters.items():
        name, _, op = str(key).partition("__")
        if name not in MOLECULE_TABLE_SCHEMA.names or (op or "eq") not in (*_COMPARE, *_TEXT, "in", "not_in",
                                                                             "is_null", "is_not_null"):
            raise Unsupported(key)
        terms.append((name, op or "eq", value))

    def predicate(table: pa.Table):
        mask = None
        for name, op, value in terms:
            hit = pc.fill_null(_condition(table[name], op, value), False)
            mask = hit if mask is None else pc.and_(mask, hit)
        return mask

    return tuple(dict.fromkeys(name for name, _, _ in terms)), (predicate if terms else None)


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
        narrow(_relation_ids(project_db, sub))
    for sub in _values(filters.pop("id__not_in_subquery", None)):
        drop = drop | _relation_ids(project_db, sub)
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
    columns, predicate = where(filters)
    index = MoleculePageIndex.open(project_db, page)
    if index is None:
        raise Unsupported("page index")
    found = index.ids(keep=keep, columns=columns, predicate=predicate)
    return (found & keep if keep is not None else found) - drop


def count(project_db, spec) -> int:
    n = len(spec_ids(project_db, spec))
    return n if spec.limit is None else min(n, int(spec.limit))
