"""Strata reads for AMDockVS over Arrow (table expressions, bitsets), no SQL engine. Qt-free.

The high-cardinality domain datasets live in Strata containers; ``project.db`` holds only the
``ms_*`` catalog tables and the small ``amd_*`` control tables. This module exposes:

1. ``strata_rows`` / ``strata_count`` / ``strata_pages`` / ``strata_ids`` — executors for any
   ``ms_flow.query.QuerySpec`` (filters as table expressions, subqueries as bitsets).
2. ``plan_frame`` / ``plan_rows`` / ``plan_count`` / ``plan_columns`` — the table plans the UI views
   and the domain reads run (``ms_flow.table.Expr`` columns, filters and order).
3. ``StrataScope`` — an external table clause: an expression plus, optionally, its bitset form.

The ``SmartTableView`` query builder on top of it is ``ui.catalog.strata_query_builder``.
"""
from __future__ import annotations

import importlib
import pickle
import threading
from collections import OrderedDict
from dataclasses import dataclass, field, replace
from typing import Any, Iterable, Iterator, Mapping, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
from ms_flow import table as table_protocol
from ms_flow.core.data.idset import IdSet, is_dense
from ms_flow.core.database import resolve_project_store
from ms_flow.query import QuerySpec

from amdockvs.models import (
    BindingSite,
    ComplexRecord,
    DescriptorBlockRecord,
    DockingResult,
    FingerprintRecord,
    InteractionsResult,
    LigandActivity,
    LigandPrep,
    MoleculeModel,
    MoleculeRecord,
    MoleculeRepresentation,
    QSARModelMember,
    QSARPrediction,
    ReceptorPrep,
    ScreeningTarget,
)
from amdockvs.project.strata_store import (
    MOLECULE_TABLE_SCHEMA,
    ActivityStore,
    BindingSiteStore,
    ComplexStore,
    DescriptorBlockStore,
    DockingResultStore,
    FingerprintStore,
    InteractionStore,
    LigandPrepStore,
    MoleculeModelStore,
    MoleculeRepresentationStore,
    MoleculeSetStore,
    QSARModelMemberStore,
    QSARPredictionStore,
    ReceptorPrepStore,
    ScreeningTargetStore,
    StrataMoleculeStore,
    _molecule_record_from_dict,
)


# ---------------------------------------------------------------------------
# Declarative Expression & Scope descriptors (replacing SQLAlchemy clauses)
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class StrataScope:
    """A clause passed to ``SmartTableView.set_external_clause``: a table expression
    (``ms_flow.table.Expr``) over the main table."""

    expr: Any
    # The same predicate as bitsets, for readers that skip the expression: the ids every one of
    # these relation specs selects are out. Empty: the expression is the only form.
    not_in_all: tuple[Any, ...] = field(default=(), compare=False)

    def __and__(self, other: "StrataScope") -> "StrataScope":
        return StrataScope(self.expr & other.expr)

    def __or__(self, other: "StrataScope") -> "StrataScope":
        return StrataScope(self.expr | other.expr)

    @classmethod
    def from_ids(cls, ids: Iterable[int], *, column: str = "id") -> "StrataScope":
        idset = ids if isinstance(ids, IdSet) else IdSet.from_ids([x for x in ids if x is not None])
        if not len(idset):
            return cls(table_protocol.lit(False))
        return cls(table_protocol.col(column.split(".")[-1]).in_ids(idset))


# ---------------------------------------------------------------------------
# Strata table registry & DTO hydration
# ---------------------------------------------------------------------------

STRATA_TABLES: frozenset[str] = frozenset({
    "amd_molecules",
    "amd_molecule_models",
    "amd_molecule_representations",
    "amd_binding_sites",
    "amd_complexes",
    "amd_ligand_activities",
    "amd_fingerprint_records",
    "amd_descriptor_blocks",
    "amd_ligand_preps",
    "amd_receptor_preps",
    "amd_screening_targets",
    "amd_docking_results",
    "amd_interaction_results",
    "amd_qsar_model_members",
    "amd_qsar_predictions",
    "amd_molecule_set_members",
})

SQLITE_CONTROL_TABLES: frozenset[str] = frozenset({
    "amd_codes",
    "amd_import_batches",
    "amd_docking_runs",
    "amd_qsar_models",
    "amd_clustering_runs",
    "amd_molecule_sets",
    "ms_containers",
    "ms_collections",
    "ms_collection_versions",
    "ms_payloads",
    "ms_artifacts",
    "ms_project_meta",
})

ALL_KNOWN_TABLES: frozenset[str] = STRATA_TABLES | SQLITE_CONTROL_TABLES


def is_strata_model(model_class: type | None) -> bool:
    if model_class is None:
        return False
    tname = str(getattr(model_class, "__tablename__", "") or "")
    return tname in STRATA_TABLES


_MOLECULE_ALIASES = {"pains_matches": ("pains_matches_json", "COALESCE(pains_matches_json, 'null')"),
                     "extra_data": ("extra_data_json", "extra_data_json")}


# The tables of plain rows (`RowStore`): the columns asked for are the ones read.
_ROW_STORES = {
    "amd_molecule_models": MoleculeModelStore, "amd_binding_sites": BindingSiteStore, "amd_complexes": ComplexStore,
    "amd_ligand_activities": ActivityStore, "amd_receptor_preps": ReceptorPrepStore,
    "amd_screening_targets": ScreeningTargetStore, "amd_docking_results": DockingResultStore,
    "amd_interaction_results": InteractionStore, "amd_qsar_model_members": QSARModelMemberStore,
    "amd_qsar_predictions": QSARPredictionStore,
}


def _load_strata_arrow_table(project_db, table_name: str, columns: Iterable[str] | None = None,
                             ids: Iterable[int] | None = None) -> pa.Table:
    """A Strata dataset as one Arrow table, as stored (see ``_with_aliases`` for the view columns).
    ``columns`` (at least those) and ``ids`` narrow the tables of plain rows only."""
    if (store := _ROW_STORES.get(table_name)) is not None:
        names = store.SCHEMA.names
        if columns is not None:
            names = [n for n in names if n in set(columns)] or names[:1]
        return store(project_db).table(names, ids=None if ids is None else IdSet.from_ids(list(ids)))
    stores = {
        "amd_molecule_representations": MoleculeRepresentationStore, "amd_fingerprint_records": FingerprintStore,
        "amd_descriptor_blocks": DescriptorBlockStore, "amd_ligand_preps": LigandPrepStore,
    }
    if table_name == "amd_molecules":
        return StrataMoleculeStore(project_db).table(include_excluded=True)
    if table_name in stores:
        return stores[table_name](project_db).table()
    if table_name == "amd_molecule_set_members":
        sids: list[int] = []
        mids: list[int] = []
        ms = MoleculeSetStore(project_db)
        for srow in ms.list_sets():
            sid = int(srow["id"])
            for mid in ms.members(sid):
                sids.append(sid)
                mids.append(int(mid))
        return pa.table({"set_id": pa.array(sids, type=pa.int64()), "molecule_id": pa.array(mids, type=pa.int64())})
    raise KeyError(f"Unknown Strata table '{table_name}'.")


def _load_sqlite_control_table(project_db, table_name: str) -> pa.Table:
    """Read a small SQLite control table from ``project.db`` into an Arrow table."""
    store = resolve_project_store(project_db)
    with store.engine.connect() as conn:
        cols_info = conn.exec_driver_sql(f'PRAGMA table_info("{table_name}")').fetchall()
        col_names = [str(r[1]) for r in cols_info]
        col_types = [str(r[2] or "").upper() for r in cols_info]
        rows = conn.exec_driver_sql(f'SELECT * FROM "{table_name}"').fetchall()
    if not col_names:
        return pa.table({})
    arrays: dict[str, pa.Array] = {}
    for idx, (cname, ctype) in enumerate(zip(col_names, col_types)):
        vals = [r[idx] for r in rows]
        if "INT" in ctype:
            pa_type: pa.DataType = pa.int64()
        elif any(k in ctype for k in ("REAL", "FLOA", "DOUB")):
            pa_type = pa.float64()
        elif "BOOL" in ctype:
            pa_type = pa.bool_()
        elif "BLOB" in ctype:
            pa_type = pa.binary()
        else:
            pa_type = pa.string()
            vals = [None if v is None else str(v) for v in vals]
        try:
            arrays[cname] = pa.array(vals, type=pa_type)
        except (pa.ArrowInvalid, pa.ArrowTypeError, TypeError, ValueError):
            arrays[cname] = pa.array([None if v is None else str(v) for v in vals], type=pa.string())
    return pa.table(arrays)


# ---------------------------------------------------------------------------
# Drop-in Strata executors for ms_flow.query.QuerySpec
# ---------------------------------------------------------------------------

def _as_spec(
    table: str | QuerySpec = "",
    *,
    fields: Sequence[str] | None = None,
    filters: Mapping[str, Any] | None = None,
    order: Sequence[str] | None = None,
    limit: int | None = None,
    offset: int = 0,
) -> QuerySpec:
    if isinstance(table, QuerySpec):
        return table
    return QuerySpec(table=str(table or ""), fields=tuple(fields or ()), filters=dict(filters or {}),
                     order=tuple(order or ()), limit=limit, offset=offset)


def strata_rows(
    project_db,
    table: str | QuerySpec = "",
    *,
    fields: Sequence[str] | None = None,
    filters: Mapping[str, Any] | None = None,
    order: Sequence[str] | None = None,
    limit: int | None = None,
    offset: int = 0,
) -> list[dict[str, Any]]:
    """Execute a ``QuerySpec`` against Strata + SQLite control tables."""
    spec = _table_spec(_as_spec(table, fields=fields, filters=filters, order=order, limit=limit, offset=offset))
    if spec.table == "amd_molecules" and (rows := _molecule_rows_by_id(project_db, spec)) is not None:
        return list(rows)
    return _spec_table(project_db, spec).to_pylist()


def strata_count(
    project_db,
    table: str | QuerySpec = "",
    *,
    filters: Mapping[str, Any] | None = None,
    limit: int | None = None,
    offset: int = 0,
) -> int:
    """Count rows matching a ``QuerySpec`` against Strata + SQLite control tables."""
    spec = _table_spec(_as_spec(table, filters=filters, limit=limit, offset=offset))
    if spec.limit is None and not spec.offset:
        return sum(t.num_rows for t in _filtered(project_db, spec, ("id",)))  # reads only what it filters
    return _spec_table(project_db, spec).num_rows


def strata_pages(
    project_db,
    spec: QuerySpec,
    *,
    key: str = "id",
    page_size: int = 500,
) -> Iterator[dict[str, Any]]:
    """Yield rows matching ``spec`` (drop-in replacement for ``ms_flow.query.db_pages``)."""
    if spec.table == "amd_molecules" and (rows := _molecule_rows_by_id(project_db, spec)) is not None:
        yield from rows
        return
    spec = _table_spec(spec)
    stream = ((_spec_table(project_db, spec),) if spec.order or spec.limit is not None or spec.offset
              else _filtered(project_db, spec, spec.fields))
    for table in stream:
        for batch in table.to_batches(max_chunksize=max(1, int(page_size))):
            yield from batch.to_pylist()


def _table_spec(spec: QuerySpec) -> QuerySpec:
    if not spec.table:
        raise ValueError("Raw SQL QuerySpecs are not supported: name a table (or a derived_spec).")
    return spec


# -- QuerySpec over Arrow: filters as table expressions, subqueries as bitsets ------------------

# The view columns a table adds to what it stores: alias -> (stored column, fill for a null).
_VIEW_ALIASES: dict[str, dict[str, tuple[str, Any]]] = {
    "amd_molecules": {"pains_matches": ("pains_matches_json", "null"), "extra_data": ("extra_data_json", None)},
    "amd_binding_sites": {"flex_residues": ("flex_residues_json", None), "extra_data": ("extra_data_json", None)},
    "amd_complexes": {"metadata": ("metadata_json", None)},
    "amd_screening_targets": {"receptor_molecule_id": ("receptor_entity_id", None)},
    "amd_docking_results": {"extra": ("extra_json", None)},
    "amd_interaction_results": {"geometry": ("geometry_json", None)},
}


def _with_aliases(table_name: str, table: pa.Table) -> pa.Table:
    for alias, (src, fill) in _VIEW_ALIASES.get(table_name, {}).items():
        if src in table.schema.names and alias not in table.schema.names:
            table = table.append_column(alias, table[src] if fill is None else pc.fill_null(table[src], fill))
    return table


def _arrow_tables(project_db, table_name: str, columns: set[str] | None) -> Iterator[pa.Table]:
    """``table_name`` as a stream of Arrow tables with its view aliases. ``columns``: at least
    these (None: all); ``amd_molecules`` comes one shard batch at a time."""
    if columns is not None:  # what an alias shows is the column it names
        columns = {*columns, *(src for alias, (src, _fill) in _VIEW_ALIASES.get(table_name, {}).items() if alias in columns)}
    if table_name.startswith("amdockvs."):  # a derived table: a QuerySpec may read one too
        yield arrow_table(project_db, table_name)
    elif table_name == "amd_molecules":
        wanted = None if columns is None else [n for n in MOLECULE_TABLE_SCHEMA.names if n in columns] or ["id"]
        for batch in StrataMoleculeStore(project_db).reader(columns=wanted):
            yield _with_aliases(table_name, pa.Table.from_batches([batch]))
    elif table_name in STRATA_TABLES:
        yield _with_aliases(table_name, _load_strata_arrow_table(project_db, table_name, columns))
    elif table_name in SQLITE_CONTROL_TABLES:
        yield _load_sqlite_control_table(project_db, table_name)
    else:
        raise KeyError(f"Unknown table '{table_name}'.")


def _order(spec: QuerySpec) -> list[tuple[str, str]]:
    return [(o[1:], "descending") if o.startswith("-") else (o, "ascending") for o in spec.order]


def _filtered(project_db, spec: QuerySpec, fields: Sequence[str]) -> Iterator[pa.Table]:
    """The tables of ``spec.table`` whose rows match ``spec.filters``, holding at least ``fields``,
    the filtered and the ordered columns (all of them when ``fields`` is empty)."""
    from ms_flow.core.database.sqlite_utils import converting_types
    from ms_flow.query import filters_expr

    where = filters_expr(spec.filters, types=converting_types(spec.table),
                         subquery=lambda sub: _subquery_values(project_db, sub))
    columns = None if not fields else {*fields, *(where.columns if where is not None else ()),
                                       *(name for name, _ in _order(spec))}
    name = ":".join((spec.table, *map(str, spec.meta.get("derived_args", ()))))  # see derived_spec
    for table in _arrow_tables(project_db, name, columns):
        if where is not None and table.num_rows:
            table = table.filter(where.mask(table))
        if table.num_rows:
            yield table


def _spec_table(project_db, spec: QuerySpec) -> pa.Table:
    """The rows ``spec`` selects (its fields, all columns when none), ordered and paged as SQLite
    would (nulls first ascending, last descending; ties in stored order)."""
    fields = list(dict.fromkeys(spec.fields))
    stream, order = _filtered(project_db, spec, fields), _order(spec)
    stop = None if spec.limit is None else spec.offset + spec.limit
    if order and stop is not None:
        out = table_protocol.top(stream, order, stop)
    else:
        tables = []
        for table in stream:
            tables.append(table)
            if not order and stop is not None and sum(t.num_rows for t in tables) >= stop:
                break
        out = pa.concat_tables(tables, promote_options="default") if tables else None
        if out is not None and order:
            out = out.take(table_protocol.sort_indices(out, order))
    if out is None:
        return pa.table({name: pa.array([], pa.null()) for name in fields})
    out = out.slice(spec.offset, spec.limit)
    return out.select(fields) if fields else out


def _subquery_values(project_db, spec: QuerySpec):
    """The non-null values of a one-field subquery: a bitset when they are ids that fit one."""
    if len(spec.fields) != 1:
        raise ValueError("Subquery filters require a spec projecting exactly one field.")
    values = _spec_table(project_db, spec).column(0).drop_null()
    if pa.types.is_integer(values.type) and len(values):
        ids = values.to_numpy()
        if int(ids.min()) >= 0 and is_dense(ids):
            return IdSet.from_ids(ids)
    return values.to_pylist()


# -- Table plans: what a UI table shows, read over Arrow ------------------------------------------

def derived(build, *args) -> str:
    """The name expressions :func:`ms_flow.table.lookup` a table by that ``build(project_db,
    *args)`` makes per read (an aggregate the main rows look up). The name carries the function's
    import path, so the engine's process resolves it without the view's module imported; ``args``
    are text, ``:`` not allowed."""
    return ":".join((f"{build.__module__}.{build.__qualname__}", *map(str, args)))


def derived_spec(build, *args, **spec) -> QuerySpec:
    """A :class:`QuerySpec` over a :func:`derived` table: the args travel in ``meta`` (a QuerySpec
    table is an identifier, ``:`` not allowed)."""
    return QuerySpec(table=f"{build.__module__}.{build.__qualname__}",
                     meta={"derived_args": [str(a) for a in args]}, **spec)


# What was worked out of a project's tables and still holds: (project db, what) -> (its
# `change_stamp`, the value), the last used last.
_KEPT: "OrderedDict[tuple, tuple[Any, Any]]" = OrderedDict()
_KEPT_BYTES = 128 << 20
_KEPT_LOCK = threading.Lock()


def _kept(project_db, what: tuple, build):
    """``build()`` (an array or a table), kept until anything is written to the project."""
    store = resolve_project_store(project_db)
    if (stamp := store.change_stamp()) is None:  # inside a publication
        return build()
    key = (str(store.db_path), *what)
    with _KEPT_LOCK:
        if (hit := _KEPT.get(key)) is not None and hit[0] == stamp:
            _KEPT.move_to_end(key)
            return hit[1]
    value = build()
    with _KEPT_LOCK:
        _KEPT[key] = stamp, value
        _KEPT.move_to_end(key)
        while sum(kept.nbytes for _stamp, kept in _KEPT.values()) > _KEPT_BYTES:
            _KEPT.popitem(last=False)
    return value


def arrow_table(project_db, name: str, columns: Iterable[str] | None = None,
                ids: Iterable[int] | None = None) -> pa.Table:
    """A table by name (Strata, control or :func:`derived`) with its view aliases. ``columns``
    (at least these) and ``ids`` (None: all) narrow the molecules and the tables of plain rows."""
    path, *args = name.split(":")
    if path.startswith("amdockvs."):  # derived: only this package's functions are ever imported
        module, _, function = path.rpartition(".")
        return _kept(project_db, (name,),
                     lambda: getattr(importlib.import_module(module), function)(project_db, *args))
    if name == "amd_molecules" and ids is not None:
        aliases = _VIEW_ALIASES[name]
        wanted = None if columns is None else [
            *(n for n in MOLECULE_TABLE_SCHEMA.names if n in set(columns)),
            *(src for alias, (src, _fill) in aliases.items() if alias in set(columns))]
        return _with_aliases(name, StrataMoleculeStore(project_db).table(
            include_excluded=True, columns=wanted, ids={int(i) for i in ids}))
    if name in _ROW_STORES and ids is not None:
        return _with_aliases(name, _load_strata_arrow_table(project_db, name, None, ids))
    tables = list(_arrow_tables(project_db, name, None if columns is None else set(columns)))
    if not tables:
        return MOLECULE_TABLE_SCHEMA.empty_table() if name == "amd_molecules" else pa.table({})
    return pa.concat_tables(tables, promote_options="default")


def _walk(expr):
    yield expr
    for arg in expr.args:
        if isinstance(arg, table_protocol.Expr):
            yield from _walk(arg)


_FEW_MOLECULES = 10_000  # more of them than this are read as a filtered scan


def _lookups(project_db, exprs, base: pa.Table) -> dict[str, pa.Table]:
    """The tables the lookups of ``exprs`` read; molecules only for the keys ``base`` holds."""
    wanted: dict[str, set[str]] = {}
    keys: dict[str, list] = {}
    for expr in exprs:
        for node in _walk(expr):
            if node.op == "lookup":
                name, key_col, value_col = node.args[1:]
                wanted.setdefault(name, set()).update((key_col, value_col))
                keys.setdefault(name, []).append(node.args[0])
    loaded: dict[str, pa.Table] = {}
    for name, columns in wanted.items():
        if name == "amd_molecules":
            # ponytail: a key that is itself a lookup is not narrowed by; molecules keyed by base only
            ids = [pc.unique(_array(key.evaluate(base))) for key in keys[name] if not key.tables]
            ids = pa.concat_arrays([a.cast(pa.int64()) for a in ids]).drop_null() if ids else pa.array([], pa.int64())
            if len(ids) <= _FEW_MOLECULES or not is_dense(ids):
                loaded[name] = arrow_table(project_db, name, columns, ids=ids.to_pylist())
            else:  # whole shards are read either way: one pass over the columns, keeping these
                keep = table_protocol.col("id").in_ids(IdSet.from_ids(ids.to_numpy()))
                loaded[name] = pa.concat_tables([t.filter(keep.mask(t)) for t in _arrow_tables(project_db, name, columns)])
        else:
            loaded[name] = arrow_table(project_db, name, columns)
    return loaded


def _array(value):
    return value if not isinstance(value, pa.Scalar) else pa.array([value.as_py()])


def plan_count(project_db, table: str, where=None, columns: Iterable[str] = ()) -> int:
    if _by_id(table):
        return len(_plan_ids(project_db, table, where))
    return plan_frame(project_db, table, where, need=columns)[0].num_rows


def _by_id(table: str) -> bool:
    """Whether the rows of ``table`` can be read by id."""
    return table == "amd_molecules" or (table in _ROW_STORES and "id" in _ROW_STORES[table].SCHEMA.names)


def plan_frame(project_db, table, where=None, order=(), need: Iterable[str] | None = None):
    """``table`` filtered by ``where`` (an ``Expr``) and the lookup tables it and ``order`` read.
    ``need``: only ``id``, these columns and what ``where`` and ``order`` read; None: every stored
    column (except for the molecules, always narrow)."""
    exprs = [e for e in (where, *(e for e, _ in order)) if e is not None]
    columns = set(need or ()).union(*(e.columns for e in exprs))
    base = arrow_table(project_db, table, {"id", *columns} if need is not None or table == "amd_molecules" else None)
    lookups = _lookups(project_db, exprs, base)
    if where is not None and base.num_rows:
        base = base.filter(where.mask(base, lookups))
    return base, lookups


def _plan_ids(project_db, table: str, where=None, order=()) -> np.ndarray:
    """The ids of the rows of ``table`` where ``where`` holds, by ``order``: what the count of a
    table view and every page of it share."""
    def build():
        frame, lookups = plan_frame(project_db, table, where, order, need=())
        ids = frame["id"].to_numpy()
        return ids[table_protocol.sort_indices(frame, order, lookups).to_numpy()] if order and len(ids) else ids

    return _kept(project_db, (table, pickle.dumps((where, tuple(order)))), build)


def plan_rows(project_db, table: str, *, where=None, order=(), pk: str | None = None,
              columns: Mapping[str, Any] | None = None, offset: int = 0, limit: int | None = None,
              after=None, after_id: int | None = None, ids_only: bool = False) -> list:
    """The rows of ``table`` matching ``where`` (an ``Expr``), sorted by ``order`` (``(Expr,
    direction)`` pairs), from ``offset``, or the one after row ``after_id`` (``after``, an ``Expr``,
    tells where to go on when that row is gone), at most ``limit``: every stored column plus each of
    ``columns`` (``{name: Expr}``) evaluated on the page only. ``ids_only``: the page's ``pk``
    values, no row read."""
    if _by_id(table) and not (ids_only and pk != "id"):
        ids = _plan_ids(project_db, table, where, order)
        if after is not None:
            at = np.flatnonzero(ids == after_id) if after_id is not None else ()
            if len(at):
                offset = int(at[0]) + 1
            else:
                left = np.isin(ids, _plan_ids(project_db, table, after if where is None else where & after))
                offset = int(np.argmax(left)) if left.any() else len(ids)
        ids = ids[int(offset):None if limit is None else int(offset) + int(limit)]
        if ids_only:
            return ids.tolist()
        page = arrow_table(project_db, table, None, ids=ids.tolist())
        if len(ids):
            at = pc.index_in(pa.array(ids), value_set=page["id"])
            page = page.take(at.drop_null())
        return plan_columns(project_db, page, columns).to_pylist()
    frame, lookups = plan_frame(project_db, table, where, order,
                                {*((pk,) if pk else ()), *(after.columns if after is not None else ())} if ids_only else None)
    if order and frame.num_rows:
        frame = frame.take(table_protocol.sort_indices(frame, order, lookups))
    if after is not None:
        hits = np.flatnonzero(after.mask(frame, lookups).to_numpy(zero_copy_only=False))
        offset = int(hits[0]) if len(hits) else frame.num_rows
    page = frame.slice(int(offset), limit)
    if ids_only:
        return page[pk].to_pylist()
    return plan_columns(project_db, page, columns).to_pylist()


def plan_columns(project_db, page: pa.Table, columns: Mapping[str, Any] | None) -> pa.Table:
    """``page`` with each of ``columns`` (``{name: Expr}``) evaluated on it, looking up what they read."""
    columns = dict(columns or {})
    if columns and page.num_rows:
        page_lookups = _lookups(project_db, columns.values(), page)
        values = {name: expr.evaluate(page, page_lookups) for name, expr in columns.items()}
        for name, value in values.items():  # a column may show something else under a stored name
            value = pa.repeat(value, page.num_rows) if isinstance(value, pa.Scalar) else value
            at = page.schema.get_field_index(name)
            page = page.set_column(at, name, value) if at >= 0 else page.append_column(name, value)
    return page


# ponytail: by-id reads up to this many rows; a larger scope still scans (a job's work, not a check's).
BY_ID_ROWS = 100_000


def _molecule_rows_by_id(project_db, spec: QuerySpec) -> Iterable[dict[str, Any]] | None:
    """The rows of a molecule spec the bitsets answer, read by id: shards holding none of its ids
    are not opened and the state is looked up for those ids only (5 receptors of 3.9M molecules:
    17 s and 600 MB through the whole-library scan). None when SQL has to answer."""
    from amdockvs.molecules import scope_ids

    fields = tuple(spec.fields or ())
    if (spec.query or spec.offset or tuple(spec.order) not in ((), ("id",))
            or not set(fields) <= {*MOLECULE_TABLE_SCHEMA.names, *_MOLECULE_ALIASES}):
        return None
    try:
        ids = scope_ids.spec_ids(project_db, spec)
    except (scope_ids.Unsupported, ValueError):
        return None
    wanted = ids.ids()[:spec.limit] if spec.limit is not None else ids.ids()
    if fields == ("id",):  # the bitset is the answer: no row is read, however many
        return ({"id": int(i)} for i in wanted)
    if len(wanted) > BY_ID_ROWS:
        return None
    if not len(wanted):
        return []
    columns = [_MOLECULE_ALIASES[n][0] if n in _MOLECULE_ALIASES else n for n in fields] or None
    table = StrataMoleculeStore(project_db).table(include_excluded=True, columns=columns,
                                                  ids={int(i) for i in wanted})
    for alias, (src, _expr) in _MOLECULE_ALIASES.items():
        if src in table.schema.names and alias not in table.schema.names:
            values = table[src] if alias == "extra_data" else pc.fill_null(table[src], "null")
            table = table.append_column(alias, values)
    table = table.sort_by("id")
    if fields:
        table = table.select(list(dict.fromkeys(fields)))
    return table.to_pylist()


def strata_ids(project_db, spec: QuerySpec, *, key: str = "id") -> list[int]:
    """Return integer IDs matching ``spec``."""
    id_spec = replace(spec, fields=(key,)) if spec.table else spec
    return [int(r[key]) for r in strata_rows(project_db, id_spec) if r.get(key) is not None]


# ---------------------------------------------------------------------------
# DTO hydration from flat row dicts
# ---------------------------------------------------------------------------

def _hydrate_dto(model_class: type, row: Mapping[str, Any]) -> Any:
    tname = str(getattr(model_class, "__tablename__", "") or "")
    if tname == "amd_molecules":
        return _molecule_record_from_dict(row)
    if tname == "amd_molecule_models":
        return MoleculeModelStore.to_record(row)
    if tname == "amd_molecule_representations":
        return MoleculeRepresentationStore.to_record(row)
    if tname == "amd_binding_sites":
        return BindingSiteStore.to_record(row)
    if tname == "amd_complexes":
        return ComplexStore.to_record(row)
    if tname == "amd_ligand_activities":
        return ActivityStore.to_record(row)
    if tname == "amd_fingerprint_records":
        return FingerprintStore.to_record(row)
    if tname == "amd_descriptor_blocks":
        return DescriptorBlockStore.to_record(row)
    if tname == "amd_ligand_preps":
        return LigandPrepStore.to_record(row)
    if tname == "amd_receptor_preps":
        return ReceptorPrepStore.to_record(row)
    if tname == "amd_screening_targets":
        return ScreeningTargetStore.to_record(row)
    if tname == "amd_docking_results":
        return DockingResultStore.to_record(row)
    if tname == "amd_interaction_results":
        return InteractionStore.to_record(row)
    if tname == "amd_qsar_model_members":
        return QSARModelMemberStore.to_record(row)
    if tname == "amd_qsar_predictions":
        return QSARPredictionStore.to_record(row)
    fields = getattr(model_class, "model_fields", {})
    clean = {k: v for k, v in row.items() if k in fields}
    return model_class(**clean)


def _pk_name_for(model_class: type | None) -> str | None:
    if model_class is None:
        return None
    tname = str(getattr(model_class, "__tablename__", "") or "")
    if tname in (
        "amd_molecules", "amd_molecule_models", "amd_binding_sites", "amd_complexes",
        "amd_ligand_activities", "amd_receptor_preps", "amd_docking_results",
        "amd_interaction_results", "amd_qsar_predictions",
    ):
        return "id"
    if tname in ("amd_ligand_preps", "amd_molecule_representations", "amd_fingerprint_records", "amd_descriptor_blocks"):
        return "molecule_id"
    if tname == "amd_screening_targets":
        return "receptor_entity_id"
    if tname == "amd_qsar_model_members":
        return "molecule_id"
    try:
        pks = list(model_class.__table__.primary_key.columns)
        if pks:
            return str(pks[0].name)
    except Exception:
        pass
    return "id" if "id" in getattr(model_class, "model_fields", {}) else None


__all__ = [
    "ALL_KNOWN_TABLES",
    "SQLITE_CONTROL_TABLES",
    "STRATA_TABLES",
    "StrataScope",
    "is_strata_model",
    "strata_count",
    "strata_ids",
    "strata_pages",
    "strata_rows",
]
