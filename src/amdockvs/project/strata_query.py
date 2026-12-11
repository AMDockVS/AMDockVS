"""DuckDB-over-Arrow query engine for Strata-only AMDockVS. Qt-free: the API runs headless.

All 15 high-cardinality domain datasets live in Strata ``.arrows`` containers / Arrow IPC
sidecars; ``project.db`` holds only the 9 ``ms_*`` catalog tables + 6 O(operations) ``amd_*``
control tables. This module exposes:

1. ``open_strata_duckdb`` / ``strata_query_rows`` / ``strata_query_scalar`` / ``strata_query_table``
   for fast analytical SQL across Strata Arrow tables and the small SQLite control tables.
2. ``strata_rows`` / ``strata_count`` / ``strata_pages`` / ``strata_ids`` — drop-in Strata
   executors for any ``ms_flow.query.QuerySpec`` (including nested subqueries).
3. ``StrataExpr`` and ``StrataScope`` — declarative SQL expression / WHERE-clause descriptors
   replacing SQLAlchemy column expressions and ``set_external_clause`` predicates.

The ``SmartTableView`` query builder on top of it is ``ui.catalog.strata_query_builder``.
"""
from __future__ import annotations

import contextlib
import importlib
import re
from dataclasses import dataclass, field, replace
from typing import Any, Iterable, Iterator, Mapping, Sequence

import duckdb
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
class StrataExpr:
    """Computed SQL expression evaluated by ``StrataQueryBuilder`` inside DuckDB.

    The main queried table is always aliased as ``main``.
    """

    sql: str
    params: tuple[Any, ...] = ()
    tables: tuple[str, ...] = ()

    def __sub__(self, other: "StrataExpr") -> "StrataExpr":
        if not isinstance(other, StrataExpr):
            return StrataExpr(f"(({self.sql}) - ?)", (*self.params, other), self.tables)
        return StrataExpr(
            f"(({self.sql}) - ({other.sql}))",
            (*self.params, *other.params),
            tuple(dict.fromkeys((*self.tables, *other.tables))),
        )

    def __add__(self, other: "StrataExpr") -> "StrataExpr":
        if not isinstance(other, StrataExpr):
            return StrataExpr(f"(({self.sql}) + ?)", (*self.params, other), self.tables)
        return StrataExpr(
            f"(({self.sql}) + ({other.sql}))",
            (*self.params, *other.params),
            tuple(dict.fromkeys((*self.tables, *other.tables))),
        )


@dataclass(frozen=True)
class StrataScope:
    """Declarative WHERE predicate passed to ``SmartTableView.set_external_clause``."""

    sql: str
    params: tuple[Any, ...] = ()
    tables: tuple[str, ...] = ()
    # The same predicate as bitsets, for readers that skip SQL: the ids every one of these
    # relation specs selects are out. Empty: the SQL is the only form. `&` and `|` drop it.
    not_in_all: tuple[Any, ...] = field(default=(), compare=False)
    # The same predicate as a table expression (`ms_flow.table.Expr`) over the main table: with
    # it the tables read Arrow, without DuckDB. None: SQL only. `&` / `|` keep it when both have it.
    expr: Any = field(default=None, compare=False)

    def __and__(self, other: "StrataScope") -> "StrataScope":
        return StrataScope(
            f"(({self.sql}) AND ({other.sql}))",
            (*self.params, *other.params),
            tuple(dict.fromkeys((*self.tables, *other.tables))),
            expr=None if self.expr is None or other.expr is None else self.expr & other.expr,
        )

    def __or__(self, other: "StrataScope") -> "StrataScope":
        return StrataScope(
            f"(({self.sql}) OR ({other.sql}))",
            (*self.params, *other.params),
            tuple(dict.fromkeys((*self.tables, *other.tables))),
            expr=None if self.expr is None or other.expr is None else self.expr | other.expr,
        )

    @classmethod
    def from_ids(cls, ids: Iterable[int], *, column: str = "main.id") -> "StrataScope":
        idset = ids if isinstance(ids, IdSet) else IdSet.from_ids([x for x in ids if x is not None])
        vals = idset.ids().tolist()
        if not vals:
            return cls("1 = 0", expr=table_protocol.lit(False))
        placeholders = ", ".join("?" for _ in vals)
        return cls(f"{column} IN ({placeholders})", tuple(vals),
                   expr=table_protocol.col(column.split(".")[-1]).in_ids(idset))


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

_TABLE_NAME_RE = re.compile(r"\b((?:amd|ms)_[a-z0-9_]+)\b")


def is_strata_model(model_class: type | None) -> bool:
    if model_class is None:
        return False
    tname = str(getattr(model_class, "__tablename__", "") or "")
    return tname in STRATA_TABLES


_MOLECULE_ALIASES = {"pains_matches": ("pains_matches_json", "COALESCE(pains_matches_json, 'null')"),
                     "extra_data": ("extra_data_json", "extra_data_json")}


def _molecule_columns(sql: str) -> list[str] | None:
    """The ``amd_molecules`` columns ``sql`` names; None when it may take them all (a ``*``).
    ponytail: any word equal to a column name counts, so it may load a column it does not need."""
    if re.search(r"SELECT\s+(?:DISTINCT\s+)?\*|,\s*\*|\bamd_molecules\.\*", sql, re.I):
        return None
    for alias in re.findall(r"\bamd_molecules\s+(?:AS\s+)?([A-Za-z_]\w*)", sql, re.I):
        if re.search(rf"\b{alias}\.\*", sql, re.I):
            return None
    words = {w.lower() for w in re.findall(r"[A-Za-z_]\w*", sql)}
    names = [n for n in MOLECULE_TABLE_SCHEMA.names if n in words]
    return names + [src for alias, (src, _expr) in _MOLECULE_ALIASES.items() if alias in words and src not in names]


def _load_strata_arrow_table(project_db, table_name: str, sql: str = "",
                             ids: set[int] | None = None) -> tuple[pa.Table, str | None]:
    """Return ``(arrow_table, optional_view_select_sql)`` for a Strata dataset. ``sql``: the query
    it is loaded for; given, ``amd_molecules`` loads only the columns it names, and a query that
    scans it once gets a stream of batches (a reader) instead of the whole table in memory.
    ``ids``: only these molecules (the ones a joined table references)."""
    if table_name == "amd_molecules":
        store, columns = StrataMoleculeStore(project_db), _molecule_columns(sql) if sql else None
        once = len(re.findall(r"\bamd_molecules\b", sql, re.I)) == 1
        tbl = (store.table(include_excluded=True, columns=columns, ids=ids) if ids is not None
               else store.reader(columns=columns) if once
               else store.table(include_excluded=True, columns=columns))
        extra = "".join(f", {expr} AS {alias}" for alias, (src, expr) in _MOLECULE_ALIASES.items()
                        if src in tbl.schema.names)
        return tbl, f"SELECT *{extra} FROM __raw_amd_molecules"
    if table_name == "amd_molecule_models":
        return MoleculeModelStore(project_db).table(), None
    if table_name == "amd_molecule_representations":
        return MoleculeRepresentationStore(project_db).table(), None
    if table_name == "amd_binding_sites":
        tbl = BindingSiteStore(project_db).table()
        return tbl, (
            "SELECT *, flex_residues_json AS flex_residues, "
            "extra_data_json AS extra_data FROM __raw_amd_binding_sites"
        )
    if table_name == "amd_complexes":
        tbl = ComplexStore(project_db).table()
        return tbl, "SELECT *, metadata_json AS metadata FROM __raw_amd_complexes"
    if table_name == "amd_ligand_activities":
        return ActivityStore(project_db).table(), None
    if table_name == "amd_fingerprint_records":
        return FingerprintStore(project_db).table(), None
    if table_name == "amd_descriptor_blocks":
        return DescriptorBlockStore(project_db).table(), None
    if table_name == "amd_ligand_preps":
        return LigandPrepStore(project_db).table(), None
    if table_name == "amd_receptor_preps":
        return ReceptorPrepStore(project_db).table(), None
    if table_name == "amd_screening_targets":
        tbl = ScreeningTargetStore(project_db).table()
        return tbl, "SELECT *, receptor_entity_id AS receptor_molecule_id FROM __raw_amd_screening_targets"
    if table_name == "amd_docking_results":
        tbl = DockingResultStore(project_db).table()
        return tbl, "SELECT *, extra_json AS extra FROM __raw_amd_docking_results"
    if table_name == "amd_interaction_results":
        tbl = InteractionStore(project_db).table()
        return tbl, "SELECT *, geometry_json AS geometry FROM __raw_amd_interaction_results"
    if table_name == "amd_qsar_model_members":
        return QSARModelMemberStore(project_db).table(), None
    if table_name == "amd_qsar_predictions":
        return QSARPredictionStore(project_db).table(), None
    if table_name == "amd_molecule_set_members":
        sids: list[int] = []
        mids: list[int] = []
        ms = MoleculeSetStore(project_db)
        for srow in ms.list_sets():
            sid = int(srow["id"])
            for mid in ms.members(sid):
                sids.append(sid)
                mids.append(int(mid))
        tbl = pa.table(
            {"set_id": pa.array(sids, type=pa.int64()), "molecule_id": pa.array(mids, type=pa.int64())}
        )
        return tbl, None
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


def _referenced_tables(sql: str, extra: Iterable[str] = ()) -> set[str]:
    found = {m for m in _TABLE_NAME_RE.findall(sql or "") if m in ALL_KNOWN_TABLES}
    for t in extra:
        if t in ALL_KNOWN_TABLES:
            found.add(t)
    return found


def _joined_molecule_ids(sql: str, loaded: list[pa.Table]) -> set[int] | None:
    """The molecules a query that only JOINs ``amd_molecules`` can reach: the ``*molecule_id``
    values of the other Strata tables it reads (results, predictions, activities). None: the
    query reads molecules on their own (``FROM amd_molecules``, a subquery too) or no table names them.
    ponytail: assumes the join is on ``id``; a set of Python ints, fine up to a few million rows."""
    if not loaded or re.search(r"\bFROM\s+amd_molecules\b", sql, re.I):
        return None
    columns = [tbl[name] for tbl in loaded if isinstance(tbl, pa.Table)
               for name in tbl.schema.names if name.endswith("molecule_id")]
    if not columns:
        return None
    return {int(i) for column in columns for i in pc.unique(column).drop_null().to_pylist()}


@contextlib.contextmanager
def open_strata_duckdb(
    project_db,
    *,
    sql: str = "",
    tables: Iterable[str] = (),
    molecule_ids: set[int] | None = None,
) -> Iterator[duckdb.DuckDBPyConnection]:
    """Open an in-memory DuckDB connection with only the referenced Strata/SQLite tables registered.
    ``molecule_ids``: ``amd_molecules`` holds only these (the query's filters are a subset of them)."""
    store = resolve_project_store(project_db)
    needed = _referenced_tables(sql, tables)
    con = duckdb.connect(database=":memory:")
    loaded: list[pa.Table] = []
    try:
        for tname in sorted(needed, key=lambda name: (name == "amd_molecules", name)):  # molecules last
            if tname in STRATA_TABLES:
                ids = (None if tname != "amd_molecules" else molecule_ids if molecule_ids is not None
                       else _joined_molecule_ids(sql, loaded))
                tbl, view_sql = _load_strata_arrow_table(store, tname, sql, ids=ids)
                loaded.append(tbl)
                if view_sql is not None:
                    con.register(f"__raw_{tname}", tbl)
                    con.execute(f"CREATE VIEW {tname} AS {view_sql}")
                else:
                    con.register(tname, tbl)
            elif tname in SQLITE_CONTROL_TABLES:
                tbl = _load_sqlite_control_table(store, tname)
                con.register(tname, tbl)
        yield con
    finally:
        con.close()


def _normalize_params(params: Sequence[Any] | None) -> list[Any]:
    if not params:
        return []
    return list(params)


def strata_query_rows(
    project_db,
    sql: str,
    params: Sequence[Any] = (),
    *,
    tables: Iterable[str] = (),
    molecule_ids: set[int] | None = None,
) -> list[dict[str, Any]]:
    """Run SQL against Strata Arrow tables + SQLite control tables and return dicts."""
    with open_strata_duckdb(project_db, sql=sql, tables=tables, molecule_ids=molecule_ids) as con:
        cur = con.execute(sql, _normalize_params(params))
        cols = [d[0] for d in (cur.description or ())]
        return [dict(zip(cols, row)) for row in cur.fetchall()]


def strata_query_scalar(
    project_db,
    sql: str,
    params: Sequence[Any] = (),
    *,
    tables: Iterable[str] = (),
    molecule_ids: set[int] | None = None,
    default: Any = None,
) -> Any:
    with open_strata_duckdb(project_db, sql=sql, tables=tables, molecule_ids=molecule_ids) as con:
        row = con.execute(sql, _normalize_params(params)).fetchone()
        return default if row is None else row[0]


def strata_query_table(
    project_db,
    sql: str,
    params: Sequence[Any] = (),
    *,
    tables: Iterable[str] = (),
) -> pa.Table:
    with open_strata_duckdb(project_db, sql=sql, tables=tables) as con:
        return con.execute(sql, _normalize_params(params)).fetch_arrow_table()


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
    query: str = "",
    params: Iterable[Any] = (),
) -> QuerySpec:
    if isinstance(table, QuerySpec):
        return table
    return QuerySpec(
        table=str(table or ""),
        fields=tuple(fields or ()),
        filters=dict(filters or {}),
        order=tuple(order or ()),
        limit=limit,
        offset=offset,
        query=query,
        params=tuple(params or ()),
    )


def strata_rows(
    project_db,
    table: str | QuerySpec = "",
    *,
    fields: Sequence[str] | None = None,
    filters: Mapping[str, Any] | None = None,
    order: Sequence[str] | None = None,
    limit: int | None = None,
    offset: int = 0,
    query: str = "",
    params: Iterable[Any] = (),
) -> list[dict[str, Any]]:
    """Execute a ``QuerySpec`` (or raw SQL) against Strata + SQLite control tables."""
    spec = _as_spec(
        table, fields=fields, filters=filters, order=order,
        limit=limit, offset=offset, query=query, params=params,
    )
    if spec.table == "amd_molecules" and (rows := _molecule_rows_by_id(project_db, spec)) is not None:
        return list(rows)
    if spec.table:
        return _spec_table(project_db, spec).to_pylist()
    return strata_query_rows(project_db, spec.query, spec.params)


def strata_count(
    project_db,
    table: str | QuerySpec = "",
    *,
    filters: Mapping[str, Any] | None = None,
    limit: int | None = None,
    offset: int = 0,
    query: str = "",
    params: Iterable[Any] = (),
) -> int:
    """Count rows matching a ``QuerySpec`` against Strata + SQLite control tables."""
    spec = _as_spec(
        table, filters=filters, limit=limit, offset=offset, query=query, params=params,
    )
    if spec.table:
        if spec.limit is None and not spec.offset:
            return sum(t.num_rows for t in _filtered(project_db, spec, ("id",)))  # reads only what it filters
        return _spec_table(project_db, spec).num_rows
    sql, bind = spec.compile()
    count_sql = f"SELECT COUNT(*) FROM ({sql}) AS _strata_cnt"
    return int(strata_query_scalar(project_db, count_sql, bind, default=0) or 0)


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
    if spec.table:
        stream = ((_spec_table(project_db, spec),) if spec.order or spec.limit is not None or spec.offset
                  else _filtered(project_db, spec, spec.fields))
        for table in stream:
            for batch in table.to_batches(max_chunksize=max(1, int(page_size))):
                yield from batch.to_pylist()
        return
    sql, params = spec.compile()
    with open_strata_duckdb(project_db, sql=sql) as con:
        rows = con.execute(sql, _normalize_params(params)).fetch_record_batch(max(1, int(page_size)))
        for batch in rows:
            yield from batch.to_pylist()


# -- QuerySpec over Arrow: filters as table expressions, subqueries as bitsets ------------------

# The columns the DuckDB views added: alias -> (stored column, fill for a null).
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
    these (None: all); only ``amd_molecules`` reads less, one shard batch at a time."""
    if table_name.startswith("amdockvs."):  # a derived table: a QuerySpec may read one too
        yield arrow_table(project_db, table_name)
    elif table_name == "amd_molecules":
        aliases = _VIEW_ALIASES[table_name]
        wanted = None if columns is None else [
            *(n for n in MOLECULE_TABLE_SCHEMA.names if n in columns),
            *(src for alias, (src, _fill) in aliases.items() if alias in columns)] or ["id"]
        for batch in StrataMoleculeStore(project_db).reader(columns=wanted):
            yield _with_aliases(table_name, pa.Table.from_batches([batch]))
    elif table_name in STRATA_TABLES:
        yield _with_aliases(table_name, _load_strata_arrow_table(project_db, table_name)[0])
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


def arrow_table(project_db, name: str, columns: Iterable[str] | None = None,
                ids: Iterable[int] | None = None) -> pa.Table:
    """A table by name (Strata, control or :func:`derived`) with its view aliases. ``columns``/
    ``ids``: for ``amd_molecules`` only these (None: all); other tables are read whole."""
    path, *args = name.split(":")
    if path.startswith("amdockvs."):  # derived: only this package's functions are ever imported
        module, _, function = path.rpartition(".")
        return getattr(importlib.import_module(module), function)(project_db, *args)
    if name == "amd_molecules" and ids is not None:
        aliases = _VIEW_ALIASES[name]
        wanted = None if columns is None else [
            *(n for n in MOLECULE_TABLE_SCHEMA.names if n in set(columns)),
            *(src for alias, (src, _fill) in aliases.items() if alias in set(columns))]
        return _with_aliases(name, StrataMoleculeStore(project_db).table(
            include_excluded=True, columns=wanted, ids={int(i) for i in ids}))
    tables = list(_arrow_tables(project_db, name, None if columns is None else set(columns)))
    if not tables:
        return MOLECULE_TABLE_SCHEMA.empty_table() if name == "amd_molecules" else pa.table({})
    return pa.concat_tables(tables, promote_options="default")


def _walk(expr):
    yield expr
    for arg in expr.args:
        if isinstance(arg, table_protocol.Expr):
            yield from _walk(arg)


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
            ids = {int(i) for key in keys[name] if not key.tables
                   for i in pc.unique(_array(key.evaluate(base))).drop_null().to_pylist()}
            loaded[name] = arrow_table(project_db, name, columns, ids=ids)
        else:
            loaded[name] = arrow_table(project_db, name)
    return loaded


def _array(value):
    return value if not isinstance(value, pa.Scalar) else pa.array([value.as_py()])


def plan_count(project_db, table: str, where=None, columns: Iterable[str] = ()) -> int:
    return plan_frame(project_db, table, where, (), set(columns))[0].num_rows


def plan_frame(project_db, table, where=None, order=(), need=()):
    """``table`` filtered by ``where`` (an ``Expr``) and the lookup tables it and ``order`` read."""
    exprs = [e for e in (where, *(e for e, _ in order)) if e is not None]
    columns = set(need).union(*(e.columns for e in exprs))
    base = arrow_table(project_db, table, (columns or {"id"}) if table == "amd_molecules" else None)
    lookups = _lookups(project_db, exprs, base)
    if where is not None and base.num_rows:
        base = base.filter(where.mask(base, lookups))
    return base, lookups


def plan_rows(project_db, table: str, *, where=None, order=(), pk: str | None = None,
              columns: Mapping[str, Any] | None = None, offset: int = 0, limit: int | None = None,
              after=None, need: Iterable[str] = (), ids_only: bool = False) -> list:
    """The rows of ``table`` matching ``where`` (an ``Expr``), sorted by ``order`` (``(Expr,
    direction)`` pairs), from ``offset`` or from the first row ``after`` (an ``Expr``) holds, at
    most ``limit``: every stored column plus each of ``columns`` (``{name: Expr}``) evaluated on
    the page only. ``need``: columns ``after`` or ``pk`` read. ``ids_only``: the page's ``pk``
    values, no row read."""
    frame, lookups = plan_frame(project_db, table, where, order,
                                 {*need, *((pk,) if pk else ()), *(after.columns if after is not None else ())})
    if order and frame.num_rows:
        frame = frame.take(table_protocol.sort_indices(frame, order, lookups))
    if after is not None:
        hits = np.flatnonzero(after.mask(frame, lookups).to_numpy(zero_copy_only=False))
        offset = int(hits[0]) if len(hits) else frame.num_rows
    page = frame.slice(int(offset), limit)
    if ids_only:
        return page[pk].to_pylist()
    if table == "amd_molecules" and page.num_rows:  # the frame holds only what it filtered and sorted
        full = arrow_table(project_db, table, None, ids=page["id"].to_pylist())
        page = full.take(pc.index_in(page["id"], value_set=full["id"]))
    page = plan_columns(project_db, page, columns)
    return page.to_pylist()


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
# DTO hydration from flat DuckDB row dicts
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
    "StrataExpr",
    "StrataScope",
    "is_strata_model",
    "open_strata_duckdb",
    "strata_count",
    "strata_ids",
    "strata_pages",
    "strata_query_rows",
    "strata_query_scalar",
    "strata_query_table",
    "strata_rows",
]
