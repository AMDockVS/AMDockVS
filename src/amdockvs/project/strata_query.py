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
import re
from dataclasses import dataclass, field, replace
from typing import Any, Iterable, Iterator, Mapping, Sequence

import duckdb
import pyarrow as pa
import pyarrow.compute as pc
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

    def __and__(self, other: "StrataScope") -> "StrataScope":
        return StrataScope(
            f"(({self.sql}) AND ({other.sql}))",
            (*self.params, *other.params),
            tuple(dict.fromkeys((*self.tables, *other.tables))),
        )

    def __or__(self, other: "StrataScope") -> "StrataScope":
        return StrataScope(
            f"(({self.sql}) OR ({other.sql}))",
            (*self.params, *other.params),
            tuple(dict.fromkeys((*self.tables, *other.tables))),
        )

    @classmethod
    def from_ids(cls, ids: Iterable[int], *, column: str = "main.id") -> "StrataScope":
        vals = sorted({int(x) for x in ids if x is not None})
        if not vals:
            return cls("1 = 0")
        placeholders = ", ".join("?" for _ in vals)
        return cls(f"{column} IN ({placeholders})", tuple(vals))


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
    sql, bind = spec.compile()
    return strata_query_rows(project_db, sql, bind)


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
    if spec.table and spec.limit is None and not spec.offset:
        # A count loads only the columns its filters name: `*` would load every column (records too).
        spec = replace(spec, fields=("id",) if spec.table == "amd_molecules" else spec.fields, order=())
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
    sql, params = spec.compile()
    with open_strata_duckdb(project_db, sql=sql) as con:
        rows = con.execute(sql, _normalize_params(params)).fetch_record_batch(max(1, int(page_size)))
        for batch in rows:
            yield from batch.to_pylist()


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
