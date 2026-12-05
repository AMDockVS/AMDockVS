"""DuckDB-over-Arrow query engine and SmartTableView QueryBuilder for Strata-only AMDockVS.

All 15 high-cardinality domain datasets live in Strata ``.arrows`` containers / Arrow IPC
sidecars; ``project.db`` holds only the 9 ``ms_*`` catalog tables + 6 O(operations) ``amd_*``
control tables. This module exposes:

1. ``open_strata_duckdb`` / ``strata_query_rows`` / ``strata_query_scalar`` / ``strata_query_table``
   for fast analytical SQL across Strata Arrow tables and the small SQLite control tables.
2. ``strata_rows`` / ``strata_count`` / ``strata_pages`` / ``strata_ids`` — drop-in Strata
   executors for any ``ms_flow.query.QuerySpec`` (including nested subqueries).
3. ``StrataExpr`` and ``StrataScope`` — declarative SQL expression / WHERE-clause descriptors
   replacing SQLAlchemy column expressions and ``set_external_clause`` predicates.
4. ``StrataQueryBuilder`` — full implementation of ``ms_components.ms_table.QueryBuilder``
   powering every UI ``SmartTableView`` directly over Strata.
"""
from __future__ import annotations

import contextlib
import re
from dataclasses import dataclass, replace
from typing import Any, Iterable, Iterator, Mapping, Sequence

import duckdb
import pyarrow as pa
import pyarrow.compute as pc
from ms_components.ms_table.table_config import (
    ColumnDef,
    FilterOperator,
    FilterSpec,
    SortSpec,
    TableConfig,
)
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
    query reads molecules on their own (``FROM amd_molecules``, a subquery) or no table names them.
    ponytail: assumes the join is on ``id``; a set of Python ints, fine up to a few million rows."""
    if not loaded or re.search(r"\bFROM\s+amd_molecules\b|\bIN\s*\(\s*SELECT\b", sql, re.I):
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
) -> Iterator[duckdb.DuckDBPyConnection]:
    """Open an in-memory DuckDB connection with only the referenced Strata/SQLite tables registered."""
    store = resolve_project_store(project_db)
    needed = _referenced_tables(sql, tables)
    con = duckdb.connect(database=":memory:")
    loaded: list[pa.Table] = []
    try:
        for tname in sorted(needed, key=lambda name: (name == "amd_molecules", name)):  # molecules last
            if tname in STRATA_TABLES:
                ids = _joined_molecule_ids(sql, loaded) if tname == "amd_molecules" else None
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
) -> list[dict[str, Any]]:
    """Run SQL against Strata Arrow tables + SQLite control tables and return dicts."""
    with open_strata_duckdb(project_db, sql=sql, tables=tables) as con:
        cur = con.execute(sql, _normalize_params(params))
        cols = [d[0] for d in (cur.description or ())]
        return [dict(zip(cols, row)) for row in cur.fetchall()]


def strata_query_scalar(
    project_db,
    sql: str,
    params: Sequence[Any] = (),
    *,
    tables: Iterable[str] = (),
    default: Any = None,
) -> Any:
    with open_strata_duckdb(project_db, sql=sql, tables=tables) as con:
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
    sql, params = spec.compile()
    with open_strata_duckdb(project_db, sql=sql) as con:
        rows = con.execute(sql, _normalize_params(params)).fetch_record_batch(max(1, int(page_size)))
        for batch in rows:
            yield from batch.to_pylist()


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


# ---------------------------------------------------------------------------
# StrataQueryBuilder (ms_components.ms_table.QueryBuilder protocol)
# ---------------------------------------------------------------------------

_SAFE_IDENT_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


def _quote_ident(name: str) -> str:
    if not _SAFE_IDENT_RE.match(name):
        raise ValueError(f"Invalid SQL identifier: {name!r}")
    return f'"{name}"'


class StrataQueryBuilder:
    """Drop-in ``QueryBuilder`` implementation backed by DuckDB over Strata Arrow tables."""

    _SPEC_OPS = {
        FilterOperator.EQ: "",
        FilterOperator.NEQ: "__ne",
        FilterOperator.LT: "__lt",
        FilterOperator.LTE: "__lte",
        FilterOperator.GT: "__gt",
        FilterOperator.GTE: "__gte",
        FilterOperator.IN: "__in",
        FilterOperator.NOT_IN: "__not_in",
        FilterOperator.IS_NULL: "__is_null",
        FilterOperator.NOT_NULL: "__is_not_null",
    }

    def __init__(self, db: Any, config: TableConfig):
        try:
            self._db = resolve_project_store(db) if db is not None else None
        except ValueError:
            self._db = None
        self._config = config
        self._table_name = str(getattr(config.model_class, "__tablename__", "") or "")
        self._pk_name = _pk_name_for(config.model_class)
        self._filters: list[FilterSpec] = list(config.default_filters or [])
        self._external: dict[str, list[FilterSpec]] = {}
        self._external_clauses: dict[str, Any] = {}
        self._sorts: list[SortSpec] = list(config.default_sort or [])
        self._page: int = 1
        self._page_size: int = int(config.page_size or 50)
        self._search_text: str = ""
        self._search_fields: list[str] = []

    # ── State mutators ─────────────────────────────────────────────────────

    def set_filters(self, filters: list[FilterSpec]) -> "StrataQueryBuilder":
        self._filters = list(filters)
        self._page = 1
        return self

    def add_filter(self, f: FilterSpec) -> "StrataQueryBuilder":
        self._filters = [x for x in self._filters if x.field != f.field]
        self._filters.append(f)
        self._page = 1
        return self

    def remove_filter(self, field: str) -> "StrataQueryBuilder":
        self._filters = [f for f in self._filters if f.field != field]
        self._page = 1
        return self

    def clear_filters(self) -> "StrataQueryBuilder":
        self._filters = []
        self._search_fields = []
        self._search_text = ""
        self._page = 1
        return self

    def set_external_filters(self, key: str, filters: list[FilterSpec]) -> "StrataQueryBuilder":
        if filters:
            self._external[key] = list(filters)
        else:
            self._external.pop(key, None)
        self._page = 1
        return self

    def clear_external_filters(self, key: str) -> "StrataQueryBuilder":
        self._external.pop(key, None)
        self._page = 1
        return self

    def set_external_clause(self, key: str, clause: Any) -> "StrataQueryBuilder":
        if clause is None:
            self._external_clauses.pop(key, None)
        else:
            self._external_clauses[key] = clause
        self._page = 1
        return self

    def set_search(self, text: str, fields: list[str]) -> "StrataQueryBuilder":
        self._search_text = str(text or "").strip()
        self._search_fields = list(fields or [])
        self._page = 1
        return self

    def remove_search(self) -> "StrataQueryBuilder":
        self._search_text = ""
        self._search_fields = []
        self._page = 1
        return self

    def set_sort(self, sorts: list[SortSpec]) -> "StrataQueryBuilder":
        self._sorts = list(sorts or [])
        self._page = 1
        return self

    def set_page(self, page: int) -> "StrataQueryBuilder":
        self._page = max(1, int(page))
        return self

    def set_page_size(self, size: int) -> "StrataQueryBuilder":
        self._page_size = max(1, int(size))
        self._page = 1
        return self

    # ── State getters ──────────────────────────────────────────────────────

    @property
    def current_page(self) -> int:
        return self._page

    @property
    def page_size(self) -> int:
        return self._page_size

    @property
    def active_filters(self) -> list[FilterSpec]:
        return list(self._filters)

    @property
    def active_sorts(self) -> list[SortSpec]:
        return list(self._sorts)

    def _all_filters(self) -> list[FilterSpec]:
        combined = list(self._filters)
        for flts in self._external.values():
            combined.extend(flts)
        return combined

    # ── SQL construction ───────────────────────────────────────────────────

    def _expr_columns(self) -> list[ColumnDef]:
        return [c for c in self._config.columns if c.expr is not None]

    def _resolve_expr(self, field_path: str) -> tuple[str, tuple[Any, ...], tuple[str, ...]] | None:
        col_def = self._config.column_by_field(field_path)
        if col_def is not None and col_def.expr is not None:
            if isinstance(col_def.expr, StrataExpr):
                return col_def.expr.sql, col_def.expr.params, col_def.expr.tables
            if isinstance(col_def.expr, str):
                return col_def.expr, (), ()
        if "." in field_path:
            return None
        if not _SAFE_IDENT_RE.match(field_path):
            return None
        return f"main.{_quote_ident(field_path)}", (), ()

    def _build_filter_sql(self, f: FilterSpec) -> tuple[str, list[Any], list[str]] | None:
        resolved = self._resolve_expr(f.field)
        if resolved is None:
            return None
        expr_sql, expr_params, expr_tables = resolved
        params = list(expr_params)
        tables = list(expr_tables)
        op = f.op
        v = f.value

        if op == FilterOperator.EQ:
            return f"({expr_sql}) = ?", [*params, v], tables
        if op == FilterOperator.NEQ:
            return f"({expr_sql}) != ?", [*params, v], tables
        if op == FilterOperator.LT:
            return f"({expr_sql}) < ?", [*params, v], tables
        if op == FilterOperator.LTE:
            return f"({expr_sql}) <= ?", [*params, v], tables
        if op == FilterOperator.GT:
            return f"({expr_sql}) > ?", [*params, v], tables
        if op == FilterOperator.GTE:
            return f"({expr_sql}) >= ?", [*params, v], tables
        if op == FilterOperator.LIKE:
            return f"CAST(({expr_sql}) AS VARCHAR) LIKE ?", [*params, str(v)], tables
        if op == FilterOperator.ILIKE:
            return f"LOWER(CAST(({expr_sql}) AS VARCHAR)) LIKE LOWER(?)", [*params, str(v)], tables
        if op == FilterOperator.IN:
            if isinstance(v, StrataExpr):
                return f"({expr_sql}) IN ({v.sql})", [*params, *v.params], [*tables, *v.tables]
            vals = list(v or ())
            if not vals:
                return "1 = 0", [], tables
            ph = ", ".join("?" for _ in vals)
            return f"({expr_sql}) IN ({ph})", [*params, *vals], tables
        if op == FilterOperator.NOT_IN:
            if isinstance(v, StrataExpr):
                return f"({expr_sql}) NOT IN ({v.sql})", [*params, *v.params], [*tables, *v.tables]
            vals = list(v or ())
            if not vals:
                return "1 = 1", [], tables
            ph = ", ".join("?" for _ in vals)
            return f"({expr_sql}) NOT IN ({ph})", [*params, *vals], tables
        if op == FilterOperator.IS_NULL:
            return f"({expr_sql}) IS NULL", params, tables
        if op == FilterOperator.NOT_NULL:
            return f"({expr_sql}) IS NOT NULL", params, tables
        return None

    def _build_where(self) -> tuple[str, list[Any], list[str]]:
        clauses: list[str] = []
        params: list[Any] = []
        tables: list[str] = [self._table_name]

        for f in self._all_filters():
            built = self._build_filter_sql(f)
            if built is not None:
                c_sql, c_params, c_tables = built
                clauses.append(c_sql)
                params.extend(c_params)
                tables.extend(c_tables)

        for ext in self._external_clauses.values():
            if isinstance(ext, StrataScope):
                clauses.append(f"({ext.sql})")
                params.extend(ext.params)
                tables.extend(ext.tables)
            elif isinstance(ext, str) and ext.strip():
                clauses.append(f"({ext})")

        if self._search_text and self._search_fields:
            pattern = f"%{self._search_text}%"
            or_parts: list[str] = []
            for sf in self._search_fields:
                resolved = self._resolve_expr(sf)
                if resolved is not None:
                    expr_sql, expr_params, expr_tables = resolved
                    or_parts.append(f"LOWER(CAST(({expr_sql}) AS VARCHAR)) LIKE LOWER(?)")
                    params.extend(expr_params)
                    params.append(pattern)
                    tables.extend(expr_tables)
            if or_parts:
                clauses.append("(" + " OR ".join(or_parts) + ")")

        where_sql = (" WHERE " + " AND ".join(clauses)) if clauses else ""
        return where_sql, params, tables

    def _build_order(self) -> tuple[str, list[Any], list[str]]:
        parts: list[str] = []
        params: list[Any] = []
        tables: list[str] = []
        for s in self._sorts:
            resolved = self._resolve_expr(s.field)
            if resolved is not None:
                expr_sql, expr_params, expr_tables = resolved
                direction = "DESC NULLS LAST" if s.descending else "ASC NULLS FIRST"
                parts.append(f"({expr_sql}) {direction}")
                params.extend(expr_params)
                tables.extend(expr_tables)
        if self._pk_name:
            parts.append(f"main.{_quote_ident(self._pk_name)} ASC")
        order_sql = (" ORDER BY " + ", ".join(parts)) if parts else ""
        return order_sql, params, tables

    def _build_select(self) -> tuple[str, list[Any], list[str], list[ColumnDef]]:
        expr_cols = self._expr_columns()
        select_parts = ["main.*"]
        params: list[Any] = []
        tables: list[str] = [self._table_name]
        for idx, col in enumerate(expr_cols):
            alias = f"__expr_{idx}__"
            if isinstance(col.expr, StrataExpr):
                select_parts.append(f"({col.expr.sql}) AS {_quote_ident(alias)}")
                params.extend(col.expr.params)
                tables.extend(col.expr.tables)
            elif isinstance(col.expr, str):
                select_parts.append(f"({col.expr}) AS {_quote_ident(alias)}")
        return ", ".join(select_parts), params, tables, expr_cols

    def _row_to_dict(
        self,
        row: Any,
        expr_cols: list[ColumnDef] | None = None,
    ) -> dict[str, Any]:
        expr_values: dict[str, Any] = {}
        if isinstance(row, Mapping):
            raw_dict = dict(row)
            for idx, col in enumerate(expr_cols or ()):
                expr_values[col.display_key] = raw_dict.pop(f"__expr_{idx}__", None)
            main_obj = _hydrate_dto(self._config.model_class, raw_dict)
        else:
            raw_dict = {}
            main_obj = row

        data: dict[str, Any] = {}
        cursor_values: dict[str, Any] = {}

        for col_def in self._config.columns:
            key = col_def.display_key
            if key in expr_values:
                value = expr_values[key]
            elif col_def.field in raw_dict:
                value = raw_dict[col_def.field]
            else:
                value = getattr(main_obj, col_def.field, None)
            cursor_values[key] = value
            if col_def.formatter is not None and value is not None:
                try:
                    value = col_def.formatter(value)
                except Exception:
                    pass
            data[key] = value

        data["__raw__"] = main_obj
        data["__cursor_values__"] = cursor_values
        return data

    # ── Execution API (matches ms_components QueryBuilder) ─────────────────

    def _db_open(self) -> bool:
        return self._db is not None and getattr(self._db, "engine", None) is not None

    def count(self) -> int:
        if not self._db_open():
            return 0
        where_sql, params, tables = self._build_where()
        sql = f"SELECT COUNT(*) FROM {self._table_name} AS main{where_sql}"
        return int(strata_query_scalar(self._db, sql, params, tables=tables, default=0) or 0)

    def all_ids(self) -> list[int]:
        if not self._pk_name or not self._db_open():
            return []
        where_sql, w_params, w_tables = self._build_where()
        order_sql, o_params, o_tables = self._build_order()
        sql = f"SELECT main.{_quote_ident(self._pk_name)} AS _pk FROM {self._table_name} AS main{where_sql}{order_sql}"
        rows = strata_query_rows(self._db, sql, [*w_params, *o_params], tables=[*w_tables, *o_tables])
        return [int(r["_pk"]) for r in rows if r.get("_pk") is not None]

    def cursor_of(self, row_dict: dict) -> tuple[Any, Any]:
        raw = row_dict.get("__raw__")
        pk_val = getattr(raw, self._pk_name, None) if (raw is not None and self._pk_name) else row_dict.get(self._pk_name)
        if not self._sorts:
            return (None, pk_val)
        sort = self._sorts[0]
        cvals = row_dict.get("__cursor_values__") or {}
        col_def = self._config.column_by_field(sort.field)
        key = col_def.display_key if col_def is not None else sort.field
        sort_val = cvals.get(key, row_dict.get(key))
        return (sort_val, pk_val)

    def _keyset_sql(self, cursor: tuple[Any, Any] | None) -> tuple[str, list[Any], list[str]] | None:
        if cursor is None or not self._pk_name:
            return None
        sort_val, pk_val = cursor
        pk_expr = f"main.{_quote_ident(self._pk_name)}"
        if not self._sorts:
            return f"({pk_expr} > ?)", [pk_val], []
        sort = self._sorts[0]
        resolved = self._resolve_expr(sort.field)
        if resolved is None:
            return f"({pk_expr} > ?)", [pk_val], []
        attr_sql, attr_params, attr_tables = resolved
        if sort_val is None:
            if not sort.descending:
                sql = f"(({attr_sql}) IS NOT NULL OR (({attr_sql}) IS NULL AND {pk_expr} > ?))"
                return sql, [*attr_params, *attr_params, pk_val], list(attr_tables)
            sql = f"(({attr_sql}) IS NULL AND {pk_expr} > ?)"
            return sql, [*attr_params, pk_val], list(attr_tables)
        if sort.descending:
            sql = (
                f"(({attr_sql}) < ? OR (({attr_sql}) = ? AND {pk_expr} > ?) OR ({attr_sql}) IS NULL)"
            )
            return sql, [*attr_params, sort_val, *attr_params, sort_val, pk_val, *attr_params], list(attr_tables)
        sql = f"(({attr_sql}) > ? OR (({attr_sql}) = ? AND {pk_expr} > ?))"
        return sql, [*attr_params, sort_val, *attr_params, sort_val, pk_val], list(attr_tables)

    def fetch_window_after(self, cursor: tuple[Any, Any] | None) -> tuple[list[dict], bool]:
        if not self._db_open():
            return [], False
        select_sql, s_params, s_tables, expr_cols = self._build_select()
        where_sql, w_params, w_tables = self._build_where()
        ks = self._keyset_sql(cursor)
        ks_params: list[Any] = []
        ks_tables: list[str] = []
        if ks is not None:
            ks_sql, ks_params, ks_tables = ks
            where_sql = f"{where_sql} AND {ks_sql}" if where_sql else f" WHERE {ks_sql}"
        order_sql, o_params, o_tables = self._build_order()
        limit = self._page_size + 1
        sql = f"SELECT {select_sql} FROM {self._table_name} AS main{where_sql}{order_sql} LIMIT ?"
        all_params = [*s_params, *w_params, *ks_params, *o_params, limit]
        all_tables = [*s_tables, *w_tables, *ks_tables, *o_tables]
        raw_rows = strata_query_rows(self._db, sql, all_params, tables=all_tables)
        has_more = len(raw_rows) > self._page_size
        out = [self._row_to_dict(r, expr_cols) for r in raw_rows[: self._page_size]]
        return out, has_more

    def fetch_after(self, cursor: tuple[Any, Any] | None) -> list[dict]:
        rows, _ = self.fetch_window_after(cursor)
        return rows

    def fetch_window_at(
        self,
        page_index: int,
        anchor: tuple[Any, Any] | None = None,
        anchor_page: int = 0,
    ) -> tuple[list[dict], bool]:
        if not self._db_open():
            return [], False
        select_sql, s_params, s_tables, expr_cols = self._build_select()
        where_sql, w_params, w_tables = self._build_where()
        order_sql, o_params, o_tables = self._build_order()
        offset = max(0, int(page_index)) * self._page_size
        limit = self._page_size + 1
        sql = f"SELECT {select_sql} FROM {self._table_name} AS main{where_sql}{order_sql} LIMIT ? OFFSET ?"
        all_params = [*s_params, *w_params, *o_params, limit, offset]
        all_tables = [*s_tables, *w_tables, *o_tables]
        raw_rows = strata_query_rows(self._db, sql, all_params, tables=all_tables)
        has_more = len(raw_rows) > self._page_size
        out = [self._row_to_dict(r, expr_cols) for r in raw_rows[: self._page_size]]
        return out, has_more

    def fetch(self) -> tuple[list[dict], int]:
        total = self.count()
        rows, _has_more = self.fetch_window_at(self._page - 1)
        return rows, total

    def to_query_spec(self) -> dict:
        filters: dict[str, Any] = {}
        for f in self._all_filters():
            col_def = self._config.column_by_field(f.field)
            if col_def is not None and col_def.expr is not None:
                raise ValueError(f"Column '{f.field}' filters on an expression; QuerySpec cannot carry it.")
            if "." in f.field:
                raise ValueError(f"Filter on joined field '{f.field}' has no QuerySpec equivalent.")
            if f.op in (FilterOperator.LIKE, FilterOperator.ILIKE):
                filters[f"{f.field}__contains"] = str(f.value).strip("%")
                continue
            suffix = self._SPEC_OPS.get(f.op)
            if suffix is None:
                raise ValueError(f"Filter operator {f.op} has no QuerySpec equivalent.")
            filters[f"{f.field}{suffix}"] = f.value

        if self._external_clauses:
            raise ValueError("External clauses cannot be exported to QuerySpec.")
        if self._search_text and self._search_fields:
            raise ValueError("Quick search (OR across columns) has no QuerySpec equivalent.")

        order = tuple(
            f"-{s.field}" if s.descending else s.field
            for s in self._sorts
            if "." not in s.field
        )
        return {"table": self._table_name, "filters": filters, "order": order}


__all__ = [
    "ALL_KNOWN_TABLES",
    "SQLITE_CONTROL_TABLES",
    "STRATA_TABLES",
    "StrataExpr",
    "StrataQueryBuilder",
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
