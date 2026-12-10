"""``ms_components.ms_table.QueryBuilder`` over Strata. A query whose columns, filters and scopes all
have a table-expression form (``ms_flow.table.Expr``) reads Arrow; any SQL piece sends it to DuckDB.

It lives in ``ui/`` because it speaks ``ms_table`` (Qt); ``project.strata_query`` stays Qt-free.
"""
from __future__ import annotations

import re
from typing import Any, Mapping

from ms_components.ms_table.table_config import ColumnDef, FilterOperator, FilterSpec, SortSpec, TableConfig
from ms_flow.core.database import resolve_project_store
from ms_flow.core.data.idset import IdSet
from ms_flow.table import Expr, all_of, any_of, col, lit

from amdockvs.project import table_reads
from amdockvs.project.strata_query import StrataExpr, StrataScope, _hydrate_dto, _pk_name_for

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

    # ── Arrow plan: the same query as table expressions, no DuckDB ─────────

    def _arrow_expr(self, field_path: str) -> Expr | None:
        col_def = self._config.column_by_field(field_path)
        if col_def is not None and isinstance(col_def.expr, Expr):
            return col_def.expr
        if "." in field_path or not _SAFE_IDENT_RE.match(field_path):
            return None
        return col(field_path)

    def _arrow_ready(self) -> bool:
        """Whether every piece of this query has a table-expression form (else SQL answers)."""
        if any(c.expr is not None and not isinstance(c.expr, Expr) for c in self._config.columns):
            return False
        if any(isinstance(f.value, StrataExpr) for f in self._all_filters()):
            return False
        return all(isinstance(c, Expr) or (isinstance(c, StrataScope) and c.expr is not None)
                   for c in self._external_clauses.values())

    def _arrow_filter(self, f: FilterSpec) -> Expr | None:
        e = self._arrow_expr(f.field)
        if e is None:
            return None
        op, v = f.op, f.value
        compare = {FilterOperator.EQ: "__eq__", FilterOperator.NEQ: "__ne__", FilterOperator.LT: "__lt__",
                   FilterOperator.LTE: "__le__", FilterOperator.GT: "__gt__", FilterOperator.GTE: "__ge__"}
        if op in compare:
            return getattr(e, compare[op])(v)
        if op in (FilterOperator.LIKE, FilterOperator.ILIKE):
            return e.like(str(v), ignore_case=op == FilterOperator.ILIKE)
        if op in (FilterOperator.IN, FilterOperator.NOT_IN):
            hit = (e.in_ids(v) if isinstance(v, IdSet) else e.isin([x for x in (v or ()) if x is not None])
                   if any(x is not None for x in (v or ())) else lit(False))
            return hit if op == FilterOperator.IN else (None if not v else ~hit)
        if op == FilterOperator.IS_NULL:
            return e.is_null()
        if op == FilterOperator.NOT_NULL:
            return e.is_valid()
        return None

    def _arrow_where(self) -> Expr | None:
        parts = [x for x in map(self._arrow_filter, self._all_filters()) if x is not None]
        parts += [c if isinstance(c, Expr) else c.expr for c in self._external_clauses.values()]
        if self._search_text and self._search_fields:
            hits = [e.like(f"%{self._search_text}%") for e in map(self._arrow_expr, self._search_fields)
                    if e is not None]
            if hits:
                parts.append(any_of(hits))
        return all_of(parts) if parts else None

    def _arrow_order(self) -> list[tuple[Expr, str]]:
        order = [(e, "descending" if s.descending else "ascending")
                 for s in self._sorts if (e := self._arrow_expr(s.field)) is not None]
        return order + ([(col(self._pk_name), "ascending")] if self._pk_name else [])

    def _arrow_after(self, cursor) -> Expr | None:
        """The rows after ``cursor`` in this order: `_keyset_sql` as an expression."""
        if cursor is None or not self._pk_name:
            return None
        sort_val, pk_val = cursor
        pk = col(self._pk_name)
        e = self._arrow_expr(self._sorts[0].field) if self._sorts else None
        if e is None:
            return pk > pk_val
        if sort_val is None:
            tail = e.is_null() & (pk > pk_val)
            return tail if self._sorts[0].descending else e.is_valid() | tail
        if self._sorts[0].descending:
            return (e < sort_val) | ((e == sort_val) & (pk > pk_val)) | e.is_null()
        return (e > sort_val) | ((e == sort_val) & (pk > pk_val))

    def _arrow_rows(self, *, offset: int = 0, limit: int | None = None, after=None) -> list[dict]:
        expr_cols = self._expr_columns()
        rows = table_reads.read(self._db, table_reads.plan_rows, self._table_name, dict(
            where=self._arrow_where(), order=self._arrow_order(), pk=self._pk_name,
            columns={f"__expr_{i}__": c.expr for i, c in enumerate(expr_cols)},
            offset=offset, limit=limit, after=self._arrow_after(after)))
        return rows

    # ── Execution API (matches ms_components QueryBuilder) ─────────────────

    def _scope(self) -> tuple:
        """The role / usage / type equalities of a molecule table: P2 loads only those molecules
        when they are few (Results' receptors among millions of ligands)."""
        from amdockvs.project.molecule_pages import PAGE_FILTER_FIELDS

        if self._table_name != "amd_molecules":
            return ()
        return tuple(sorted(
            (f.field, f.value) for f in self._all_filters()
            if f.field in PAGE_FILTER_FIELDS and f.op == FilterOperator.EQ
            and isinstance(f.value, (bool, int, str))
            and getattr(self._config.column_by_field(f.field), "expr", None) is None
        ))

    def _db_open(self) -> bool:
        return self._db is not None and getattr(self._db, "engine", None) is not None

    def count(self) -> int:
        if not self._db_open():
            return 0
        if self._arrow_ready():
            return int(table_reads.read(self._db, table_reads.plan_count, self._table_name, self._arrow_where()))
        where_sql, params, tables = self._build_where()
        sql = f"SELECT COUNT(*) FROM {self._table_name} AS main{where_sql}"
        return int(table_reads.read(self._db, table_reads.sql_scalar, sql, params, tables, 0, self._scope()) or 0)

    def all_ids(self) -> list[int]:
        if not self._pk_name or not self._db_open():
            return []
        if self._arrow_ready():
            ids = table_reads.read(self._db, table_reads.plan_ids, self._table_name, dict(
                where=self._arrow_where(), order=self._arrow_order(), pk=self._pk_name))
            return [int(i) for i in ids if i is not None]
        where_sql, w_params, w_tables = self._build_where()
        order_sql, o_params, o_tables = self._build_order()
        sql = f"SELECT main.{_quote_ident(self._pk_name)} AS _pk FROM {self._table_name} AS main{where_sql}{order_sql}"
        rows = table_reads.read(self._db, table_reads.sql_rows, sql, [*w_params, *o_params], [*w_tables, *o_tables],
                                 self._scope())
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
        if self._arrow_ready():
            raw_rows = self._arrow_rows(limit=self._page_size + 1, after=cursor)
            out = [self._row_to_dict(r, self._expr_columns()) for r in raw_rows[: self._page_size]]
            return out, len(raw_rows) > self._page_size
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
        raw_rows = table_reads.read(self._db, table_reads.sql_rows, sql, all_params, all_tables, self._scope())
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
        if self._arrow_ready():
            raw_rows = self._arrow_rows(offset=max(0, int(page_index)) * self._page_size,
                                        limit=self._page_size + 1)
            out = [self._row_to_dict(r, self._expr_columns()) for r in raw_rows[: self._page_size]]
            return out, len(raw_rows) > self._page_size
        select_sql, s_params, s_tables, expr_cols = self._build_select()
        where_sql, w_params, w_tables = self._build_where()
        order_sql, o_params, o_tables = self._build_order()
        offset = max(0, int(page_index)) * self._page_size
        limit = self._page_size + 1
        sql = f"SELECT {select_sql} FROM {self._table_name} AS main{where_sql}{order_sql} LIMIT ? OFFSET ?"
        all_params = [*s_params, *w_params, *o_params, limit, offset]
        all_tables = [*s_tables, *w_tables, *o_tables]
        raw_rows = table_reads.read(self._db, table_reads.sql_rows, sql, all_params, all_tables, self._scope())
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
