"""``ms_components.ms_table.QueryBuilder`` over Strata: columns, filters, scopes and order are table
expressions (``ms_flow.table.Expr``) read over Arrow.

It lives in ``ui/`` because it speaks ``ms_table`` (Qt); ``project.strata_query`` stays Qt-free.
"""
from __future__ import annotations

import re
from copy import copy
from typing import Any, Mapping

from ms_components.ms_table.table_config import ColumnDef, FilterOperator, FilterSpec, SortSpec, TableConfig
from ms_flow.api import resolve_project_store
from ms_flow.strata import IdSet
from ms_flow.table import Expr, all_of, any_of, col, lit

from amdockvs.project import table_reads
from amdockvs.project.strata_query import _hydrate_dto, _pk_name_for

_SAFE_IDENT_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


class StrataQueryBuilder:
    """Drop-in ``QueryBuilder`` implementation over Strata Arrow tables."""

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

    @property
    def db(self):
        return self._db

    def snapshot(self) -> "StrataQueryBuilder":
        """A copy whose filters change apart from this builder's, e.g. a read off the GUI thread."""
        reader = copy(self)
        reader._filters = list(self._filters)
        reader._external = {key: list(values) for key, values in self._external.items()}
        reader._external_clauses = dict(self._external_clauses)
        return reader

    def where(self) -> Expr | None:
        """Every filter, scope and search of this query as one table expression."""
        return self._arrow_where()

    def _all_filters(self) -> list[FilterSpec]:
        combined = list(self._filters)
        for flts in self._external.values():
            combined.extend(flts)
        return combined

    # ── Plan construction ──────────────────────────────────────────────────

    def _expr_columns(self) -> list[ColumnDef]:
        return [c for c in self._config.columns if isinstance(c.expr, Expr)]

    def _row_to_dict(
        self,
        row: Any,
        expr_cols: list[ColumnDef] | None = None,
    ) -> dict[str, Any]:
        expr_values: dict[str, Any] = {}
        if isinstance(row, Mapping):
            raw_dict = dict(row)
            for idx, column in enumerate(expr_cols or ()):
                expr_values[column.display_key] = raw_dict.pop(f"__expr_{idx}__", None)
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

    # ── Arrow plan: the query as table expressions ─────────────────────────

    def _arrow_expr(self, field_path: str) -> Expr | None:
        col_def = self._config.column_by_field(field_path)
        if col_def is not None and isinstance(col_def.expr, Expr):
            return col_def.expr
        if "." in field_path or not _SAFE_IDENT_RE.match(field_path):
            return None
        return col(field_path)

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
        """The rows after ``cursor`` in this order (keyset paging)."""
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
            offset=offset, limit=limit, after=self._arrow_after(after),
            after_id=after[1] if after is not None and self._pk_name == "id" else None))
        return rows

    # ── Execution API (matches ms_components QueryBuilder) ─────────────────

    def _db_open(self) -> bool:
        return self._db is not None and getattr(self._db, "engine", None) is not None

    def count(self) -> int:
        if not self._db_open():
            return 0
        return int(table_reads.read(self._db, table_reads.plan_count, self._table_name, self._arrow_where()))

    def all_ids(self) -> list[int]:
        if not self._pk_name or not self._db_open():
            return []
        ids = table_reads.read(self._db, table_reads.plan_ids, self._table_name, dict(
            where=self._arrow_where(), order=self._arrow_order(), pk=self._pk_name))
        return [int(i) for i in ids if i is not None]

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

    def fetch_window_after(self, cursor: tuple[Any, Any] | None) -> tuple[list[dict], bool]:
        if not self._db_open():
            return [], False
        raw_rows = self._arrow_rows(limit=self._page_size + 1, after=cursor)
        out = [self._row_to_dict(r, self._expr_columns()) for r in raw_rows[: self._page_size]]
        return out, len(raw_rows) > self._page_size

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
        raw_rows = self._arrow_rows(offset=max(0, int(page_index)) * self._page_size, limit=self._page_size + 1)
        out = [self._row_to_dict(r, self._expr_columns()) for r in raw_rows[: self._page_size]]
        return out, len(raw_rows) > self._page_size

    def fetch(self) -> tuple[list[dict], int]:
        total = self.count()
        rows, _has_more = self.fetch_window_at(self._page - 1)
        return rows, total

    def to_query_spec(self, *, exact_text: bool = False) -> dict:
        filters: dict[str, Any] = {}
        for f in self._all_filters():
            col_def = self._config.column_by_field(f.field)
            if col_def is not None and col_def.expr is not None:
                raise ValueError(f"Column '{f.field}' filters on an expression; QuerySpec cannot carry it.")
            if "." in f.field:
                raise ValueError(f"Filter on joined field '{f.field}' has no QuerySpec equivalent.")
            if f.op in (FilterOperator.LIKE, FilterOperator.ILIKE):
                if exact_text:
                    raise ValueError("The table expression preserves the exact text predicate.")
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
