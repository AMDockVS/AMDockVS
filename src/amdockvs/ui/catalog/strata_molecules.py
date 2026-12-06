"""The molecule table over the Strata molecule collections."""
from __future__ import annotations

from copy import copy
from datetime import datetime

from PySide6.QtWidgets import QInputDialog, QMessageBox
from ms_components.ms_table import (
    AlignHint, ColumnDef, ColumnKind, FilterOperator, TableConfig, TableLoadMode, choices_from_class,
)
from ms_flow.query import QuerySpec, db_pages

from amdockvs.core.constants import TABLE_IMPORT_BATCHES
from amdockvs.core.payloads import molecule_payload_id
from amdockvs.core.vocab import MoleculeUsageClass
from amdockvs.io.batches import batch_field
from amdockvs.models import MoleculeRecord
from amdockvs.molecules import scope_ids
from amdockvs.project.molecule_pages import MoleculePageIndex, PAGE_FILTER_FIELDS
from amdockvs.project.molecule_scan import molecule_state_record_count
from amdockvs.project.strata_query import StrataScope
from amdockvs.ui.catalog.strata_query_builder import StrataQueryBuilder
from amdockvs.ui.catalog.common import (
    BoundTableWidget, PREVIEW_2D_COLUMN_FIELD, StrataSmartTableView,
    molecule_2d_preview_paint_for_runtime, molecule_2d_preview_tooltip,
)

def molecule_table_config(columns, *, runtime=None, **options):
    preview = [] if runtime is None else [ColumnDef(
        PREVIEW_2D_COLUMN_FIELD, label="2D Image", width=96, min_width=96, max_width=240,
        sortable=False, filterable=False, searchable=False, resizable=True, align=AlignHint.CENTER,
        paint_factory=molecule_2d_preview_paint_for_runtime(runtime),
        tooltip=molecule_2d_preview_tooltip, cell_height=84,
    )]
    return TableConfig(
        model_class=MoleculeRecord,
        columns=[
            ColumnDef("id", label="ID", width=60, sortable=True, align=AlignHint.RIGHT, kind=ColumnKind.INTEGER,
                      header_tooltip="Record identifier. The row header at the left shows its position in this view."),
            *preview,
            ColumnDef("name", label="Name", width=220, sortable=True, filterable=True),
            *columns,
            ColumnDef("current_payload_id", label="Current Payload", width=130, sortable=True, visible=False),
            ColumnDef("stored_payload_id", label="Stored Payload", width=130, sortable=True, visible=False),
        ],
        load_mode=TableLoadMode.INFINITE, show_row_numbers=False, show_vertical_header=True,
        allow_row_resize=True, multi_select=True, embedded_controls=True, **options,
    )


def usage_column(*, visible=True):
    return ColumnDef("usage_class", label="Usage", width=110, sortable=True, filterable=True,
                     visible=visible, kind=ColumnKind.CHOICE, choices=choices_from_class(MoleculeUsageClass))


def import_molecules(window, kind):
    if getattr(window.runtime, "active_context", None) is None:
        QMessageBox.warning(window, f"Import {kind.title()}s", f"Open or create a project before importing {kind}s.")
        return
    from amdockvs.ui.tools.importing import open_import_view

    open_import_view(window, kind=kind)


def create_molecule_set(runtime, objects, role):
    ids = [int(row.id) for row in objects if (getattr(row, "id", None) or 0) > 0]
    title = f"Create {role.title()} Set"
    if not ids:
        QMessageBox.information(None, title, f"Select at least one {role}.")
        return
    default_name = f"{role}_set_{datetime.now():%Y%m%d_%H%M%S}"
    name, accepted = QInputDialog.getText(None, title, "Set name", text=default_name)
    if not accepted:
        return

    def create():
        return runtime.molecules.create_set(
            ids, name=(name or "").strip() or default_name, kind="snapshot",
            metadata={"source": f"ui.{role}s.selection", "count": len(ids)},
        )

    def created(ref):
        QMessageBox.information(None, title, f"Created set #{ref.id} with {len(ids)} {role}(s).")

    def failed(error):
        QMessageBox.critical(None, title, str(error))

    from amdockvs.ui.common.async_query import run_async

    run_async(create, created, failed)  # members written to a sidecar and the in_set flags synced: not on the GUI thread


class _CatalogQuery(StrataQueryBuilder):
    def reset_native_snapshot(self):
        # A GUI refresh owns one snapshot, shared by its count and subsequent pages.
        self._native_snapshot = {}

    def _attach_locations(self, rows: list[dict]) -> list[dict]:
        if self._config.column_by_field("container_id") is None:
            return rows
        payloads = [molecule_payload_id(row["__raw__"]) for row in rows]
        identifiers = [identifier for identifier in payloads if identifier]
        if not identifiers:
            return rows
        positions = self._db.payloads.locations(identifiers)
        for row, identifier in zip(rows, payloads):
            if position := positions.get(identifier):
                row["container_id"], row["shard_index"] = position
        return rows

    def _native_index(self):
        if not self._db_open() or self._search_text:
            return None
        clauses = tuple(self._external_clauses.values())
        if not all(isinstance(clause, StrataScope) and clause.not_in_all for clause in clauses):
            return None  # only clauses with a bitset form skip DuckDB
        if any(sort.field != "id" or sort.descending for sort in self._sorts):
            return None
        filters = {}
        for item in self._all_filters():
            expected = str if item.field in {"usage_class", "molecule_type"} else bool
            if (item.field not in PAGE_FILTER_FIELDS or item.op != FilterOperator.EQ
                    or not isinstance(item.value, expected) or item.field in filters):
                return None
            filters[item.field] = item.value
        if any(col.field not in {"source", "format"} or col.expr != batch_field(MoleculeRecord, col.field)
               for col in self._expr_columns()):
            return None
        snapshot = getattr(self, "_native_snapshot", None)
        if snapshot is None:
            return self._open_index(filters, clauses)
        key = (tuple(sorted(filters.items())), tuple((clause.sql, tuple(clause.params)) for clause in clauses))
        if key not in snapshot:
            snapshot[key] = self._open_index(filters, clauses)
        return snapshot[key]

    def _open_index(self, filters, clauses):
        index = MoleculePageIndex.open(self._db, filters)
        if index is None or not clauses:
            return index
        drop = None
        for clause in clauses:  # NOT IN every spec: out = the ids all of them select
            out = scope_ids.relation_ids(self._db, clause.not_in_all[0])
            for spec in clause.not_in_all[1:]:
                out = out & scope_ids.relation_ids(self._db, spec)
            drop = out if drop is None else drop | out
        return index.without(drop)

    def count(self):
        index = self._native_index()
        return index.total if index is not None else super().count()

    def _native_rows(self, index, offset):
        rows = index.page(offset, self._page_size + 1)
        if rows is None:
            return None
        more = len(rows) > self._page_size
        rows = rows[:self._page_size]
        expressions = self._expr_columns()
        if expressions and (ids := sorted({row["import_batch_id"] for row in rows if row["import_batch_id"]})):
            batches = {row["id"]: row for row in db_pages(self._db, QuerySpec(
                table=TABLE_IMPORT_BATCHES, fields=("id", "source", "format"), filters={"id__in": ids},
            ))}
        else:
            batches = {}
        for row in rows:
            data = batches.get(row["import_batch_id"], {})
            for n, col in enumerate(expressions):
                row[f"__expr_{n}__"] = data.get(col.field)
        return self._attach_locations([self._row_to_dict(row, expressions) for row in rows]), more

    def fetch_window_after(self, cursor):
        if (index := self._native_index()) is not None:
            offset = index.offset_after(int(cursor[1])) if cursor is not None else 0
            if (window := self._native_rows(index, offset)) is not None:
                return window
        rows, more = super().fetch_window_after(cursor)
        return self._attach_locations(rows), more

    def fetch_window_at(self, page_index, anchor=None, anchor_page=0):
        if (index := self._native_index()) is not None:
            if (window := self._native_rows(index, max(0, int(page_index)) * self._page_size)) is not None:
                return window
        rows, more = super().fetch_window_at(page_index, anchor, anchor_page)
        return self._attach_locations(rows), more


class StrataMoleculeTable(StrataSmartTableView):
    _ASYNC_STATE_ROWS = 100_000

    def _make_builder(self, db, config):
        if config.model_class is MoleculeRecord:
            return _CatalogQuery(db, config)
        return super()._make_builder(db, config)

    def _reset_native_snapshot(self):
        if isinstance(self._builder, _CatalogQuery):
            self._builder.reset_native_snapshot()

    def _new_generation(self):
        super()._new_generation()
        self._reset_native_snapshot()

    def refresh(self, reset_page=True):
        builder = self._builder
        if (
            not isinstance(builder, _CatalogQuery)
            or not self._is_infinite_mode()
            or not builder._db_open()
            or molecule_state_record_count(builder._db) <= self._ASYNC_STATE_ROWS
        ):
            return super().refresh(reset_page)

        # Keep Qt responsive while the first page's index accounts for a large state overlay.
        self._virtual_selected_rows.clear()
        self._virtual_current_row = self._virtual_anchor_row = None
        builder.set_page(1)
        self._new_generation()
        reader = copy(builder)
        reader._external = {key: list(filters) for key, filters in builder._external.items()}
        reader._external_clauses = dict(builder._external_clauses)
        self._infinite_pages = {}
        self._infinite_page_cursors = {0: None}
        self._infinite_frontier_page = self._infinite_loaded_end = self._infinite_total_hint = 0
        self._infinite_has_more = self._infinite_total_exact = False
        self._model.load_data([], 0, 1, window_start=0, total_is_exact=False)
        self._table.verticalScrollBar().setValue(0)

        def read():
            page = reader.fetch_window_after(None)
            return page, reader.count() if page[1] else len(page[0])

        def show(result):
            page, total = result
            builder._native_snapshot = reader._native_snapshot
            self._infinite_total_hint = total
            self._infinite_total_exact = True
            self._store_infinite_page(0, page)

        self._jump(read, show)

    def ensure_viewport_filled(self, force=False):
        if self._loading_more:
            return False
        self._reset_native_snapshot()
        return super().ensure_viewport_filled(force=force)

    def clear_filters(self) -> None:
        self._builder.set_filters(list(self._config.default_filters))
        self._builder.remove_search()
        self._update_control_summaries()
        self.refresh()

    def refresh_counts(self) -> bool:
        if self._loading_more:
            return True
        self._reset_native_snapshot()
        return super().refresh_counts()

    def _on_refresh_clicked(self):
        self.refresh_clicked.emit()


class StrataMoleculeWidget(BoundTableWidget):
    table_class = StrataMoleculeTable
    delete_kind = "molecule"
    selectable = True
    viewer_kind = "molecule"
    viewer_source = "current"

    def __init__(self, *, runtime, config, empty_text, show_locations=True, parent=None):
        if show_locations:
            position = next(i for i, column in enumerate(config.columns) if column.field == "source")
            config.columns[position:position] = [
                ColumnDef("container_id", label="Container ID", width=120, align=AlignHint.RIGHT,
                          kind=ColumnKind.INTEGER, sortable=False, searchable=False, filterable=False),
                ColumnDef("shard_index", label="Shard", width=80, align=AlignHint.RIGHT, kind=ColumnKind.INTEGER,
                          sortable=False, searchable=False, filterable=False),
            ]
        super().__init__(runtime=runtime, config=config, empty_text=empty_text, parent=parent)
        self.table.row_clicked.connect(self._load_object_in_pymol)
        self.table.refresh_clicked.connect(self.refresh)

    def _load_object_in_pymol(self, molecule):
        viewer = getattr(self.window(), "viewer", None)
        if viewer is None:
            return
        viewer.show_catalog_molecule(
            molecule, source=self.viewer_source, object_prefix=self.viewer_kind,
            details_kind=self.viewer_kind, orient=self.viewer_kind != "molecule",
        )
