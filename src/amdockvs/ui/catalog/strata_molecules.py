"""The molecule table over the Strata molecule collections."""
from __future__ import annotations

from copy import copy
from datetime import datetime
from itertools import count
from pathlib import Path

from PySide6.QtCore import QTimer, Signal
from PySide6.QtWidgets import QInputDialog, QMessageBox
from ms_components.ms_table import (
    AlignHint, ColumnDef, ColumnKind, FilterOperator, TableConfig, TableLoadMode, choices_from_class,
)

from amdockvs.core.payloads import has_structure
from amdockvs.core.vocab import MoleculeUsageClass
from amdockvs.io.batches import batch_field
from amdockvs.models import MoleculeRecord
from amdockvs.project import table_reads
from amdockvs.project.molecule_pages import PAGE_FILTER_FIELDS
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


_SNAPSHOTS = count(1)


class _CatalogQuery(StrataQueryBuilder):
    _native_snapshot = None  # a refresh's token: its count and pages share one page index, kept where reads run

    def reset_native_snapshot(self):
        self._native_snapshot = next(_SNAPSHOTS)

    def _attach_locations(self, rows: list[dict]) -> list[dict]:
        if self._config.column_by_field("container_id") is None:
            return rows
        held = [row["id"] for row in rows if has_structure(row["__raw__"])]
        if not held:
            return rows
        places = table_reads.read(self._db, table_reads.structure_places, held)
        for row in rows:
            if hit := places.get(row["id"]):
                (path, shard, _row), _column, _kind = hit
                row["container_id"], row["shard_index"] = Path(str(path)).name, shard
        return rows

    def _native_key(self):
        """(filters, drops, token) of the page index that answers this query, or None: the table plan does."""
        if not self._db_open() or self._search_text:
            return None
        clauses = tuple(self._external_clauses.values())
        if not all(isinstance(clause, StrataScope) and clause.not_in_all for clause in clauses):
            return None  # only clauses with a bitset form skip the table plan
        if any(sort.field != "id" or sort.descending for sort in self._sorts):
            return None
        filters = {}
        for item in self._all_filters():
            if item.field in PAGE_FILTER_FIELDS:
                expected = str if item.field in {"usage_class", "molecule_type"} else bool
                if item.op != FilterOperator.EQ or not isinstance(item.value, expected) or item.field in filters:
                    return None
                filters[item.field] = item.value
                continue
            # Any other plain column: a bitset where the reads run (QuerySpec syntax).
            # ponytail: LIKE/ILIKE stay on the table plan; a case-folded substring op in scope_ids if name search lags.
            suffix = self._SPEC_OPS.get(item.op)
            column = self._config.column_by_field(item.field)
            key = f"{item.field}{suffix}"
            if suffix is None or (column is not None and column.expr is not None) or key in filters:
                return None
            value = tuple(item.value) if isinstance(item.value, (list, tuple, set, frozenset)) else item.value
            if not all(v is None or isinstance(v, (bool, int, float, str))
                       for v in (value if isinstance(value, tuple) else (value,))):
                return None  # a subquery, an expression: the table plan
            filters[key] = value
        if any(col.field not in {"source", "format"} or repr(col.expr) != repr(batch_field(col.field))
               for col in self._expr_columns()):
            return None
        drops = tuple(tuple(clause.not_in_all) for clause in clauses)
        return tuple(sorted(filters.items())), drops, self._native_snapshot

    def count(self):
        if (key := self._native_key()) is not None:
            if (total := table_reads.read(self._db, table_reads.native_total, *key)) is not None:
                return total
        return super().count()

    def all_ids(self):
        if (key := self._native_key()) is not None:
            if (ids := table_reads.read(self._db, table_reads.native_ids, *key)) is not None:
                return ids
        return super().all_ids()

    def _native_rows(self, key, offset, after=None):
        expressions = self._expr_columns()
        rows = table_reads.read(
            self._db, table_reads.native_page, *key, offset, self._page_size + 1, after,
            tuple(col.field for col in expressions),
        )
        if rows is None:
            return None
        more = len(rows) > self._page_size
        return self._attach_locations([self._row_to_dict(row, expressions) for row in rows[:self._page_size]]), more

    def scan_progress(self, token):
        """(rows read, rows to read, the first page found so far as table rows) of the column scan
        this query's index waits on; None when none runs."""
        expressions = self._expr_columns()
        state = table_reads.read(self._db, table_reads.native_progress, token, self._page_size,
                                 tuple(col.field for col in expressions))
        if state is None:
            return None
        done, total, rows = state
        return done, total, self._attach_locations([self._row_to_dict(row, expressions) for row in rows or ()])

    def fetch_window_after(self, cursor):
        if (key := self._native_key()) is not None:
            after = int(cursor[1]) if cursor is not None else None
            if (window := self._native_rows(key, 0, after)) is not None:
                return window
        rows, more = super().fetch_window_after(cursor)
        return self._attach_locations(rows), more

    def fetch_window_at(self, page_index, anchor=None, anchor_page=0):
        if (key := self._native_key()) is not None:
            if (window := self._native_rows(key, max(0, int(page_index)) * self._page_size)) is not None:
                return window
        rows, more = super().fetch_window_at(page_index, anchor, anchor_page)
        return self._attach_locations(rows), more


class StrataMoleculeTable(StrataSmartTableView):
    query_changed = Signal()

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
        if not isinstance(builder, _CatalogQuery) or not self._is_infinite_mode() or not builder._db_open():
            return super().refresh(reset_page)

        # The first page and its count are read off the GUI thread, whatever the library's size.
        # The rows on screen stay until that page replaces them; a strip over them says how far
        # the scan of a column filter is.
        self._clear_marks()
        builder.set_page(1)
        self._new_generation()
        reader = copy(builder)
        reader._external = {key: list(filters) for key, filters in builder._external.items()}
        reader._external_clauses = dict(builder._external_clauses)
        generation = self._generation
        self.query_changed.emit()

        def show(page):
            self._loading_overlay.setText("Loading…")
            builder._native_snapshot = reader._native_snapshot
            self._virtual_selected_rows.clear()
            self._virtual_current_row = self._virtual_anchor_row = None
            self._infinite_pages = {}
            self._infinite_page_cursors = {0: None}
            self._infinite_frontier_page = self._infinite_loaded_end = 0
            self._infinite_total_hint = len(page[0]) + int(page[1])
            self._infinite_has_more, self._infinite_total_exact = page[1], not page[1]
            self._model.load_data([], 0, 1, window_start=0, total_is_exact=False)
            self._table.verticalScrollBar().setValue(0)
            self._store_infinite_page(0, page)
            if page[1]:  # the index is the refresh's (its token): the count is not another scan
                self._run_async(reader.count, self._apply_count)

        self._jump(lambda: reader.fetch_window_after(None), show)
        strip = self._loading_overlay
        strip.setGeometry(0, 0, self._table.viewport().width(), strip.sizeHint().height() + 8)
        token = reader._native_snapshot
        found = [False]  # the rows shown are the scan's, not the previous query's

        def poll():
            if self._generation != generation or not self._loading_more:
                strip.setText("Loading…")
                return

            def shown(state):
                if self._generation == generation and self._loading_more:
                    if state:
                        done, total, rows = state
                        strip.setText(f"Filtering… {done:,} / {total:,} rows ({100 * done // max(1, total)} %)"
                                      + (f" · {len(rows):,}{'+' if len(rows) >= reader.page_size else ''} found"
                                         if rows else ""))
                        if rows and (len(rows) > self._model.loaded_count or not found[0]):
                            # What the scan found so far, while it goes on: the page that lands replaces it.
                            found[0] = True
                            self._model.load_data(rows, len(rows), 1, window_start=0, total_is_exact=False)
                    QTimer.singleShot(300, self, poll)

            self._run_async(lambda: reader.scan_progress(token), shown)

        QTimer.singleShot(300, self, poll)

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
                ColumnDef("container_id", label="Container", width=160,
                          sortable=False, searchable=False, filterable=False),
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
