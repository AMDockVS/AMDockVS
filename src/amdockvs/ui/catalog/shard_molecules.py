"""The ligand table backed by positional IPC windows."""
from __future__ import annotations

from fnmatch import fnmatchcase
from operator import attrgetter

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QVBoxLayout, QWidget
from ms_components.ms_table import AlignHint, ColumnDef, ColumnKind, FilterOperator, SmartTableView
from ms_components.ms_table.query_builder import QueryBuilder

from amdockvs.io.shards import SHARD_RECORDS
from amdockvs.ui.catalog.common import MoleculePreviews, PREVIEW_2D_COLUMN_FIELD, PREVIEW_READY
from amdockvs.ui.catalog.ligands import _ligand_table_config
from amdockvs.ui.common.async_query import run_async

QUERY_ROW_LIMIT = 10_000
QUERY_BYTE_LIMIT = 16 << 20
_EMPTY = "No active molecules in readable local containers."
_LOADING = "Loading molecules…"
_TEXT_FIELDS = {"name", "source", "format"}
_SORT_FIELDS = _TEXT_FIELDS | {"id", "container_id", "shard_index"}


def _query_rows(index):
    # shortcut: bound the in-memory query; global search/sort would need a metadata index.
    if index.total > QUERY_ROW_LIMIT:
        return None
    rows = []
    bytes_read = 0
    for offset in range(0, index.total, SHARD_RECORDS):
        page = index.page(offset, SHARD_RECORDS)
        bytes_read += sum(len(row.structure[0]) for row in page)
        if bytes_read > QUERY_BYTE_LIMIT:
            return None
        rows.extend(page)
    return rows


class _ShardQuery(QueryBuilder):
    """Use the table's header query state with a bounded in-memory result."""

    def ordered_rows(self, rows):
        for spec in self.active_filters:
            if spec.op == FilterOperator.ILIKE:
                pattern = (str(spec.value).casefold().replace("[", "[[]").replace("*", "[*]")
                           .replace("?", "[?]").replace("%", "*").replace("_", "?"))
                rows = [row for row in rows if fnmatchcase(getattr(row, spec.field).casefold(), pattern)]
            elif spec.op == FilterOperator.EQ:
                rows = [row for row in rows if getattr(row, spec.field) == spec.value]
            elif spec.op == FilterOperator.NEQ:
                rows = [row for row in rows if getattr(row, spec.field) != spec.value]
        for sort in reversed(self.active_sorts):
            field = "display_id" if sort.field == "id" else sort.field
            rows = sorted(rows, key=attrgetter(field), reverse=sort.descending)
        return rows

    def cursor_of(self, row):
        return None  # Indexed by position, so no cursor lookup or SQL seek is needed.


class _ShardMoleculeTable(SmartTableView):
    def __init__(self, *, config, parent):
        self._index = None
        self._queryable_rows = None
        self._failed_page = None
        super().__init__(db=None, config=config, parent=parent)
        self._builder = _ShardQuery(None, config)

    def set_index(self, index, queryable_rows) -> None:
        self._index = index
        self._queryable_rows = queryable_rows
        queryable = queryable_rows is not None
        if not queryable:
            self._builder.clear_filters()
            self._builder.set_sort([])
        for column in self._config.columns:
            text = column.field in _TEXT_FIELDS
            column.searchable = column.filterable = queryable and text
            column.sortable = queryable and column.field in _SORT_FIELDS
        self._sync_header()
        self.refresh()

    def _on_refresh_clicked(self):
        self.refresh_clicked.emit()  # Reload the catalog snapshot along with the page.

    def refresh(self, reset_page=True) -> None:
        self._new_generation()
        self._failed_page = None
        self._infinite_pages.clear()
        self._infinite_frontier_page = 0
        self._infinite_has_more = False
        self._infinite_loaded_end = 0
        self._infinite_total_exact = True
        self._ordered = (None if self._queryable_rows is None
                         else self._builder.ordered_rows(self._queryable_rows))
        self._infinite_total_hint = (len(self._ordered) if self._ordered is not None
                                     else self._index.total if self._index is not None else 0)
        if self._infinite_total_hint:
            self.set_empty_state(_LOADING)
        elif self._index is not None and self._index.total:
            self.set_empty_state("No molecules match the current filters.")
        else:
            self.set_empty_state(_EMPTY)
        self._model.load_data([], 0, 1)
        self.view.verticalScrollBar().setValue(0)
        if self._infinite_total_hint:
            self._load_infinite_page(0)

    def _auto_fill_infinite_viewport(self) -> None:
        if self._loading_more:
            self._infinite_autofill_scheduled = False
            return  # The page result schedules another fill.
        super()._auto_fill_infinite_viewport()

    def _load_infinite_page(self, page_index: int) -> None:
        if self._loading_more or page_index in self._infinite_pages or page_index == self._failed_page:
            return
        size = self._builder.page_size
        offset = page_index * size
        total = self._infinite_total_hint
        if not 0 <= offset < total:
            return
        generation, ordered, index = self._generation, self._ordered, self._index
        self._loading_more = True

        def load():
            rows = index.page(offset, size) if ordered is None else ordered[offset:offset + size]
            return [{"__raw__": row, "id": row.display_id, "name": row.name, "usage_class": row.usage_class,
                     "container_id": row.container_id, "shard_index": row.shard_index,
                     "source": row.source, "format": row.format} for row in rows]

        def ready(rows):
            if generation == self._generation:
                self._loading_more = False
                self._store_infinite_page(page_index, (rows, offset + len(rows) < total))
                self._infinite_page_cursors.clear()

        def failed(error):
            if generation == self._generation:
                self._loading_more = False
                self._failed_page = page_index
                self.parentWidget().show_error(error)

        run_async(load, ready, failed, owner=self)


class ShardMoleculesWidget(QWidget):
    def __init__(self, *, runtime, parent=None):
        super().__init__(parent)
        self.runtime = runtime
        self._request = 0
        self._show_first = True
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self._status = QLabel(self)
        self._status.setTextFormat(Qt.PlainText)
        self._status.setWordWrap(True)
        self._status.setContentsMargins(8, 4, 8, 4)
        layout.addWidget(self._status)

        previews = MoleculePreviews(runtime, owner=self)
        config = _ligand_table_config(runtime=runtime)
        columns = {column.field: column for column in config.columns}
        columns["container_id"] = ColumnDef("container_id", label="Container ID", width=120,
                                            align=AlignHint.RIGHT, kind=ColumnKind.INTEGER)
        columns["shard_index"] = ColumnDef("shard_index", label="Shard", width=80,
                                           align=AlignHint.RIGHT, kind=ColumnKind.INTEGER)
        config.columns = [columns[field] for field in (
            "id", PREVIEW_2D_COLUMN_FIELD, "name", "usage_class",
            "container_id", "shard_index", "source", "format",
        )]
        for column in config.columns:
            column.expr = None
        config.column_by_field("id").width = 125

        def paint(data):
            row = data.get("__raw__")
            return previews.paint_structure(row.preview_key, row.structure) if row is not None else ""

        config.column_by_field(PREVIEW_2D_COLUMN_FIELD).paint_factory = paint
        config.default_filters = []
        config.context_menu_actions = {}
        config.toolbar_left = []
        config.empty_action = None
        config.empty_message = _EMPTY
        config.page_size = SHARD_RECORDS
        config.page_size_options = [SHARD_RECORDS]
        self.table = _ShardMoleculeTable(config=config, parent=self)
        self.table.set_index(None, None)
        self.table.row_clicked.connect(self._show_molecule)
        self.table.data_refreshed.connect(self._show_first_when_loaded)
        self.table.refresh_clicked.connect(self.refresh)
        PREVIEW_READY.ready.connect(self.table.repaint_rows)
        layout.addWidget(self.table)
        self.refresh()

    def refresh(self) -> None:
        self._request += 1
        request = self._request
        self._show_first = True
        self._status.setText("Loading the shard index…")
        self.table.set_empty_state(_LOADING)

        def load():
            index = self.runtime.shards.molecule_index()
            return index, _query_rows(index)

        def ready(result):
            if request != self._request:
                return
            index, queryable_rows = result
            label = "All local source containers"
            if queryable_rows is None:
                label += (f" · Search, filters and sorting require at most {QUERY_ROW_LIMIT:,} "
                          f"molecules and {QUERY_BYTE_LIMIT >> 20} MiB of structure data.")
            self._status.setText(label)
            self.table.set_index(index, queryable_rows)

        def failed(error):
            if request == self._request:
                self.table.set_index(None, None)
                self.show_error(error)

        run_async(load, ready, failed, owner=self)

    def show_error(self, error) -> None:
        self._status.setText(f"Could not read shard molecules. Reload to try again. {error}")
        self.table.set_empty_state("Could not load molecules.")

    def _show_molecule(self, molecule) -> None:
        viewer = getattr(self.window(), "viewer", None)
        if viewer is not None:
            viewer.show_shard_molecule(molecule)

    def show_active_in_pymol(self) -> None:
        molecule = self.table.get_selected_object()
        if molecule is None and self.table.select_first_row():
            molecule = self.table.get_selected_object()
        self._show_first = molecule is None
        if molecule is not None:
            self._show_molecule(molecule)

    def _show_first_when_loaded(self, total) -> None:
        if total and self._show_first and self.isVisible():
            self.show_active_in_pymol()
