"""Inventory of the IPC library, with entry points to browse its molecules."""

from __future__ import annotations

from PySide6.QtWidgets import QMessageBox
from ms_flow.core.data.catalog import READABLE, SOURCE
from ms_flow.core.database.project_models import CatalogFile

from amdockvs.ui.catalog.common import BoundTableWidget, batch_columns
from amdockvs.ui.catalog.shard_molecules import ShardMoleculesWidget
from ms_components.ms_table import (
    AlignHint,
    ColumnDef,
    ColumnKind,
    FilterOperator,
    FilterSpec,
    SortSpec,
    TableConfig,
    TableLoadMode,
    ToolbarAction,
)
from amdockvs.ui.view_ids import SHARDS_VIEW_ID, SHARD_MOLECULES_VIEW_ID


def _shard_table_config() -> TableConfig:
    return TableConfig(
        model_class=CatalogFile,
        columns=[
            ColumnDef("id", label="ID", width=60, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER),
            ColumnDef("path", label="File", width=320, sortable=True),
            *batch_columns(CatalogFile, source_width=230),
            ColumnDef("status", label="Status", width=105, sortable=True),
            ColumnDef("n_shards", label="Shards", width=105, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER),
            ColumnDef("n_records", label="Total", width=100, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER),
            # Total minus the exclusions (Filter's cuts): what a step that selects will read.
            ColumnDef("n_active", label="Active", width=100, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER),
            # Shards the cuts emptied: a step that selects skips them whole.
            ColumnDef("n_shards_excluded", label="Excluded", width=90, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER),
            ColumnDef("error", label="Error", width=240, sortable=False),
            # Filter by Role for prepared/derived files and result tables (default: the library).
            ColumnDef("role", label="Role", width=130, sortable=True),
            # "" = here; else the queue that wrote the file and keeps it (local reads skip it).
            ColumnDef("location", label="Location", width=110, sortable=True),
            ColumnDef("generation_id", label="Generation", width=90, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER, visible=False),
        ],
        default_filters=[FilterSpec("role", FilterOperator.EQ, SOURCE, label="library")],
        default_sort=[SortSpec("id", descending=False)],
        page_size=50,
        page_size_options=[25, 50, 100, 250],
        load_mode=TableLoadMode.INFINITE,
        show_row_numbers=False,
        show_vertical_header=True,
        allow_row_resize=True,
        multi_select=True,
        embedded_controls=True,
        empty_message="No files in this project - import a library as shards to start a campaign",
    )


class ShardsWidget(BoundTableWidget):
    """Behaves like Ligands/Receptors minus PyMOL: the details panel gets the file's metadata."""

    # Right-click > Select picks the files (their ids) Docking Studio prepares (see PreparationPanel).
    selection_role = "shard"
    selectable = True
    live_refresh_ms = 2000  # an import fills its files: watch them

    def __init__(self, *, runtime, parent=None):
        config = _shard_table_config()
        config.toolbar_left = [ToolbarAction(
            label="Browse library", on_click=lambda _rows: self._open_molecules(),
            tooltip="Browse molecules in all active local source containers.",
        )]
        config.context_menu_actions = {"Browse molecules": self._browse_selected_file}
        super().__init__(
            runtime=runtime,
            config=config,
            empty_text="Open or create a project to inspect its shards.",
            parent=parent,
        )
        if self.table is not None:
            self.table.row_clicked.connect(self._show_shard_details)
            self.table.row_double_clicked.connect(self._browse_file)

    def _browse_selected_file(self, rows) -> None:
        if len(rows) == 1:
            self._browse_file(rows[0])
        else:
            QMessageBox.information(self, "Browse molecules", "Select one container to browse.")

    def _browse_file(self, file) -> None:
        if file.status not in READABLE or file.location or file.role != SOURCE:
            QMessageBox.information(self, "Browse molecules", "Choose a ready or sealed local source container.")
            return
        self._open_molecules(file.id)

    def _open_molecules(self, file_id: int | None = None) -> None:
        view = self.window().open_or_focus_view(SHARD_MOLECULES_VIEW_ID)
        view.set_file(file_id)

    def _load_object_in_pymol(self, obj) -> None:
        self._show_shard_details(obj)

    def _show_shard_details(self, shard) -> None:
        handler = getattr(self.window(), "show_catalog_selection_details", None)
        if callable(handler):
            handler("shard", shard)


def register_shards_workspace(window) -> None:
    window.register_main_view(
        SHARDS_VIEW_ID,
        "Shards",
        lambda: ShardsWidget(runtime=window.runtime, parent=window.central_widget),
    )
    window.register_main_view(
        SHARD_MOLECULES_VIEW_ID,
        "Shard Molecules",
        lambda: ShardMoleculesWidget(runtime=window.runtime, parent=window.central_widget),
    )


__all__ = ["ShardsWidget", "register_shards_workspace"]
