from __future__ import annotations

from PySide6.QtWidgets import QApplication

from amdockvs.io.shards import SHARD_RECORDS
from amdockvs.ui.resources.icons import icon
from amdockvs.ui.catalog.common import batch_columns
from amdockvs.ui.catalog.strata_molecules import (
    StrataMoleculeWidget, molecule_table_config, usage_column, create_molecule_set, import_molecules,
)
from ms_components.ms_table import (
    AlignHint,
    ColumnDef,
    ColumnKind,
    FilterOperator,
    FilterSpec,
    TableConfig,
    ToolbarAction,
)
from amdockvs.ui.view_ids import LIGANDS_VIEW_ID


def _yes_no(value) -> str:
    return "Yes" if value else "No"


def _signed_charge(value) -> str:
    """-1, 0, +2: a charge reads as one at a glance. Blank when it was never computed."""
    return "" if value is None else f"{int(value):+d}" if value else "0"


def _ligand_table_config(*, runtime, window=None) -> TableConfig:
    get_window = window or QApplication.activeWindow
    return molecule_table_config(
        [
            usage_column(),
            *batch_columns(source_width=320, format_width=115),
            # Of the current structure: Build rewrites it when protonation changes the charge.
            ColumnDef("formal_charge", label="Charge", width=125, sortable=True, filterable=True,
                      align=AlignHint.LEFT, kind=ColumnKind.INTEGER, formatter=_signed_charge),
            # ponytail: flags as INTEGER so the numeric filter (= 0 / = 1) works on SQLite booleans;
            # a real boolean kind in ms_table if Yes/No checkboxes are wanted in the filter.
            ColumnDef("has_3d", label="3D", width=85, sortable=True, filterable=True,
                      kind=ColumnKind.INTEGER, formatter=_yes_no),
            ColumnDef("has_hs", label="Explicit H", width=80, sortable=True, filterable=True, visible=False,
                      kind=ColumnKind.INTEGER, formatter=_yes_no),
            ColumnDef("is_minimized", label="Minimized", width=80, sortable=True, filterable=True, visible=False,
                      kind=ColumnKind.INTEGER, formatter=_yes_no),
            ColumnDef("conformer_count", label="Conformers", width=90, sortable=True, filterable=True,
                      visible=False, align=AlignHint.RIGHT, kind=ColumnKind.INTEGER),
            ColumnDef("exclusion_reason", label="Excluded because", width=300, sortable=True, filterable=True,
                      visible=False),
        ],
        runtime=runtime,
        # Show reference, derived and screening ligands together by default.
        default_filters=[
            FilterSpec("is_ligand", FilterOperator.EQ, True, label="is_ligand"),
            FilterSpec("excluded", FilterOperator.EQ, False, label="selected_only"),
        ],
        page_size=SHARD_RECORDS,
        page_size_options=[20, 50, 100, SHARD_RECORDS],
        context_menu_actions={"Create Ligand Set…": lambda objs: _create_ligand_set(runtime, objs),
                              "Export to library…": lambda objs: _export_to_library(get_window(), runtime, objs)},
        toolbar_left=[
            ToolbarAction(label="Import…",
                          on_click=lambda objs: import_ligands_from_file(get_window())),
            ToolbarAction(label="Export…", tooltip="Export the selected ligands, or all, to a library",
                          on_click=lambda objs: _export_to_library(get_window(), runtime, objs)),
        ],
        empty_message="No ligands loaded in the active project",
        empty_backdrop=icon("caffeine.svg"),
        empty_action=ToolbarAction(
            label="Import Ligands…",
            on_click=lambda objs: import_ligands_from_file(get_window()),
        ),
    )


class LigandWidget(StrataMoleculeWidget):
    selection_role = viewer_kind = "ligand"
    viewer_source = "preferred"
    editable = True

    def __init__(self, *, runtime, config: TableConfig | None = None, parent=None):
        # `config` lets a step embed the same widget (PyMOL click, delete) with a leaner
        # picker table — see `_docking_ligand_table_config`.
        super().__init__(
            runtime=runtime,
            config=config or _ligand_table_config(runtime=runtime, window=lambda: self.window()),
            show_locations=config is None,
            empty_text="Open or create a project to inspect ligands.",
            parent=parent,
        )


def import_ligands_from_file(window) -> None:
    import_molecules(window, "ligand")


def _export_to_library(window, runtime, objects) -> None:
    from amdockvs.ui.catalog.libraries import export_to_library

    export_to_library(window, runtime, objects)


def _create_ligand_set(runtime, objects) -> None:
    create_molecule_set(runtime, objects, "ligand")


def register_ligands_workspace(window) -> None:
    window.register_main_view(
        LIGANDS_VIEW_ID,
        "Ligands",
        lambda: LigandWidget(
            runtime=window.runtime,
            parent=window.central_widget,
        ),
    )
