from __future__ import annotations


from PySide6.QtWidgets import QApplication

from amdockvs.ui.catalog.common import batch_columns
from amdockvs.ui.catalog.strata_molecules import (
    StrataMoleculeWidget, molecule_table_config, usage_column, create_molecule_set, import_molecules,
)
from amdockvs.ui.resources.icons import icon
from ms_components.ms_table import (
    FilterOperator,
    FilterSpec,
    TableConfig,
    ToolbarAction,
)
from amdockvs.ui.view_ids import COMPLEX_PAIRS_VIEW_ID, RECEPTOR_VIEW_ID


def _receptor_table_config(runtime, window=None, refresh=None) -> TableConfig:
    get_window = window or QApplication.activeWindow
    return molecule_table_config(
        [
            usage_column(visible=False),
            *batch_columns(),
        ],
        default_filters=[
            FilterSpec("is_receptor", FilterOperator.EQ, True, label="is_receptor"),
            FilterSpec("usage_class", FilterOperator.EQ, "general", label="general_only"),
            FilterSpec("excluded", FilterOperator.EQ, False, label="selected_only"),
        ],
        page_size=20,
        page_size_options=[10, 20, 50, 100],
        context_menu_actions={
            "Show Complexes": lambda objs: show_receptor_complexes(QApplication.activeWindow(), objs),
            "Create Receptor Set…": lambda objs: _create_receptor_set(runtime, objs),
            "Export to library…": lambda objs: _export_to_library(get_window(), runtime, objs),
        },
        toolbar_left=[
            ToolbarAction(label="Import…",
                          on_click=lambda objs: import_receptors_from_file(get_window())),
            ToolbarAction(label="From library…", tooltip="Import the receptors of a receptor library",
                          on_click=lambda objs: _import_from_library(get_window(), runtime, refresh)),
            ToolbarAction(label="Export…", tooltip="Export the selected receptors, or all, to a library",
                          on_click=lambda objs: _export_to_library(get_window(), runtime, objs)),
            ToolbarAction(label="Show Complexes",
                          tooltip="Open the Complexes table with the selected receptors' pairs.",
                          on_click=lambda objs: show_receptor_complexes(QApplication.activeWindow(), objs)),
        ],
        empty_message="No receptors loaded in the active project",
        empty_backdrop=icon("protein.svg"),
        empty_action=ToolbarAction(
            label="Import Receptors…",
            on_click=lambda objs: import_receptors_from_file(get_window()),
        ),
    )


class ReceptorWidget(StrataMoleculeWidget):
    selection_role = viewer_kind = "receptor"

    def __init__(self, *, runtime, parent=None):
        super().__init__(
            runtime=runtime,
            config=_receptor_table_config(runtime, window=lambda: self.window(), refresh=lambda: self.refresh()),
            empty_text="Open or create a project to inspect receptors.",
            parent=parent,
        )


def import_receptors_from_file(window) -> None:
    import_molecules(window, "receptor")


def show_receptor_complexes(window, receptors) -> None:
    """Complexes is contextual: opening it here is what puts its button on the top bar."""
    ids = [int(r.id) for r in receptors if getattr(r, "id", None)]
    view = window.open_or_focus_view(COMPLEX_PAIRS_VIEW_ID)
    if ids and view is not None:
        label = receptors[0].name if len(ids) == 1 else f"{len(ids)} receptors"
        view.show_for_receptors(ids, label=label or f"receptor {ids[0]}")


def _create_receptor_set(runtime, objects) -> None:
    create_molecule_set(runtime, objects, "receptor")


def register_receptors_workspace(window) -> None:
    window.register_main_view(
        RECEPTOR_VIEW_ID,
        "Receptors",
        lambda: ReceptorWidget(
            runtime=window.runtime,
            parent=window.central_widget,
        ),
    )


def _export_to_library(window, runtime, objects) -> None:
    from amdockvs.ui.catalog.libraries import export_receptors_to_library

    export_receptors_to_library(window, runtime, objects)


def _import_from_library(window, runtime, refresh) -> None:
    from amdockvs.ui.catalog.libraries import import_receptors_from_library

    import_receptors_from_library(window, runtime, done=refresh)
