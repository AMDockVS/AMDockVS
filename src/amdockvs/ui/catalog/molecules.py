from __future__ import annotations

from amdockvs.models import MoleculeRecord
from amdockvs.ui.catalog.common import batch_columns
from amdockvs.ui.catalog.strata_molecules import (
    StrataMoleculeWidget, molecule_table_config, usage_column,
)
from amdockvs.core.vocab import MoleculeType
from ms_components.ms_table import (
    AlignHint,
    ColumnDef,
    ColumnKind,
    TableConfig,
    choices_from_class,
)
from amdockvs.ui.view_ids import MOLECULES_VIEW_ID


def _molecule_table_config(*, runtime) -> TableConfig:
    return molecule_table_config(
        [
            ColumnDef("molecule_type", label="Type", width=120, sortable=True, filterable=True,
                      kind=ColumnKind.CHOICE, choices=choices_from_class(MoleculeType)),
            usage_column(),
            ColumnDef("n_atoms", label="Atoms", width=105, sortable=True, align=AlignHint.RIGHT),
            *batch_columns(MoleculeRecord, source_width=320),
        ],
        runtime=runtime,
        page_size=25,
        page_size_options=[10, 25, 50, 100, 250],
        empty_message="No molecules loaded in the active project",
    )


class MoleculeWidget(StrataMoleculeWidget):
    editable = True

    def __init__(self, *, runtime, parent=None):
        self._structure_sources: dict[str, str] = {}
        super().__init__(
            runtime=runtime,
            config=_molecule_table_config(runtime=runtime),
            empty_text="Open or create a project to inspect molecules.",
            parent=parent,
        )

    def _select_rows(self, objects) -> None:
        objects = self._catalog_records(objects)
        super()._select_rows(objects)
        store = self._store()
        if store is None or self.selection_role:
            return  # bound to one role: the id filter set above is that role's selection
        # Unbound, the rows are of any kind: each role takes its own.
        for role, flag in (("ligand", "is_ligand"), ("receptor", "is_receptor")):
            ids = [int(obj.id) for obj in objects or () if getattr(obj, flag, False) and obj.id]
            if ids:
                store.set(role, ids)

    def push_scope(self, key: str, *, structure_source: str | None = None, **scope) -> None:
        if structure_source is not None:
            normalized = (
                "current" if str(structure_source).strip().lower() == "current" else "original"
            )
            if self._structure_sources.get(key) != normalized:
                self._structure_sources[key] = normalized
                self._reload_selected_structure()
        super().push_scope(key, **scope)

    def pop_scope(self, key: str) -> None:
        if self._structure_sources.pop(key, None) is not None:
            self._reload_selected_structure()
        super().pop_scope(key)

    def _reload_selected_structure(self) -> None:
        selected = self.table.get_selected_object() if self.table is not None else None
        if selected is not None:
            self._load_object_in_pymol(selected)

    @property
    def viewer_source(self) -> str:
        return next(reversed(self._structure_sources.values()), "current")


def register_molecules_workspace(window) -> None:
    window.register_main_view(
        MOLECULES_VIEW_ID,
        "Molecules",
        lambda: MoleculeWidget(runtime=window.runtime, parent=window.central_widget),
    )


__all__ = [
    "MoleculeWidget",
    "register_molecules_workspace",
]
