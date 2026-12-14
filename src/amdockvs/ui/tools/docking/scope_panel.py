from __future__ import annotations

from copy import copy
from dataclasses import dataclass, field
from functools import partial
from typing import Callable

from amdockvs.docking.engines.programs import VINA_PROGRAM
from amdockvs.project import table_reads
from amdockvs.ui.view_ids import LIGANDS_VIEW_ID


@dataclass(frozen=True)
class CatalogSelection:
    """A catalog filter captured on the GUI thread and resolved by the consumer."""

    filters: dict = field(default_factory=dict)
    expression: str = ""
    read_ids: Callable[[], list[int]] | None = field(default=None, compare=False, repr=False)

    def resolve(self) -> dict:
        return self.filters if self.read_ids is None else {"id__in": self.read_ids()}


class ScopePanel:
    """Resolve the catalog selection or filter within the docking step's molecule scope."""

    def _ligand_usage_class(self, run_kind: str) -> str:
        """Docking reads the general rows, redocking the reference ones — whatever else is stored.
        """
        return "reference" if str(run_kind or "") == "redocking" else "general"

    def _focus_ligand_view(self) -> None:
        """Keep the native Ligands catalog in view during the ligand step."""
        if self.stepper.current_index != self._PREP_STEP["ligand"]:
            return
        opener = getattr(self.window(), "open_or_focus_view", None)
        if callable(opener):
            opener(self._ligand_view_id())

    def _ligand_view_id(self) -> str:
        """The catalog table that holds this experiment's ligands."""
        return LIGANDS_VIEW_ID

    def _catalog_selection(self, role: str) -> CatalogSelection | None:
        widget = self._catalog_ligand_widget() if role == "ligand" else self._catalog_receptor_widget()
        store = getattr(self.window(), "selection", None)
        picked = store.get(role) if store is not None else None
        if widget is None or widget.table is None:
            return CatalogSelection({"id__in": picked}) if picked else None
        reader = copy(widget.table._builder)
        # Read the user's scope including its ID filter. The step's "left to prepare"
        # clause only changes the visible rows, since the counts include prepared rows.
        pushed = widget._scopes.get(self._SCOPE_KEY, set()) - {"id"}
        reader._filters = [item for item in reader.active_filters
                           if item.field not in pushed and widget._default_filters.get(item.field) != item]
        reader._external = {key: list(values) for key, values in reader._external.items()}
        reader._external_clauses = {key: value for key, value in reader._external_clauses.items()
                                    if key != self._SCOPE_KEY}
        if picked and not widget._selection_adopted and not any(item.field == "id" for item in reader.active_filters):
            from ms_components.ms_table import FilterOperator, FilterSpec

            reader.add_filter(FilterSpec("id", FilterOperator.IN, picked))
        try:
            filters = reader.to_query_spec(exact_text=True)["filters"]
        except ValueError:
            where = reader._arrow_where()
            return CatalogSelection(expression=repr(where),
                                    read_ids=partial(table_reads.read, reader._db, table_reads.scan_scope_ids, where))
        return CatalogSelection(dict(sorted(filters.items()))) if filters else None

    def _scope_inputs(self) -> dict:
        return {
            "run_kind": self._run_kind(),
            "ligand_type": self._ligand_type(),
            "receptor_type": self._receptor_type(),
            "sel_lig": self._catalog_selection("ligand"),
            "sel_rec": self._catalog_selection("receptor"),
        }

    @staticmethod
    def _selection_filters(selection) -> dict:
        if isinstance(selection, CatalogSelection):
            return selection.resolve()
        return {"id__in": list(selection)} if selection else {}

    def _redocking_ligand_ids(self, inp: dict) -> list[int]:
        if not inp["sel_lig"]:
            return []
        scope = self._resolve_ligand_scope(inp["sel_lig"], run_kind="redocking",
                                           molecule_kind=inp["ligand_type"])
        return list(self.runtime.molecules.stream_ids(scope)) or [0]

    def _run_receptor_scope(self, inp: dict):
        selected = inp["sel_rec"]
        if inp["run_kind"] == "redocking" and inp["sel_lig"]:
            ligands = set(self._redocking_ligand_ids(inp))
            selected = sorted({
                int(pair.receptor_molecule_id)
                for pair in self.runtime.complexes.stream(purpose="redocking,reference")
                if int(pair.ligand_molecule_id) in ligands
            }) or [0]
        return self._resolve_receptor_scope(selected, molecule_kind=inp["receptor_type"])

    def _resolve_ligand_scope(self, selection, *, run_kind: str = "docking", molecule_kind=None):
        # Docking uses general ligands, redocking uses reference ones; the table scope narrows
        # within that, it does not cross it.
        scope = self.runtime.molecules.select(
            role="ligand",
            molecule_kind=self._ligand_type() if molecule_kind is None else molecule_kind,
            workflow=VINA_PROGRAM.workflow_key,
            excluded=False,
            usage_class=self._ligand_usage_class(run_kind),
        )
        if filters := self._selection_filters(selection):
            scope = self.runtime.molecules.filter(scope, filters=filters)
        return scope

    def _receptor_scope(self, molecule_kind=None):
        return self.runtime.molecules.select(
            role="receptor",
            molecule_kind=self._receptor_type() if molecule_kind is None else molecule_kind,
            workflow=VINA_PROGRAM.workflow_key,
            excluded=False,
        )

    def _resolve_receptor_scope(self, selection, *, molecule_kind=None):
        scope = self._receptor_scope(molecule_kind)
        if filters := self._selection_filters(selection):
            scope = self.runtime.molecules.filter(scope, filters=filters)
        return scope

    def _rows_for_ids_scoped(self, scope, ids: list[int]) -> list[object]:
        # Pure: caller supplies an already-built scope (no widget access).
        if not ids:
            return []
        narrowed = self.runtime.molecules.filter(scope, filters={"id__in": [int(value) for value in ids]})
        return list(self.runtime.molecules.stream(narrowed))
