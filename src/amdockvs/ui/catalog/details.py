from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSplitter,
    QTextEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)
from amdockvs.models import BindingSite, ComplexRecord, MoleculeRecord
from amdockvs.ui.tools.pymol_ribbon import PLDDT_BANDS
class CatalogDetailsView(QWidget):
    """Molecule/complex inspector. Lives as a central tab that follows the catalog
    selection while open (was a bottom dock)."""

    show_molecule_requested = Signal(object, str)
    show_binding_site_requested = Signal(object, object)
    show_complex_requested = Signal(object)
    show_payload_requested = Signal(int, str)
    show_plddt_requested = Signal(object, int)

    def __init__(self, *, runtime, parent: QWidget | None = None):
        super().__init__(parent)
        self.runtime = runtime
        self._current_kind: str = ""
        self._current_molecule: MoleculeRecord | None = None
        self._current_complex: ComplexRecord | None = None
        self._current_binding_sites: list[BindingSite] = []
        self._current_model = None
        self._plddt_model = None
        root = self  # ponytail: build straight onto the widget, no wrapper child
        layout = QVBoxLayout(root)

        actions = QHBoxLayout()
        self.show_primary_button = QPushButton("Show", root)
        self.show_primary_button.clicked.connect(self._emit_primary_action)
        self.show_secondary_button = QPushButton("Show", root)
        self.show_secondary_button.clicked.connect(self._emit_secondary_action)
        self.show_binding_site_button = QPushButton("Show Binding Site", root)
        self.show_binding_site_button.clicked.connect(self._emit_binding_site_action)
        # On demand only: predicted models carry pLDDT in the B-factor column.
        self.show_plddt_button = QPushButton("Color by pLDDT", root)
        self.show_plddt_button.clicked.connect(self._emit_plddt_action)
        actions.addWidget(self.show_primary_button)
        actions.addWidget(self.show_secondary_button)
        actions.addWidget(self.show_binding_site_button)
        actions.addWidget(self.show_plddt_button)
        actions.addStretch(1)
        layout.addLayout(actions)
        # PyMOL's own ramp legend needs its internal GUI, which the embedded dock hides: show it here.
        self.plddt_legend = QLabel(
            "pLDDT&nbsp;&nbsp;" + "&nbsp;&nbsp;".join(
                f'<span style="color:#{r:02x}{g:02x}{b:02x}">■</span>&nbsp;{legend}'
                for _name, (r, g, b), _condition, legend in PLDDT_BANDS
            ),
            root,
        )
        self.plddt_legend.setTextFormat(Qt.RichText)
        layout.addWidget(self.plddt_legend)

        splitter = QSplitter(Qt.Vertical, root)
        self.summary_tree = QTreeWidget(splitter)
        self.summary_tree.setHeaderLabels(["Field", "Value"])
        self.summary_tree.setRootIsDecorated(True)
        self.summary_tree.header().setStretchLastSection(True)
        self.summary_tree.itemSelectionChanged.connect(self._sync_actions)

        self.json_text = QTextEdit(splitter)
        self.json_text.setReadOnly(True)
        self.json_text.setPlaceholderText("No selection")

        splitter.addWidget(self.summary_tree)
        splitter.addWidget(self.json_text)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 2)
        layout.addWidget(splitter)
        self._sync_actions()

    def show_molecule(self, molecule: MoleculeRecord) -> None:
        details = self.runtime.molecules.details(int(molecule.id or 0))
        if details is None:
            self.clear_details()
            return
        molecule = details.molecule
        binding_sites = details.binding_sites
        receptor_complexes = details.receptor_complexes
        ligand_complexes = details.ligand_complexes
        activities = details.activities
        self._current_kind = "molecule"
        self._current_molecule = molecule
        self._current_complex = None
        self._current_binding_sites = binding_sites
        self.summary_tree.clear()
        self._add_section(
            "Summary",
            {
                "ID": molecule.id,
                "Name": molecule.name,
                "Type": molecule.molecule_type,
                "Usage": getattr(molecule, "usage_class", ""),
                "Ligand": bool(molecule.is_ligand),
                "Receptor": bool(molecule.is_receptor),
                "Excluded": bool(molecule.excluded),
                "Has 3D": bool(molecule.has_3d),
                "Has Activity": bool(activities),
                "Active BS": next((site.id for site in binding_sites if site.is_active), None),
            },
        )
        self._add_section(
            "Structures",
            {
                "Stored payload": molecule.stored_payload_id,
                "Current payload": molecule.current_payload_id,
                "Import batch": molecule.import_batch_id,
            },
        )
        self._current_model = details.current_model
        self._plddt_model = details.plddt_model
        if details.current_model is not None:
            model = details.current_model
            self._add_section(
                "Model",
                {"Model": model.id, "Source": model.source, "Payload": model.payload_id,
                 **dict(details.current_model_data or {})},
            )
        if self._plddt_model is not None and self._plddt_model is not self._current_model:
            self._add_section(
                "ESMFold prediction",
                {"Model": self._plddt_model.id, "Source": self._plddt_model.source,
                 "Payload": self._plddt_model.payload_id, **dict(details.plddt_model_data or {})},
            )
        if binding_sites:
            section = QTreeWidgetItem(["Binding Sites", str(len(binding_sites))])
            self.summary_tree.addTopLevelItem(section)
            for site in binding_sites:
                section.addChild(self._binding_site_item(site))
        if receptor_complexes or ligand_complexes:
            self._add_section(
                "Complexes",
                {
                    "As Receptor": len(receptor_complexes),
                    "As Ligand": len(ligand_complexes),
                },
            )
        if activities:
            latest = activities[0]
            self._add_section(
                "Activity",
                {
                    "Latest Value": latest.value,
                    "Type": latest.activity_type,
                    "Unit": latest.unit,
                },
            )
        self.json_text.setPlainText(json.dumps(dict(molecule.extra_data or {}), indent=2, ensure_ascii=False, default=str))
        self._sync_actions()

    def show_complex(self, pair: ComplexRecord) -> None:
        details = self.runtime.complexes.details(int(pair.id or 0))
        if details is None:
            self.clear_details()
            return
        pair = details.complex
        receptor = details.receptor
        ligand = details.ligand
        activity = details.activity
        self._current_kind = "complex"
        self._current_molecule = None
        self._current_complex = pair
        self._current_binding_sites = []
        self.summary_tree.clear()
        self._add_section(
            "Complex",
            {
                "ID": pair.id,
                "Name": pair.name,
                "Purpose": pair.purpose,
                "Binding Site": pair.binding_site_id,
                "Receptor ID": pair.receptor_molecule_id,
                "Reference Receptor payload": pair.reference_receptor_payload_id,
                "Ligand ID": pair.ligand_molecule_id,
                "Activity ID": pair.activity_id,
            },
        )
        if receptor is not None:
            self._add_section("Processed Receptor", {"Name": receptor.name, "Current payload": receptor.current_payload_id})
        if ligand is not None:
            self._add_section("Reference Ligand", {"Name": ligand.name, "Stored payload": ligand.stored_payload_id})
        if activity is not None:
            self._add_section("Activity", {"Value": activity.value, "Type": activity.activity_type, "Unit": activity.unit})
        metadata_text = str(pair.metadata_json or "").strip() or "{}"
        try:
            metadata = json.loads(metadata_text)
        except json.JSONDecodeError:
            metadata = {"raw": metadata_text}
        self.json_text.setPlainText(json.dumps(metadata, indent=2, ensure_ascii=False, default=str))
        self._sync_actions()

    def show_shard(self, shard) -> None:
        """A catalog file is inventory, not a molecule: its own row plus what its header says.

        Metadata only, by decision — a file holds millions of records and listing them here
        would be the library walk that `htpvs` exists to avoid.
        """
        self._current_kind = "shard"
        self._current_molecule = None
        self._current_complex = None
        self._current_binding_sites = []
        self.summary_tree.clear()
        path = Path(str(getattr(shard, "path", "") or ""))
        self._add_section(
            "File",
            {
                "ID": getattr(shard, "id", None),
                "Status": getattr(shard, "status", None),
                "Shards": getattr(shard, "n_shards", None),
                "Total": getattr(shard, "n_records", None),
                "Active": getattr(shard, "n_active", None),
                "Import batches": getattr(shard, "scopes", None),
                "Path": str(path),
                "Size": f"{path.stat().st_size:,} bytes" if path.is_file() else "missing",
            },
        )
        error = str(getattr(shard, "error", "") or "")
        if error:
            self._add_section("Error", {"Message": error})
        preps = self.runtime.molecules.file_preps(int(getattr(shard, "id", 0) or 0))
        self._add_section("Prepared", {
            family: f"{prepared:,} record(s)" + (f" · {failed:,} failed" if failed else "")
            for family, (prepared, failed) in sorted(preps.items())
        } or {"Status": "not prepared"})
        header = _shard_header(path)
        # The one per-molecule thing worth surfacing: why the last preparation dropped ligands.
        # A sharded library has no per-molecule row to carry an error: the prepared file's
        # dropped rows hold every id with its reason.
        reasons = self.runtime.molecules.file_prep_failures(int(getattr(shard, "id", 0) or 0))
        if reasons:
            self._add_section("Preparation failures", {reason: str(n) for reason, n in sorted(reasons.items())})
        self.json_text.setPlainText(json.dumps(header, indent=2, ensure_ascii=False, default=str))
        self._sync_actions()

    def show_shard_molecule(self, molecule) -> None:
        self.clear_details()
        self._add_section("Summary", {
            "ID": molecule.display_id,
            "Name": molecule.name,
            "Usage": molecule.usage_class,
            "Container ID": molecule.container_id,
            "Shard": molecule.shard_index,
            "Source": molecule.source,
            "Format": molecule.format,
        })
        self.json_text.setPlainText(json.dumps({
            "container": molecule.container_path,
            "stored_format": molecule.structure[1],
        }, indent=2, ensure_ascii=False))

    def clear_details(self) -> None:
        self._current_kind = ""
        self._current_molecule = None
        self._current_complex = None
        self._current_binding_sites = []
        self.summary_tree.clear()
        self.json_text.clear()
        self._current_model = None
        self._plddt_model = None
        self._sync_actions()

    def _add_section(self, title: str, values: dict[str, object]) -> None:
        section = QTreeWidgetItem([str(title), ""])
        self.summary_tree.addTopLevelItem(section)
        for key, value in values.items():
            section.addChild(QTreeWidgetItem([str(key), "" if value is None else str(value)]))
        section.setExpanded(True)

    def _binding_site_item(self, site: BindingSite) -> QTreeWidgetItem:
        item = QTreeWidgetItem(
            [
                str(site.name or site.source or "site"),
                f"{site.source} | {site.source_ref}",
            ]
        )
        item.setData(0, Qt.UserRole, ("binding_site", int(site.id or 0)))
        return item

    def _selected_binding_site(self) -> BindingSite | None:
        selected = self.summary_tree.selectedItems()
        if selected:
            payload = selected[0].data(0, Qt.UserRole)
            if isinstance(payload, tuple) and len(payload) == 2 and payload[0] == "binding_site":
                site_id = int(payload[1] or 0)
                for site in self._current_binding_sites:
                    if int(site.id or 0) == site_id:
                        return site
        if self._current_molecule is not None:
            for site in self._current_binding_sites:
                if site.is_active:
                    return site
        return self._current_binding_sites[0] if self._current_binding_sites else None

    def _sync_actions(self) -> None:
        primary_text = "Show"
        secondary_text = "Show"
        primary_enabled = False
        secondary_enabled = False
        binding_enabled = False

        if self._current_kind == "molecule" and self._current_molecule is not None:
            if bool(getattr(self._current_molecule, "is_receptor", False)):
                primary_text = "Show Current"
                secondary_text = "Show Stored"
            else:
                primary_text = "Show Current"
                secondary_text = "Show Stored"
            primary_enabled = True
            secondary_enabled = True
            binding_enabled = self._selected_binding_site() is not None
        elif self._current_kind == "complex" and self._current_complex is not None:
            primary_text = "Show Pair"
            secondary_text = "Show Reference"
            primary_enabled = True
            secondary_enabled = bool(self._current_complex.reference_receptor_payload_id)

        self.show_primary_button.setText(primary_text)
        self.show_secondary_button.setText(secondary_text)
        self.show_primary_button.setEnabled(primary_enabled)
        self.show_secondary_button.setEnabled(secondary_enabled)
        self.show_binding_site_button.setEnabled(binding_enabled)
        predicted = self._current_kind == "molecule" and bool(getattr(self._plddt_model, "payload_id", None))
        historical = predicted and self._plddt_model is not self._current_model
        self.show_plddt_button.setText("Color prediction by pLDDT" if historical else "Color by pLDDT")
        self.show_plddt_button.setToolTip(
            "Display the saved ESMFold prediction colored by confidence. "
            "Show Current returns to the working structure without changing it."
        )
        self.show_plddt_button.setEnabled(predicted)
        self.plddt_legend.setVisible(predicted)

    def _emit_plddt_action(self) -> None:
        if self._current_kind == "molecule" and self._current_molecule is not None and self._plddt_model is not None:
            self.show_plddt_requested.emit(self._current_molecule, int(self._plddt_model.payload_id))

    def _emit_primary_action(self) -> None:
        if self._current_kind == "molecule" and self._current_molecule is not None:
            self.show_molecule_requested.emit(self._current_molecule, "current")
            return
        if self._current_kind == "complex" and self._current_complex is not None:
            self.show_complex_requested.emit(self._current_complex)

    def _emit_secondary_action(self) -> None:
        if self._current_kind == "molecule" and self._current_molecule is not None:
            self.show_molecule_requested.emit(self._current_molecule, "stored")
            return
        if self._current_kind == "complex" and self._current_complex is not None:
            payload_id = self._current_complex.reference_receptor_payload_id
            if payload_id:
                self.show_payload_requested.emit(int(payload_id), f"complex_reference_{int(self._current_complex.id or 0)}")

    def _emit_binding_site_action(self) -> None:
        if self._current_kind != "molecule" or self._current_molecule is None:
            return
        site = self._selected_binding_site()
        if site is None:
            return
        self.show_binding_site_requested.emit(self._current_molecule, site)


__all__ = ["CatalogDetailsView"]


def _shard_header(path: Path) -> dict:
    """What the shard file itself declares: its counts from the header, the rest from its first
    shard (every shard of a file shares them), so no library walk."""
    if not path.is_file():
        return {"error": "shard file not found"}
    try:
        from ms_flow.core.data.shard import Shard, file_groups

        groups = [group for group in file_groups(path) if not group.retired]
        with Shard.open(path, shard=groups[0].shard if groups else None) as shard_file:
            return {
                "dataset_id": str(shard_file.dataset_id),
                "shard_id": shard_file.shard_id,
                "shards": len(groups),
                "record_count": sum(group.n_records for group in groups),
                "kind": shard_file.kind,
                "serializer": shard_file.serializer,
                "metadata": shard_file.metadata,
            }
    except Exception as exc:  # noqa: BLE001 - a broken shard shows why, it does not blank the panel
        return {"error": f"{type(exc).__name__}: {exc}"}
