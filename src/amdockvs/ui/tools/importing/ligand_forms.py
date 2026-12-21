"""The Filters, Prepare and Activity tabs of the ligand importer; each adds its part to the import policy."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QScrollArea,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)


def _checkbox(text: str, *, checked: bool = False) -> QCheckBox:
    widget = QCheckBox(text)
    widget.setChecked(bool(checked))
    return widget


def _optional_spinbox(*, minimum: int, maximum: int, step: int = 1, default: int = 0) -> QSpinBox:
    widget = QSpinBox()
    widget.setRange(0, maximum)
    widget.setSingleStep(step)
    widget.setSpecialValueText("No limit")
    widget.setValue(default)
    widget.setMinimum(minimum)
    return widget


def _smarts_list(text: str) -> list[str]:
    """Split on the commas between patterns, never on the OR inside an atom: ``[N,O]`` is one.

    SMARTS only allows a comma inside ``[...]`` (an atom list, or a ``$(...)`` within one), so a
    comma outside every bracket can only be a separator.
    """
    patterns: list[str] = []
    current: list[str] = []
    depth = 0
    for char in text:
        if char in "[(":
            depth += 1
        elif char in "])":
            depth = max(depth - 1, 0)
        elif char == "," and depth == 0:
            patterns.append("".join(current))
            current = []
            continue
        current.append(char)
    patterns.append("".join(current))
    return [pattern.strip() for pattern in patterns if pattern.strip()]


def finalize_import_prefilter_policy(policy: dict[str, Any]) -> dict[str, Any] | None:
    """Return the policy only if it filters, prepares, splits fragments or maps an activity."""
    from amdockvs.io.payloads import validate_prefilter

    # Activity isn't "active" filtering but must still reach the materializer.
    activity_property = str(policy.get("activity_property") or "").strip()
    activity_columns = tuple(policy.get("activity_columns") or ())
    validated = validate_prefilter(policy)  # ValueError: the dialog shows it, nothing is queued
    keep = (validated.is_active() or validated.changes_import() or validated.identity_keys()
            or activity_property or activity_columns)
    return policy if keep else None


class ProjectLigandSelectionForm(QWidget):
    """The selection and transfer options for each project in the import list. With ``library``,
    for each library instead: its ligands come whole (both structures), every part it holds checked."""

    def __init__(self, parent=None, *, library: bool = False):
        super().__init__(parent)
        layout = QFormLayout(self)
        self.library = library
        self.source = QComboBox(self)
        self.mode = QComboBox(self)
        if library:
            self.mode.addItem("Copy into this project", "copy")
            self.mode.addItem("Use by reference (read from the library; copied when sent to a cluster)", "reference")
        else:
            self.mode.addItem("Copy data", "copy")
            self.mode.addItem("Link to source project", "reference")
        self.ids = QLineEdit(self)
        self.ids.setPlaceholderText("All ligands, or e.g. 12, 34, 100-200")
        self.from_set = QComboBox(self)  # a library's ligands: all, or the members of one of its sets
        self.layers = {
            "include_original": _checkbox("Original structures", checked=True),
            "include_current": _checkbox("Current structures", checked=True),
            "include_preparations": _checkbox("Docking preparations (PDBQT)", checked=True),
            "include_descriptors": _checkbox("Molecular descriptors", checked=True),
            "include_fingerprints": _checkbox("Fingerprints", checked=True),
            "include_properties": _checkbox("Imported properties", checked=True),
            "include_activities": _checkbox("Experimental activities"),
            "include_sets": _checkbox("Sets (members join the set of the same name)"),
        }
        self.layers["include_preparations"].setToolTip(
            "With both structure layers unchecked, import ligands that have a prepared PDBQT "
            "or receive a new structure during import."
        )
        self._defaults = {name: library or name not in ("include_activities", "include_sets") for name in self.layers}
        self.apply_policy = _checkbox("Apply the Filters and Prepare tabs")
        self._current = None
        self._settings = {}
        self.source.currentIndexChanged.connect(self._source_changed)
        layout.addRow("Source library" if library else "Source project", self.source)
        layout.addRow("Import mode", self.mode)
        if library:  # an entry id means nothing outside the library: the whole of it comes
            self.ids.hide()
            note = QLabel("Every ligand comes with its structure as imported and as last edited, "
                          "its name and identity. A part the library does not hold brings nothing.")
            note.setWordWrap(True)
            layout.addRow(note)
            layout.addRow("Ligands", self.from_set)
        else:
            layout.addRow("IDs and ranges", self.ids)
        layout.addRow(self.apply_policy)
        for name, checkbox in self.layers.items():
            if library and name in ("include_original", "include_current"):
                checkbox.hide()  # checked, never shown: a library entry is its structure
            else:
                layout.addRow(checkbox)

    def set_projects(self, paths: list[str]) -> None:
        if paths == [self.source.itemData(index) for index in range(self.source.count())]:
            return
        self.source.blockSignals(True)
        self.source.clear()
        for path in paths:
            self.source.addItem(f"{Path(path).parent.name} — {path}", path)
        index = self.source.findData(self._current)
        self.source.setCurrentIndex(max(0, index) if paths else -1)
        self.source.blockSignals(False)
        self._source_changed()
        self._settings = {path: value for path, value in self._settings.items() if path in paths}

    def select(self, path: str) -> None:
        index = self.source.findData(path)
        if index >= 0:
            self.source.setCurrentIndex(index)

    def _save(self) -> None:
        if self._current is not None:
            self._settings[self._current] = {
                "mode": self.mode.currentData(),
                "selection": self.ids.text(),
                "from_set": self.from_set.currentData(),
                "apply_policy": self.apply_policy.isChecked(),
                **{name: box.isChecked() for name, box in self.layers.items()},
            }

    def _source_changed(self) -> None:
        self._save()
        self._current = self.source.currentData()
        settings = self._settings.get(self._current, {})
        self.mode.setCurrentIndex(self.mode.findData(settings.get("mode", "copy")))
        self.ids.setText(settings.get("selection", ""))
        if self.library:
            self._list_sets(settings.get("from_set"))
        self.apply_policy.setChecked(settings.get("apply_policy", False))
        for name, box in self.layers.items():
            box.setChecked(settings.get(name, self._defaults[name]))

    def _list_sets(self, chosen) -> None:
        from amdockvs.project.libraries import library_sets

        self.from_set.clear()
        self.from_set.addItem("All ligands", None)
        # ponytail: read on the GUI thread (set rows + one sidecar size each); run_async if a library has many sets
        try:
            sets = library_sets(self._current) if self._current else []
        except Exception:  # noqa: BLE001 - an unreadable library lists no sets; the import says why
            sets = []
        for entry in sets:
            self.from_set.addItem(f"Set {entry['name']} ({entry['n_members']})", entry["id"])
        self.from_set.setCurrentIndex(max(0, self.from_set.findData(chosen)))

    def options(self) -> dict[str, dict]:
        from amdockvs.project.interchange import parse_project_selection

        self._save()
        out = {}
        for index in range(self.source.count()):
            path = self.source.itemData(index)
            values = self._settings.get(path, {"mode": "copy"}).copy()
            ids, ranges = parse_project_selection(values.pop("selection", ""))
            from_set = values.pop("from_set", None)
            if from_set is not None and self.library:
                values["from_set"] = from_set
            out[path] = {**values, "molecule_ids": ids, "molecule_ranges": ranges}
        return out


class ImportFilterCriteriaForm(QWidget):
    """Cheap drug-likeness / property / substructure filters (streaming scope)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QFormLayout(self)
        # Spin boxes keep their natural width (arrows beside the value); the SMARTS fields stretch.
        layout.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.ExpandingFieldsGrow)
        self.exclude_pains = _checkbox("Exclude PAINS matches", checked=False)
        self.require_ro5 = _checkbox("Require Rule of 5 compliance", checked=False)
        self.max_ro5_violations = _optional_spinbox(minimum=0, maximum=4)
        self.max_rotatable_bonds = _optional_spinbox(minimum=0, maximum=1024, default=32)
        self.max_heavy_atoms = _optional_spinbox(minimum=0, maximum=50000)
        self.mw_min = _optional_spinbox(minimum=0, maximum=5000)
        self.mw_max = _optional_spinbox(minimum=0, maximum=5000)
        mw_row = QHBoxLayout()
        mw_row.addWidget(self.mw_min)
        mw_row.addWidget(QLabel("-"), alignment=Qt.AlignmentFlag.AlignCenter)
        mw_row.addWidget(self.mw_max)
        self.include_smarts = QLineEdit(self)
        self.include_smarts.setPlaceholderText("SMARTS, comma-separated - keep matches")
        self.exclude_smarts = QLineEdit(self)
        self.exclude_smarts.setPlaceholderText("SMARTS, comma-separated - drop matches")
        layout.addRow(self.exclude_pains)
        layout.addRow(self.require_ro5)
        layout.addRow("Max Ro5 violations", self.max_ro5_violations)
        layout.addRow("Max Rotatable Bonds", self.max_rotatable_bonds)
        layout.addRow("Max Heavy Atoms", self.max_heavy_atoms)
        layout.addRow("MW range (0 = off)", mw_row)
        layout.addRow("Include SMARTS", self.include_smarts)
        layout.addRow("Exclude SMARTS", self.exclude_smarts)

    def contribute(self, policy: dict[str, Any]) -> None:
        policy.update(
            {
                "exclude_pains": self.exclude_pains.isChecked(),
                "require_ro5": self.require_ro5.isChecked(),
                "max_ro5_violations": int(self.max_ro5_violations.value()) if int(self.max_ro5_violations.value()) > 0 else None,
                "max_rotatable_bonds": int(self.max_rotatable_bonds.value()) or None,
                "max_heavy_atoms": int(self.max_heavy_atoms.value()) or None,
                "include_smarts": _smarts_list(self.include_smarts.text()),
                "exclude_smarts": _smarts_list(self.exclude_smarts.text()),
            }
        )
        mw_lo = float(self.mw_min.value()) or None
        mw_hi = float(self.mw_max.value()) or None
        if mw_lo is not None or mw_hi is not None:
            policy["property_ranges"] = {"mw": (mw_lo, mw_hi)}


class ImportPrepareForm(QWidget):
    """Opt-in structure prep applied to the kept ligand fragment at import (each only if missing)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QFormLayout(self)
        self.add_hs = _checkbox("Add hydrogens (if missing)", checked=False)
        self.gen_3d = _checkbox("Generate 3D coordinates (if missing)", checked=False)
        self.canonical_tautomer = _checkbox("Standardize to canonical tautomer", checked=False)
        self.gen_3d.setToolTip("Embeds an ETKDG conformer and adds hydrogens - slow over huge libraries.")
        self.canonical_tautomer.setToolTip(
            "Picks ONE canonical tautomer per molecule. Enumerating tautomers into separate "
            "molecules is a distinct step (planned for Molecule Tools), not this checkbox."
        )
        self.split_fragments = _checkbox("Split fragments into separate molecules", checked=False)
        self.split_fragments.setToolTip(
            "Import keeps the largest organic fragment of each record. With this on, every other "
            "distinct organic fragment enters as its own molecule (duplicates and ions skipped)."
        )
        layout.addRow(self.add_hs)
        layout.addRow(self.gen_3d)
        layout.addRow(self.canonical_tautomer)
        # Descriptors are no longer computed at import (the tools compute them): no checkbox for them.
        # Slowdowns measured on 100k SMILES (2026-12-05): 1.7 s plain, 4.0 s InChIKey, 3.3 s SMILES.
        self.inchikey = _checkbox("Compute InChIKey (import ~2.5x slower)", checked=False)
        self.canonical_smiles = _checkbox("Compute canonical SMILES (import ~2x slower)", checked=False)
        for box in (self.inchikey, self.canonical_smiles):
            box.setToolTip(
                "Identity keys match activities and find duplicates. Recommended: leave this off and "
                "compute it later, on demand, as a separate job (Compute tool)."
            )
        layout.addRow(self.split_fragments)
        layout.addRow(self.inchikey)
        layout.addRow(self.canonical_smiles)

    def contribute(self, policy: dict[str, Any]) -> None:
        policy.update(
            {
                "inchikey": self.inchikey.isChecked(),
                "canonical_smiles": self.canonical_smiles.isChecked(),
                "add_hs": self.add_hs.isChecked(),
                "gen_3d": self.gen_3d.isChecked(),
                "canonical_tautomer": self.canonical_tautomer.isChecked(),
                "split_fragments": self.split_fragments.isChecked(),
            }
        )


_ACTIVITY_STRUCTURAL = {"smiles", "canonical_smiles", "smiles_canonical", "inchikey", "inchi_key",
                        "inchi key", "name", "id", "title", "compound", "molecule", "mol_id", "molecule_id"}


def _sniff_activity_columns(path: str) -> dict[str, str]:
    """Read the header + a few rows of a CSV/SMILES table and return {numeric column -> kind}
    ('categorical' if every sampled value is a 0/1 label, else 'continuous'). Non-numeric and
    structural (smiles/name/id) columns are omitted — they can't be activity endpoints."""
    from amdockvs.io.parsers.readers import _sniff_smiles_table

    file_path = Path(path)
    if file_path.suffix.lower() not in {".csv", ".tsv", ".txt", ".smi", ".smiles"}:
        return {}
    # The importer's own reading of the table: a tab-separated .smi/.txt is one too, and a
    # picker that guessed by suffix offered no columns for it.
    _header, delimiter, _smiles_col, _name_col = _sniff_smiles_table(file_path)
    with file_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter, skipinitialspace=delimiter == " ")
        columns = list(reader.fieldnames or [])
        sample = [row for _, row in zip(range(40), reader)]
    kinds: dict[str, str] = {}
    for col in columns:
        if col.strip().lower() in _ACTIVITY_STRUCTURAL:
            continue
        values = [str(r.get(col) or "").strip() for r in sample]
        nonempty = [v for v in values if v]
        if not nonempty:
            continue
        parsed = []
        for v in nonempty:
            try:
                parsed.append(float(v))
            except ValueError:
                parsed = None
                break
        if parsed is None:
            continue  # not a numeric column
        kinds[col] = "categorical" if all(p in (0.0, 1.0) for p in parsed) else "continuous"
    return kinds


class ImportActivityForm(QWidget):
    """Activity ingestion at import: one 'Activity from tag' (with optional pIC50 transform) AND a
    multi-column chip picker that auto-detects every numeric column (e.g. Tox21's 12 assays) so a
    wide CSV becomes molecules + many activity endpoints in a single import."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        single = QFormLayout()
        self.activity_property = QLineEdit(self)
        self.activity_property.setPlaceholderText("SDF tag or CSV column, e.g. IC50 (blank = off)")
        self.activity_endpoint = QLineEdit(self)
        self.activity_endpoint.setPlaceholderText("endpoint (defaults to tag)")
        self.activity_unit = QComboBox(self)
        self.activity_unit.setEditable(True)
        self.activity_unit.addItems(["", "nM", "uM", "mM", "M", "pM"])
        self.activity_transform = QComboBox(self)
        self.activity_transform.addItems(["(none)", "pIC50", "pKi", "pEC50"])
        activity_row = QHBoxLayout()
        for w in (self.activity_property, self.activity_endpoint, self.activity_unit, self.activity_transform):
            activity_row.addWidget(w)
        single.addRow("Activity from file tag/column", activity_row)
        layout.addLayout(single)

        self.columns_box = QGroupBox("Activity columns (auto-detected from the CSV)", self)
        self.columns_box.setToolTip("Tick each numeric column to load as its own endpoint. "
                                    "0/1 columns are stored as categorical, others as continuous.")
        box_layout = QVBoxLayout(self.columns_box)
        self._chips_host = QWidget(self.columns_box)
        self._chips_layout = QVBoxLayout(self._chips_host)
        self._chips_layout.setContentsMargins(0, 0, 0, 0)
        scroll = QScrollArea(self.columns_box)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        scroll.setWidget(self._chips_host)
        box_layout.addWidget(scroll)
        layout.addWidget(self.columns_box)
        self._chips: dict[str, QCheckBox] = {}
        self._detected_kinds: dict[str, str] = {}
        self.columns_box.setVisible(False)

    def set_source_files(self, paths: list[str]) -> None:
        """Called by the import dialog when the reference files change: offer the numeric columns
        of every one of them as chips. Hidden when none is a table.

        New columns come unticked: a numeric column is not an assay, and pre-ticking turned every
        tabular import into an activity import. A column offered before keeps its tick, so
        marking another file does not undo the picks already made. A column numeric in several
        files is categorical only if it is 0/1 in all of them.
        """
        kinds: dict[str, str] = {}
        for path in paths:
            for column, kind in _sniff_activity_columns(path).items():
                kinds[column] = kind if kinds.get(column, kind) == kind else "continuous"
        ticked = {column for column, chip in self._chips.items() if chip.isChecked()}
        for chip in self._chips.values():
            chip.setParent(None)
        self._chips.clear()
        self._detected_kinds = kinds
        for column, kind in kinds.items():
            chip = QCheckBox(f"{column}  ({kind})", self._chips_host)
            chip.setChecked(column in ticked)
            self._chips_layout.addWidget(chip)
            self._chips[column] = chip
        self.columns_box.setVisible(bool(kinds))

    def contribute(self, policy: dict[str, Any]) -> None:
        activity_property = self.activity_property.text().strip()
        if activity_property:
            transform = self.activity_transform.currentText()
            policy["activity_property"] = activity_property
            policy["activity_endpoint"] = self.activity_endpoint.text().strip()
            policy["activity_unit"] = self.activity_unit.currentText().strip()
            policy["activity_transform"] = "" if transform == "(none)" else transform
        picked = [col for col, chip in self._chips.items() if chip.isChecked()]
        if picked:
            policy["activity_columns"] = tuple(picked)
            policy["activity_kinds"] = {col: self._detected_kinds[col] for col in picked}


__all__ = ["ImportActivityForm", "ImportFilterCriteriaForm", "ImportPrepareForm", "finalize_import_prefilter_policy"]
