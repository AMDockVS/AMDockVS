"""AMDockVS's side of the MolSuite libraries: pick or create one, export ligands to it, add one
as an Import source. The libraries list is `ms_components.ms_libraries`; the work is
`amdockvs.project.libraries`."""
from __future__ import annotations

from pathlib import Path

from ms_components.ms_libraries import LibrariesWidget, LibraryEditor
from ms_flow.library import library_info
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox, QDialog, QDialogButtonBox, QGridLayout, QGroupBox, QHBoxLayout, QInputDialog, QLabel, QMessageBox,
    QListWidget, QListWidgetItem, QPushButton, QRadioButton, QVBoxLayout,
)

from amdockvs.core.constants import AMDOCKVS_APP_ID
from amdockvs.project.libraries import (
    LIBRARY_TYPES, LIGAND_TYPES, QSAR_MODELS, RECEPTORS, LibraryContents, create_ligand_library, library_entries,
    protocol_warning,
)
from amdockvs.ui.common.async_query import run_async


class LibraryDialog(QDialog):
    """AMDockVS's libraries to pick one from (of ``types`` only, when given); with ``create``, a
    New library button too."""

    def __init__(self, parent, *, title: str, create: bool = False, types=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(760, 420)
        layout = QVBoxLayout(self)
        # ponytail: listed on the GUI thread (catalog rows + a folder size each); pass run=run_async if it lags
        self.types = {k: t for k, t in LIBRARY_TYPES.items() if types is None or k in types}
        self.libraries = LibrariesWidget(app_id=AMDOCKVS_APP_ID, type_ids={k: t.title for k, t in self.types.items()},
                                         manage=False, parent=self)
        layout.addWidget(self.libraries, 1)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel, self)
        self.ok = buttons.button(QDialogButtonBox.Ok)
        if create:
            self.new_button = QPushButton("New library…", self)
            self.new_button.clicked.connect(self.new_library)
            buttons.addButton(self.new_button, QDialogButtonBox.ActionRole)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.libraries.items.itemSelectionChanged.connect(self._sync)
        self.libraries.library_chosen.connect(lambda _path: self.accept())
        self.libraries.refresh()
        self._sync()

    def _sync(self):
        self.ok.setEnabled(self.chosen() is not None)

    def chosen(self) -> str | None:
        return self.libraries.selected_path()

    def new_library(self):
        name, ok = QInputDialog.getText(self, "New library", "Name:")
        if not ok or not name.strip():
            return
        titles = {kind.title: type_id for type_id, kind in self.types.items()}
        title = next(iter(titles))
        if len(titles) > 1:
            title, ok = QInputDialog.getItem(self, "New library", "What it keeps:", list(titles), 0, False)
            if not ok:
                return
        try:
            row = create_ligand_library(name.strip(), titles[title])
        except (OSError, ValueError) as exc:
            QMessageBox.critical(self, "New library", str(exc))
            return
        self.libraries.refresh()
        for n in range(self.libraries.items.rowCount()):
            if self.libraries.items.item(n, 0).data(Qt.UserRole)[1] == row.path:
                self.libraries.items.selectRow(n)


class LibrariesManager(QDialog):
    """AMDockVS's libraries to rename, delete or edit."""

    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("Libraries")
        self.resize(820, 440)
        layout = QVBoxLayout(self)
        self.libraries = LibrariesWidget(run=run_async, app_id=AMDOCKVS_APP_ID, editable=True,
                                         type_ids={k: t.title for k, t in LIBRARY_TYPES.items()}, parent=self)
        self.libraries.edit_requested.connect(lambda path: edit_library_contents(self, path))
        self.libraries.library_chosen.connect(lambda path: edit_library_contents(self, path))
        layout.addWidget(self.libraries, 1)
        buttons = QDialogButtonBox(QDialogButtonBox.Close, self)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.libraries.refresh()


def manage_libraries(parent) -> None:
    LibrariesManager(parent).exec()


def edit_library_contents(parent, path: str) -> None:
    """The library at ``path`` in the library editor; each change is saved as it is made."""
    try:
        contents = LibraryContents(path)
    except (OSError, ValueError) as exc:
        QMessageBox.information(parent, "Edit library", str(exc))
        return
    dialog = QDialog(parent)
    dialog.setWindowTitle(f"Edit library — {Path(path).name}")
    dialog.resize(860, 560)
    layout = QVBoxLayout(dialog)
    note = QLabel("Each change is saved to the library as it is made. Projects that imported from "
                  "it are told it changed the next time they open.", dialog)
    note.setWordWrap(True)
    layout.addWidget(note)
    dialog.editor = LibraryEditor(contents, run=run_async, parent=dialog)
    layout.addWidget(dialog.editor, 1)
    buttons = QDialogButtonBox(QDialogButtonBox.Close, dialog)
    buttons.rejected.connect(dialog.reject)
    layout.addWidget(buttons)
    dialog.exec()
    if isinstance(parent, LibrariesManager):
        parent.libraries.refresh()  # the revision moved


# What a ligand can carry into a library: (include_* switch, label, what it is).
PARTS = (
    ("include_original", "Structure as imported",
     "The original record (SDF, MOL2, PDB, SMILES…) exactly as it came in."),
    ("include_current", "Current structure",
     "The structure after its edits in this project: protonation, 3D coordinates, minimization."),
    ("include_descriptors", "Descriptors",
     "Computed descriptors (molecular weight, logP, TPSA, H-bond donors/acceptors, rings…), "
     "the RDKit 2D block and the PAINS alerts."),
    ("include_fingerprints", "Fingerprints",
     "The fingerprints computed for similarity, clustering and QSAR (Morgan, MACCS…), every kind."),
    ("include_properties", "Properties",
     "The fields that came with the ligand: SD tags, CSV columns."),
    ("include_preparations", "Docking preparation",
     "The prepared PDBQT, so the ligand docks without being prepared again."),
    ("include_activities", "Activities",
     "Measured activities (IC50, Ki, Kd…) and their units, for QSAR."),
    ("include_sets", "Sets",
     "The sets these ligands belong to, by name: the library set of that name gains them."),
)
_STRUCTURE_PARTS = ("include_original", "include_current", "include_preparations")


MARK_CHOICES = (
    ("active", "Only the active ones: those that passed every filter (with a docking preparation, "
               "only the prepared ones)"),
    ("keep", "All, the excluded ones still marked as excluded (same reason)"),
    ("drop", "All, without their exclusion marks"),
)


class ExportDialog(LibraryDialog):
    """Which ligands, into which library, with what: the library's type presets what to include."""

    def __init__(self, parent, *, selected: int):
        super().__init__(parent, title="Export ligands to a library", create=True,
                         types=LIGAND_TYPES)
        self.ok.setText("Export")
        layout = self.layout()
        scope = QGroupBox("Ligands", self)
        row = QHBoxLayout(scope)
        self.selected_ligands = QRadioButton(f"The {selected} selected ligand(s)", scope)
        self.all_ligands = QRadioButton("All ligands in the project", scope)
        self.selected_ligands.setEnabled(selected > 0)
        (self.selected_ligands if selected else self.all_ligands).setChecked(True)
        row.addWidget(self.selected_ligands)
        row.addWidget(self.all_ligands)
        row.addStretch()
        layout.insertWidget(0, scope)
        self.type_note = QLabel(self)
        self.type_note.setWordWrap(True)
        layout.insertWidget(2, self.type_note)
        include = QGroupBox("What to include", self)
        grid = QGridLayout(include)
        self.checks = {}
        for n, (key, label, text) in enumerate(PARTS):
            self.checks[key] = check = QCheckBox(label, include)
            check.setToolTip(text)
            check.toggled.connect(self._sync)
            about = QLabel(text, include)
            about.setWordWrap(True)
            about.setEnabled(False)  # the dimmed palette: a description, not a control
            grid.addWidget(check, n, 0, Qt.AlignTop)
            grid.addWidget(about, n, 1)
        grid.setColumnStretch(1, 1)
        always = QLabel(
            "Always included: the name and the identity (InChIKey). The library keeps one entry per InChIKey: "
            "a ligand it has already is not added again; its new activities and missing properties are merged "
            "onto that entry. The export runs as a job; its summary goes to the notifications.", include)
        always.setWordWrap(True)
        grid.addWidget(always, len(PARTS), 0, 1, 2)
        layout.insertWidget(3, include)
        excluded = QGroupBox("Excluded ligands", self)
        column = QVBoxLayout(excluded)
        self.marks = {}
        for key, label in MARK_CHOICES:
            self.marks[key] = button = QRadioButton(label, excluded)
            column.addWidget(button)
        self.marks["active"].setChecked(True)
        layout.insertWidget(4, excluded)
        self.resize(760, 760)
        self.libraries.items.itemSelectionChanged.connect(self._preset)
        self._preset()

    def _preset(self):
        library = self.chosen()
        kind = LIBRARY_TYPES.get(library_info(library)["type_id"]) if library else None
        self.type_note.setText(f"{kind.title}: {kind.description} What it keeps is preset below; "
                               "you can include more." if kind else "Choose or create a library.")
        for key, check in self.checks.items():
            check.setChecked(bool(kind and kind.parts.get(key)))
        self._sync()

    def _sync(self):
        if not hasattr(self, "checks"):  # LibraryDialog's own call, before the parts exist
            return super()._sync()
        self.ok.setEnabled(self.chosen() is not None and any(self.checks[k].isChecked() for k in _STRUCTURE_PARTS))

    def parts(self) -> dict[str, bool]:
        return {key: check.isChecked() for key, check in self.checks.items()}

    def everything(self) -> bool:
        return self.all_ligands.isChecked()

    def mark_mode(self) -> str:
        return next(key for key, button in self.marks.items() if button.isChecked())


def export_to_library(parent, runtime, objects) -> None:
    """Export ligands (the selected ones, or all) to a library, as a job."""
    ids = [int(o.id) for o in objects or () if getattr(o, "id", None) is not None]
    dialog = ExportDialog(parent, selected=len(ids))
    if dialog.exec() != QDialog.Accepted or not (library := dialog.chosen()):
        return
    try:
        runtime.loader.submit_export_ligands(library, molecule_ids=None if dialog.everything() else ids,
                                             parts=dialog.parts(), marks=dialog.mark_mode())
    except Exception as exc:  # noqa: BLE001 - shown, not raised into the Qt event loop
        QMessageBox.critical(parent, "Export to library", f"Could not start the export:\n{exc}")


def add_library_source(parent, table) -> str | None:
    """A library added to the Import list (its ``project.db``): a Library row with its own options."""
    dialog = LibraryDialog(parent, title="Add a library", types=[k for k in LIBRARY_TYPES if k != RECEPTORS])
    if dialog.exec() != QDialog.Accepted or not (library := dialog.chosen()):
        return None
    path = str(Path(library) / "project.db")
    table.add_files([path])
    if warning := protocol_warning(library):  # warn, the import still goes ahead
        QMessageBox.warning(parent, "Library protocol", warning)
    return path


def pick_library(parent, *, title: str, create: bool, type_id: str) -> str | None:
    """A library of ``type_id``, picked (or created, with ``create``)."""
    dialog = LibraryDialog(parent, title=title, create=create, types=[type_id])
    return dialog.chosen() if dialog.exec() == QDialog.Accepted else None


def pick_model_library(parent, *, title: str, create: bool) -> str | None:
    return pick_library(parent, title=title, create=create, type_id=QSAR_MODELS)


def export_receptors_to_library(parent, runtime, objects) -> None:
    """The selected receptors (all when none is) to a receptor library: structures, binding sites
    and docking preparations."""
    ids = [int(o.id) for o in objects or () if getattr(o, "id", None) is not None]
    what = f"the {len(ids)} selected receptor(s)" if ids else "all receptors"
    if not (library := pick_library(parent, title=f"Export {what} to a library", create=True, type_id=RECEPTORS)):
        return
    run_async(lambda: runtime.loader.export_receptors(library, molecule_ids=ids or None),
              lambda n: QMessageBox.information(parent, "Export to library", f"{n} receptor(s) added to the library."),
              on_error=lambda exc: QMessageBox.warning(parent, "Export to library", str(exc)))


class EntriesDialog(QDialog):
    """The ``(id, name)`` entries of a library, read only, each checked until unchecked."""

    def __init__(self, parent, *, title: str, entries):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(420, 480)
        layout = QVBoxLayout(self)
        self.items = QListWidget(self)
        for entry_id, name in entries:
            item = QListWidgetItem(name, self.items)
            item.setData(Qt.UserRole, int(entry_id))
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Checked)
        layout.addWidget(self.items, 1)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel, self)
        self.ok = buttons.button(QDialogButtonBox.Ok)
        self.all_button = buttons.addButton("All", QDialogButtonBox.ResetRole)
        self.none_button = buttons.addButton("None", QDialogButtonBox.ResetRole)
        self.all_button.clicked.connect(lambda: self._check_all(Qt.Checked))
        self.none_button.clicked.connect(lambda: self._check_all(Qt.Unchecked))
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.items.itemChanged.connect(lambda _item: self.ok.setEnabled(bool(self.checked())))

    def _check_all(self, state) -> None:
        for row in range(self.items.count()):
            self.items.item(row).setCheckState(state)

    def checked(self) -> list[int]:
        return [self.items.item(r).data(Qt.UserRole) for r in range(self.items.count())
                if self.items.item(r).checkState() == Qt.Checked]


def pick_entries(parent, *, title: str, entries) -> list[int] | None:
    """The ids of the entries checked, or None when canceled."""
    dialog = EntriesDialog(parent, title=title, entries=entries)
    return dialog.checked() if dialog.exec() == QDialog.Accepted else None


def import_receptors_from_library(parent, runtime, done=None) -> None:
    """The receptors picked from a receptor library into the project, with their binding sites,
    docking preparations and complexes; one the project holds already gains what it lacks."""
    if not (library := pick_library(parent, title="Import receptors from a library", create=False, type_id=RECEPTORS)):
        return

    def _done(n):
        warning = protocol_warning(library)
        QMessageBox.information(parent, "Import from library", f"{n} receptor(s) imported."
                                + (f"\n\n{warning}" if warning else ""))
        if done:
            done()

    def _picked(entries):
        if not entries:
            QMessageBox.information(parent, "Import from library", "That library holds no receptors.")
            return
        if (ids := pick_entries(parent, title="Receptors to import", entries=entries)) is None:
            return
        run_async(lambda: runtime.loader.import_receptors(library, molecule_ids=ids), _done,
                  on_error=lambda exc: QMessageBox.warning(parent, "Import from library", str(exc)))

    run_async(lambda: library_entries(library), _picked,
              on_error=lambda exc: QMessageBox.warning(parent, "Import from library", str(exc)))


__all__ = ["EntriesDialog", "ExportDialog", "LibrariesManager", "LibraryDialog", "PARTS", "add_library_source", "export_receptors_to_library", "export_to_library",
           "import_receptors_from_library", "edit_library_contents", "manage_libraries", "pick_entries", "pick_library", "pick_model_library"]
