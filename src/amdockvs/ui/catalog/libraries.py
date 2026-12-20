"""AMDockVS's side of the MolSuite libraries: pick or create one, export ligands to it, add one
as an Import source. The libraries list is `ms_components.ms_libraries`; the work is
`amdockvs.project.libraries`."""
from __future__ import annotations

from pathlib import Path

from ms_components.ms_libraries import LibrariesWidget
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QDialogButtonBox, QInputDialog, QMessageBox, QPushButton, QVBoxLayout

from amdockvs.core.constants import AMDOCKVS_APP_ID
from amdockvs.io.import_stats import DUPLICATE, IMPORTED
from amdockvs.project.libraries import LIBRARY_TYPES, create_ligand_library
from amdockvs.ui.common.async_query import run_async


class LibraryDialog(QDialog):
    """AMDockVS's libraries to pick one from; with ``create``, a New library button too."""

    def __init__(self, parent, *, title: str, create: bool = False):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(760, 420)
        layout = QVBoxLayout(self)
        # ponytail: listed on the GUI thread (catalog rows + a folder size each); pass run=run_async if it lags
        self.libraries = LibrariesWidget(app_id=AMDOCKVS_APP_ID, type_ids=LIBRARY_TYPES, manage=False, parent=self)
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
        titles = {kind.title: type_id for type_id, kind in LIBRARY_TYPES.items()}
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


def export_to_library(parent, runtime, objects) -> None:
    """The selected ligands into a library, off the GUI thread: one entry per InChIKey there."""
    ids = [int(o.id) for o in objects or () if getattr(o, "id", None) is not None]
    title = "Export to library"
    if not ids:
        QMessageBox.information(parent, title, "Select at least one ligand to export.")
        return
    dialog = LibraryDialog(parent, title=title, create=True)
    if dialog.exec() != QDialog.Accepted or not (library := dialog.chosen()):
        return
    def done(tally):
        merged = tally.get(DUPLICATE, 0)
        QMessageBox.information(parent, title, f"{tally.get(IMPORTED, 0)} new ligand(s) in {Path(library).name}"
                                + (f"; {merged} already there, merged onto them." if merged else "."))

    run_async(lambda: runtime.loader.export_ligands(library, molecule_ids=ids), done,
              on_error=lambda exc: QMessageBox.critical(parent, title, f"Could not export:\n{exc}"), busy=parent)


def add_library_source(parent, table) -> str | None:
    """A library added to the Import list: it reads as a project (its ``project.db``)."""
    dialog = LibraryDialog(parent, title="Add a library")
    if dialog.exec() != QDialog.Accepted or not (library := dialog.chosen()):
        return None
    path = str(Path(library) / "project.db")
    table.add_files([path])
    return path


__all__ = ["LibraryDialog", "add_library_source", "export_to_library"]
