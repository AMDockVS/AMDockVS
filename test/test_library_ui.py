"""Export to a library from the Ligands table; add a library as an Import source."""
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from amdockvs.runtime import AMDockVSRuntime  # noqa: F401  (pydantic before PySide6)

pytest.importorskip("PySide6")
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QDialog, QInputDialog

from ms_flow.library import library_home, library_info

from amdockvs.project.libraries import LIBRARY_TYPES, create_ligand_library
from amdockvs.ui.catalog import libraries as ui


@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    QApplication.instance() or QApplication([])
    monkeypatch.setenv("MOLSUITE_HOME", str(tmp_path / "molsuite"))
    monkeypatch.delenv("MOLSUITE_LIBRARY_HOME", raising=False)


def _wait(condition, limit=5.0):
    import time

    end = time.monotonic() + limit
    while not condition() and time.monotonic() < end:
        QApplication.processEvents()
        time.sleep(0.01)
    return condition()


def test_the_dialog_creates_a_library_of_a_type_and_picks_it(monkeypatch):
    create_ligand_library("old", "amdockvs.structures")
    dialog = ui.LibraryDialog(None, title="Export to library", create=True)
    assert dialog.libraries.items.rowCount() == 1 and not dialog.ok.isEnabled()
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **k: ("hits", True))
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a, **k: (LIBRARY_TYPES["amdockvs.prepared"].title, True))
    dialog.new_library()
    assert dialog.chosen() == str(library_home() / "hits") and dialog.ok.isEnabled()


def test_model_libraries_are_listed_and_created_apart_from_ligand_ones(monkeypatch):
    create_ligand_library("acts", "amdockvs.activities")
    create_ligand_library("models", "amdockvs.qsar_models")
    assert ui.ExportDialog(None, selected=0).libraries.items.rowCount() == 1
    dialog = ui.LibraryDialog(None, title="Models", create=True, types=["amdockvs.qsar_models"])
    assert dialog.libraries.items.rowCount() == 1
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **k: ("more", True))
    monkeypatch.setattr(QInputDialog, "getItem", lambda *a, **k: pytest.fail("one type: nothing to ask"))
    dialog.new_library()
    assert dialog.chosen() == str(library_home() / "more")
    assert library_info(dialog.chosen())["type_id"] == "amdockvs.qsar_models"


def _pick(dialog, path):
    items = dialog.libraries.items
    items.selectRow(next(n for n in range(items.rowCount()) if items.item(n, 0).data(Qt.UserRole)[1] == path))


def test_the_export_dialog_presets_what_to_include_from_the_library_type():
    create_ligand_library("structures", "amdockvs.structures")
    acts = create_ligand_library("acts", "amdockvs.activities")
    dialog = ui.ExportDialog(None, selected=2)
    assert not dialog.ok.isEnabled() and not dialog.everything()
    _pick(dialog, acts.path)
    assert dialog.ok.isEnabled()
    assert dialog.parts() == {**LIBRARY_TYPES["amdockvs.activities"].parts}
    dialog.checks["include_preparations"].setChecked(True)
    assert dialog.parts()["include_preparations"] is True
    for name in ("include_original", "include_current", "include_preparations"):
        dialog.checks[name].setChecked(False)
    assert not dialog.ok.isEnabled()  # nothing to rebuild the ligand from
    dialog.all_ligands.setChecked(True)
    assert dialog.everything()
    assert ui.ExportDialog(None, selected=0).everything()  # no selection: the whole project


@pytest.mark.parametrize("objects, expected", [([SimpleNamespace(id=4), SimpleNamespace(id=7)], [4, 7]), ([], None)])
def test_export_queues_a_job_for_the_selection_or_the_whole_project(monkeypatch, objects, expected):
    row = create_ligand_library("hits", "amdockvs.activities")
    calls, shown = [], []

    def submit(library, *, molecule_ids, parts, marks):
        calls.append((library, molecule_ids, parts, marks))
        return "job"

    runtime = SimpleNamespace(loader=SimpleNamespace(submit_export_ligands=submit))

    def exec_(self):
        shown.append(self.everything())
        _pick(self, row.path)
        assert self.mark_mode() == "active"  # strict by default: only what passed every filter
        self.marks["keep"].setChecked(True)
        return QDialog.Accepted

    monkeypatch.setattr(ui.ExportDialog, "exec", exec_)
    ui.export_to_library(None, runtime, objects)
    assert shown == [expected is None]
    assert calls == [(row.path, expected, LIBRARY_TYPES["amdockvs.activities"].parts, "keep")]


def test_the_ligands_toolbar_exports_next_to_import():
    from amdockvs.ui.catalog.ligands import _ligand_table_config

    labels = [action.label for action in _ligand_table_config(runtime=None, window=lambda: None).toolbar_left]
    assert labels == ["Import…", "Export…"]


def test_the_receptors_toolbar_exports_to_a_receptor_library(monkeypatch):
    from amdockvs.ui.catalog.receptors import _receptor_table_config

    labels = [action.label for action in _receptor_table_config(runtime=None, window=lambda: None).toolbar_left]
    # Importing from a library is an option of the import dialog, not of the table.
    assert labels == ["Import…", "Export…", "Show Complexes"]
    asked, calls = [], []
    monkeypatch.setattr(ui, "pick_library", lambda *a, **k: asked.append(k["type_id"]) or "/lib")
    monkeypatch.setattr(ui, "run_async", lambda work, done, on_error: done(work()))
    monkeypatch.setattr(ui.QMessageBox, "information", lambda *args: None)
    runtime = SimpleNamespace(loader=SimpleNamespace(
        export_receptors=lambda library, *, molecule_ids: calls.append((library, molecule_ids)) or 1))
    ui.export_receptors_to_library(None, runtime, [SimpleNamespace(id=3)])
    ui.export_receptors_to_library(None, runtime, [])
    assert asked == ["amdockvs.receptors"] * 2 and calls == [("/lib", [3]), ("/lib", None)]


def test_projects_and_libraries_are_sources_of_the_receptor_importer(monkeypatch, tmp_path):
    """Each is a row of the table with its receptors to choose, imported by a job after the files'."""
    from ms_flow.api import ProjectStore

    from amdockvs.project.molecule_schema import ROLE_RECEPTOR
    from amdockvs.project.storage import open_strata_storage
    from amdockvs.project.strata_store import StrataMoleculeStore
    from amdockvs.ui.common import async_query
    from amdockvs.ui.tools.importing import receptors
    from amdockvs.ui.tools.importing.receptors import ReceptorImportDialog, ReceptorImportPanel

    library = create_ligand_library("kinases", "amdockvs.receptors")
    paths = [Path(library.path) / "project.db", tmp_path / "other" / "project.db", tmp_path / "bare" / "project.db"]
    for path, names in zip(paths, (("1abc", "2xyz"), ("3pqr",), ())):
        store = ProjectStore.open_at(path, storage_mode="strata")
        open_strata_storage(store)
        if names:
            StrataMoleculeStore(store).append([{"name": n, "format": "pdb", "record": n.encode()} for n in names],
                                              molecule_type="protein", role_mask=ROLE_RECEPTOR)
        store.dispose()
    kinases, other, bare = map(str, paths)
    told = []
    monkeypatch.setattr(async_query, "run_async", lambda work, done, **_: done(work()))
    monkeypatch.setattr(ReceptorImportPanel, "start_scan", lambda self: None)
    monkeypatch.setattr(receptors.QMessageBox, "information", lambda parent, title, text: told.append(text))
    monkeypatch.setattr(ui, "pick_library", lambda *a, **k: library.path)
    monkeypatch.setattr(receptors.QFileDialog, "getOpenFileNames", lambda *a, **k: ([other, bare], ""))

    dialog = ReceptorImportDialog(runtime=None, defer=True)
    panel = dialog.panel
    panel._on_add_library()
    panel._on_add_project()
    panel._on_add_project()  # one listed already is not listed twice
    cells = [[panel.table.item(row, column).text() for column in (0, 1)] for row in range(panel.table.rowCount())]
    assert cells == [["kinases", "Library"], ["other", "Project"]]
    assert all("bare: it has no receptors." in text for text in told) and dialog.import_button.isEnabled()
    button = panel.table.cellWidget(0, 2)
    assert button.text() == "All 2 receptors…"
    first, second = (entry_id for entry_id, _name in panel._sources[kinases]["entries"])
    monkeypatch.setattr(ui, "pick_entries", lambda parent, *, title, entries, checked: [second])
    button.click()
    assert button.text() == "1 of 2 receptors…"

    file = tmp_path / "4uwg.pdb"
    file.touch()
    panel._add_paths([str(file)])  # files go before the sources, which stay
    assert [panel.table.item(row, 0).text() for row in range(3)] == ["4uwg.pdb", "kinases", "other"]
    assert not dialog.import_button.isEnabled()  # its scan is pending
    assert panel.table.cellWidget(1, 2).text() == "1 of 2 receptors…"
    calls = []
    submit, _name = dialog.workflow_submit()
    jobs = submit(SimpleNamespace(loader=SimpleNamespace(
        load_receptors=lambda files, **_: calls.append(files) or ["files"],
        submit_project_receptors=lambda source, *, molecule_ids, depends_on: calls.append(
            (source, molecule_ids, depends_on)) or Path(source).parent.name)))
    assert calls[:2] == [[str(file)], (kinases, [second], ["files"])] and jobs == ["files", "kinases", "other"]
    assert calls[2][0] == other and calls[2][2] == ["files", "kinases"]

    panel._scan_complete = True
    panel.table.selectRow(1)
    panel._on_remove_selected_files()
    assert panel.file_paths == [str(file)] and list(panel.source_picks) == [other]
    panel.table.selectRow(0)
    panel._on_remove_selected_files()
    assert panel.is_ready() and panel.table.item(0, 0).text() == "other"  # a source alone is enough
    panel.table.selectRow(0)
    panel._on_remove_selected_files()
    assert not panel.is_ready() and panel.table.rowCount() == 0
    dialog.close()


def test_the_entries_of_a_library_are_picked_from_a_checked_list():
    dialog = ui.EntriesDialog(None, title="Pick", entries=[(5, "1abc"), (6, "2xyz"), (7, "3pqr")])
    assert dialog.checked() == [5, 6, 7]  # all, until unchecked
    dialog.items.item(1).setCheckState(Qt.Unchecked)
    assert dialog.checked() == [5, 7]
    dialog.none_button.click()
    assert dialog.checked() == [] and not dialog.ok.isEnabled()
    dialog.all_button.click()
    assert dialog.checked() == [5, 6, 7] and dialog.ok.isEnabled()
    assert ui.EntriesDialog(None, title="Pick", entries=[(5, "1abc"), (6, "2xyz")], checked=[6]).checked() == [6]


def test_a_library_is_an_import_source_of_its_own(monkeypatch, tmp_path):
    """A library row reads as a Library with its type, opens its own tab (not the project one) and
    always brings both structures, so an import from it never comes in empty."""
    from amdockvs.ui.tools.importing import LigandImportDialog

    row = create_ligand_library("hits", "amdockvs.structures")
    project = tmp_path / "other" / "project.db"
    from ms_flow.api import ProjectStore
    from amdockvs.project.storage import open_strata_storage
    store = ProjectStore.open_at(project, storage_mode="strata")
    open_strata_storage(store)
    store.dispose()
    monkeypatch.setattr(ui.LibraryDialog, "exec", lambda self: QDialog.Accepted)
    monkeypatch.setattr(ui.LibraryDialog, "chosen", lambda self: row.path)
    dialog = LigandImportDialog(runtime=SimpleNamespace(), defer=True)
    dialog._on_import_library()
    dialog.table.add_files([str(project)])
    path = str(Path(row.path) / "project.db")
    model = dialog.table.model()
    assert [model.index(0, c).data() for c in range(3)] == ["hits", "Library", LIBRARY_TYPES["amdockvs.structures"].title]
    assert model.index(1, 1).data() == "Project"
    assert dialog.table.library_paths() == [path] and dialog.table.project_paths() == [str(project)]
    form = dialog.library_form
    assert dialog.tabs.currentWidget() is form or dialog.tabs.isTabVisible(dialog.tabs.indexOf(form))
    assert form.ids.isHidden() and form.layers["include_original"].isHidden()
    assert form.mode.itemText(1).startswith("Use by reference")
    for name in ("include_original", "include_current", "include_preparations"):
        dialog.project_form.layers[name].setChecked(False)  # what the user did to a project row once
    calls = {}
    submit, _ = dialog.workflow_submit()
    submit(SimpleNamespace(loader=SimpleNamespace(
        submit_project_ligands=lambda source, **options: calls.setdefault(source, options) and "job")))
    assert calls[path]["include_original"] and calls[path]["include_current"]
    assert calls[path]["include_fingerprints"] and calls[path]["include_sets"] and calls[path]["include_activities"]
    assert calls[str(project)]["include_sets"] is False
    dialog.close()


def test_the_library_form_brings_all_ligands_or_one_set_of_the_library(tmp_path):
    from ms_flow.api import ProjectStore

    from amdockvs.project.storage import open_strata_storage
    from amdockvs.project.strata_store import MoleculeSetStore, StrataMoleculeStore
    from amdockvs.ui.tools.importing.ligand_forms import ProjectLigandSelectionForm

    row = create_ligand_library("hits", "amdockvs.structures")
    path = str(Path(row.path) / "project.db")
    store = ProjectStore.open_at(path, storage_mode="strata")
    open_strata_storage(store)
    ids = StrataMoleculeStore(store).append([{"name": "x", "format": "smi", "record": b"CC"}])
    set_id = MoleculeSetStore(store).create("best", ids)
    store.dispose()
    form = ProjectLigandSelectionForm(library=True)
    form.set_projects([path])
    assert [form.from_set.itemText(i) for i in range(form.from_set.count())] == ["All ligands", "Set best (1)"]
    assert "from_set" not in form.options()[path]
    form.from_set.setCurrentIndex(1)
    assert form.options()[path]["from_set"] == set_id


def test_the_manager_edits_a_library_in_the_library_editor(monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    hits = create_ligand_library("hits", "amdockvs.structures")
    create_ligand_library("models", "amdockvs.qsar_models")
    manager = ui.LibrariesManager(None)
    assert _wait(lambda: manager.libraries.items.rowCount() == 2)
    assert manager.libraries.edit_button.isVisibleTo(manager) and manager.libraries.delete_button.isVisibleTo(manager)
    opened = []
    monkeypatch.setattr(ui.QDialog, "exec", lambda self: opened.append(self) or QDialog.Rejected)
    manager.libraries.edit_requested.emit(hits.path)
    editor, = opened
    assert isinstance(editor.editor.contents, ui.LibraryContents) and editor.editor.contents.path == Path(hits.path)

    told = []
    monkeypatch.setattr(QMessageBox, "information", lambda *args: told.append(args[2]))
    manager.libraries.edit_requested.emit(str(library_home() / "models"))
    assert len(opened) == 1 and "cannot be edited" in told[0]
