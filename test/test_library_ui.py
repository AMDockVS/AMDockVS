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

from ms_flow.library import library_home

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

    def submit(library, *, molecule_ids, parts):
        calls.append((library, molecule_ids, parts))
        return "job"

    runtime = SimpleNamespace(loader=SimpleNamespace(submit_export_ligands=submit))

    def exec_(self):
        shown.append(self.everything())
        _pick(self, row.path)
        return QDialog.Accepted

    monkeypatch.setattr(ui.ExportDialog, "exec", exec_)
    ui.export_to_library(None, runtime, objects)
    assert shown == [expected is None]
    assert calls == [(row.path, expected, LIBRARY_TYPES["amdockvs.activities"].parts)]


def test_the_ligands_toolbar_exports_next_to_import():
    from amdockvs.ui.catalog.ligands import _ligand_table_config

    labels = [action.label for action in _ligand_table_config(runtime=None, window=lambda: None).toolbar_left]
    assert labels == ["Import…", "Export…"]


def test_a_library_is_added_to_the_import_list_as_a_project(monkeypatch):
    from amdockvs.ui.tools.importing.ligands import FileDropTable

    row = create_ligand_library("hits", "amdockvs.structures")
    monkeypatch.setattr(ui.LibraryDialog, "exec", lambda self: QDialog.Accepted)
    monkeypatch.setattr(ui.LibraryDialog, "chosen", lambda self: row.path)
    table = FileDropTable()
    path = ui.add_library_source(None, table)
    assert path == str(Path(row.path) / "project.db") and table.project_paths() == [path]
