"""Export to a library from the Ligands table; add a library as an Import source."""
import os
from pathlib import Path
from types import SimpleNamespace

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from amdockvs.runtime import AMDockVSRuntime  # noqa: F401  (pydantic before PySide6)

pytest.importorskip("PySide6")
from PySide6.QtWidgets import QApplication, QDialog, QInputDialog, QMessageBox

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


def test_export_sends_the_selected_ligands_and_says_what_was_new(monkeypatch):
    row = create_ligand_library("hits", "amdockvs.activities")
    calls, said = [], []

    def export(library, *, molecule_ids):
        calls.append((library, molecule_ids))
        return {"imported": 2, "duplicate": 1}

    runtime = SimpleNamespace(loader=SimpleNamespace(export_ligands=export))
    monkeypatch.setattr(ui.LibraryDialog, "exec", lambda self: QDialog.Accepted)
    monkeypatch.setattr(ui.LibraryDialog, "chosen", lambda self: row.path)
    monkeypatch.setattr(QMessageBox, "information", lambda *a: said.append(a[2]))
    ui.export_to_library(None, runtime, [SimpleNamespace(id=4), SimpleNamespace(id=7)])
    assert _wait(lambda: said)
    assert calls == [(row.path, [4, 7])]
    assert "2 new" in said[0] and "1 already there" in said[0]


def test_a_library_is_added_to_the_import_list_as_a_project(monkeypatch):
    from amdockvs.ui.tools.importing.ligands import FileDropTable

    row = create_ligand_library("hits", "amdockvs.structures")
    monkeypatch.setattr(ui.LibraryDialog, "exec", lambda self: QDialog.Accepted)
    monkeypatch.setattr(ui.LibraryDialog, "chosen", lambda self: row.path)
    table = FileDropTable()
    path = ui.add_library_source(None, table)
    assert path == str(Path(row.path) / "project.db") and table.project_paths() == [path]
