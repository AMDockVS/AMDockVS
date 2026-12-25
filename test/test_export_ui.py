import time
import zipfile
from types import SimpleNamespace

import pytest


def test_export_action_writes_the_selection_off_the_gui_thread(tmp_path, monkeypatch):
    from amdockvs import AMDockVSRuntime  # before PySide: pydantic must finish importing first

    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox, QWidget

    from amdockvs.ui.catalog.export import export_molecules
    from amdockvs.models.molecules import MoleculeRecord
    from strata_seed import seed_structure, strata_add, strata_all_molecules

    app = QApplication.instance() or QApplication(["amdockvs-export-ui-test"])
    monkeypatch.setenv("HOME", str(tmp_path))
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="export", folder=tmp_path / "export", description="")
        store = runtime.workspace.project_db
        rec, lig = strata_add(store, MoleculeRecord(name="rec"), MoleculeRecord(name="lig"))
        seed_structure(store, rec.id, "ATOM\n", "pdb", slot="stored")
        seed_structure(store, lig.id, "ROOT\n", "pdbqt")
        rows = strata_all_molecules(store)
        target = tmp_path / "out.zip"
        told = []
        monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), ""))
        monkeypatch.setattr(QMessageBox, "information", lambda parent, title, text: told.append(text))

        export_molecules(QWidget(), runtime, rows)
        deadline = time.monotonic() + 10
        while not told and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(0.01)

        assert told and "Exported 2" in told[0]
        with zipfile.ZipFile(target) as archive:
            assert sorted(archive.namelist()) == ["lig.pdbqt", "rec.pdb"]
    finally:
        runtime.shutdown()
