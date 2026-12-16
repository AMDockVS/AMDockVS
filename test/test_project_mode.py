"""A project exposes its Strata collection when populated."""
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from amdockvs.runtime import AMDockVSRuntime


@pytest.fixture
def runtime(tmp_path):
    rt = AMDockVSRuntime()
    rt.create_project(name="derived", folder=tmp_path)
    yield rt
    rt.close_project()


def test_shard_table_is_the_only_source_of_truth():
    from ms_flow.core.data.catalog import TABLE

    assert TABLE == "ms_containers"  # ms_flow's unified Strata container catalog


def test_import_dialog_uses_one_loader_for_all_ligand_types(runtime, tmp_path):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.tools.importing import LigandImportDialog
    from amdockvs.core.vocab import MoleculeType

    app = QApplication.instance() or QApplication(["amdockvs-import-test"])
    library, protein = tmp_path / "lib.smi", tmp_path / "protein.pdb"
    library.write_text("CCO one\n")
    protein.write_text("ATOM\n")
    dialog = LigandImportDialog(runtime=runtime, defer=True)
    dialog.table.add_files([str(library), str(protein)])
    model = dialog.table.model()
    model.setData(model.index(1, 1), MoleculeType.PROTEIN)

    calls = []

    def load_ligands(paths, **kwargs):
        calls.append((paths, kwargs["molecule_kind"], kwargs["primary_context"]))
        return ["job"]

    submit, _ = dialog.workflow_submit()
    submit(SimpleNamespace(loader=SimpleNamespace(load_ligands=load_ligands)))
    assert calls == [([str(library)], MoleculeType.SMALL_MOLECULE, "general"),
                     ([str(protein)], MoleculeType.PROTEIN, "general")]
    dialog.close()
    app.processEvents()


def test_activities_only_come_with_the_reference_mark(runtime, tmp_path):
    """No file is an activity file until it is marked: its columns are offered unticked, and
    a marked file is sent with its reference context and activity policy."""
    pytest.importorskip("PySide6")
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.tools.importing import LigandImportDialog

    app = QApplication.instance() or QApplication(["amdockvs-import-test"])
    library, actives = tmp_path / "lib.smi", tmp_path / "actives.csv"
    library.write_text("CCO one\n")
    actives.write_text("smiles,IC50\nCCO,1.5\nCCN,20\n")
    dialog = LigandImportDialog(runtime=runtime, defer=True)
    dialog.table.add_files([str(library), str(actives)])
    index = dialog.tabs.indexOf(dialog.activity_form)
    assert not dialog.tabs.isTabEnabled(index)

    model = dialog.table.model()
    model.setData(model.index(1, 4), Qt.Checked, Qt.CheckStateRole)  # actives.csv: As Reference
    assert dialog.tabs.isTabEnabled(index) and dialog.tabs.currentWidget() is dialog.activity_form
    chips = dialog.activity_form._chips
    assert chips and not any(chip.isChecked() for chip in chips.values())
    dialog.activity_form.activity_property.setText("IC50")

    calls: list[tuple] = []

    def load_ligands(paths, **kwargs):
        calls.append((kwargs["primary_context"], "activity_property" in (kwargs["prefilter"] or {})))
        return ["job"]

    submit, _name = dialog.workflow_submit()
    submit(SimpleNamespace(loader=SimpleNamespace(load_ligands=load_ligands)))
    assert calls == [("general", False), ("reference", True)]
    dialog.close()
    app.processEvents()


def test_project_is_queued_and_uses_dialog_filters(runtime, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QApplication, QFileDialog

    from amdockvs.ui.tools.importing import LigandImportDialog

    app = QApplication.instance() or QApplication(["amdockvs-project-import-test"])
    dialog = LigandImportDialog(runtime=runtime)
    project = tmp_path / "origin" / "project.db"
    calls = []
    monkeypatch.setattr(QFileDialog, "getOpenFileNames", lambda *_args: ([str(project)], ""))
    monkeypatch.setattr(type(runtime.loader), "submit_project_ligands", lambda *args, **kw: calls.append(kw))
    dialog._on_import_project()
    assert calls == []
    assert dialog.table.project_paths() == [str(project)]
    assert dialog.tabs.indexOf(dialog.project_form) == 0
    assert dialog.tabs.currentWidget() is dialog.project_form
    dialog.project_form.mode.setCurrentIndex(1)
    dialog.project_form.ids.setText("3, 20-40")
    dialog.project_form.layers["include_preparations"].setChecked(False)
    dialog.filters_form.include_smarts.setText("[O]")
    submit, _ = dialog.workflow_submit()
    submit(runtime)
    assert calls.pop()["prefilter"] is None
    dialog.project_form.apply_policy.setChecked(True)
    submit, _ = dialog.workflow_submit()
    assert submit(runtime) == []
    call, = calls
    assert call["mode"] == "reference"
    assert call["molecule_ids"] == [3] and call["molecule_ranges"] == [(20, 40)]
    assert call["prefilter"]["include_smarts"] == ["[O]"]
    assert not call["include_preparations"]
    dialog.close()
    app.processEvents()


def test_project_import_uses_the_regular_jobs_monitor(runtime, monkeypatch):
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.tools.importing import ligands

    app = QApplication.instance() or QApplication(["amdockvs-import-progress-test"])
    dialog = ligands.LigandImportDialog(runtime=runtime)
    dialog.table.add_files(["/origin/project.db"])
    followed = []
    monkeypatch.setattr(ligands, "land_on_view", lambda _window, _view, jobs: followed.extend(jobs))
    monkeypatch.setattr(ligands, "submit_import", lambda _dialog, _title, _runtime, _files, callback: callback(["job"]))
    dialog._do_import()
    assert followed == ["job"]
    assert dialog.result() == dialog.DialogCode.Accepted
    dialog.close()
    app.processEvents()


def test_project_import_dialog_submits_the_job(runtime, tmp_path):
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import QApplication, QDialog
    from ms_flow.api import ProjectStore

    from amdockvs.project.storage import open_strata_storage
    from amdockvs.project.strata_store import StrataMoleculeStore
    from amdockvs.ui.tools.importing import LigandImportDialog

    app = QApplication.instance() or QApplication(["amdockvs-project-job-test"])
    origin = ProjectStore.open_at(tmp_path / "source" / "project.db", storage_mode="strata")
    try:
        open_strata_storage(origin)
        StrataMoleculeStore(origin).append([{"name": "ethanol", "format": "smi", "record": b"CCO"}])
        dialog = LigandImportDialog(runtime=runtime)
        dialog.table.add_files([str(origin.db_path)])
        jobs = []
        dialog.jobs_submitted.connect(jobs.extend)
        loop = QEventLoop()
        dialog.finished.connect(loop.quit)
        timer = QTimer(dialog)
        timer.setSingleShot(True)
        timer.timeout.connect(loop.quit)
        timer.start(15000)
        dialog.show()
        dialog.import_button.click()
        loop.exec()
        assert dialog.result() == QDialog.Accepted
        job_id, = jobs
        assert runtime.wait_for_job(job_id).status == "completed"
        assert StrataMoleculeStore(runtime.workspace.project_db).count() == 1
        app.processEvents()
    finally:
        origin.dispose()


def test_reference_ligands_are_not_the_screening_library(runtime, tmp_path):
    """`usage_class` follows the context, so a reference import never inflates the library count."""
    from amdockvs.io.transformers.rows import _build_row
    from amdockvs.core.vocab import MoleculeUsageClass

    def row(context):
        return _build_row(
            source_file=tmp_path / "l.sdf", source_index=0, name="l",
            n_atoms=1, import_batch_id=None, stored=None, current=None,
            metadata={}, molecule_kind="small_molecule", primary_role="ligand",
            primary_context=context,
        )

    assert row("general")["usage_class"] == MoleculeUsageClass.GENERAL
    assert row("reference")["usage_class"] == MoleculeUsageClass.REFERENCE
