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


def _add_shard(runtime, tmp_path):
    from ms_flow.core.database.project_models import CatalogFile

    with runtime.workspace.project_db.get_session() as session:
        session.add(
            CatalogFile(
                path=str(tmp_path / "shard_00000.smi"),
                n_shards=1,
                n_records=10,
                n_active=10,
            )
        )
        session.commit()


def test_mode_follows_the_data(runtime, tmp_path):
    assert not runtime.has_shards()
    _add_shard(runtime, tmp_path)
    assert runtime.has_shards()


def test_mode_is_not_stored_anywhere(runtime, tmp_path):
    """It survives a reopen because there is nothing to persist — the shards are the state."""
    summary_id = runtime.get_active_project().id
    _add_shard(runtime, tmp_path)
    runtime.close_project()
    runtime.open_project(summary_id)
    assert runtime.has_shards()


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
