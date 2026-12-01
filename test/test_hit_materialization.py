"""Hit materialization applies threshold AND cap, whichever binds first.

A gate that lets everything through with `cap=10` materializes exactly 10 rows, and a
`light` ingest leaves rows with SMILES and pose but no descriptors.
"""
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from amdockvs.core.constants import SERIES_POSES
from amdockvs.core.payloads import payload_store, read_structure, structure_payload
from amdockvs.docking.results.repository import docking_run_id
from amdockvs.models import ImportBatch, MoleculeRecord
from amdockvs.project.strata_store import (
    DockingResultStore,
    MoleculeModelStore,
    MoleculeRepresentationStore,
)
from amdockvs.runtime import AMDockVSRuntime
from amdockvs.screening.materialize import HitGate, ingest_hits
from strata_seed import strata_add, strata_all_molecules


@pytest.fixture
def project(tmp_path):
    rt = AMDockVSRuntime()
    rt.create_project(name="hits", folder=tmp_path)
    assert docking_run_id(rt.workspace.project_db, run_id="run-1", engine="vina", run_kind="screening",
                          protocol={}) == 1  # the run every `hit_rows` row points to
    strata_add(rt.workspace.project_db, ImportBatch(id=1, source="/data/library.smi", quick_hash="x"))
    yield rt
    rt.close_project()


def hit_rows(count, *, score=-9.0, receptor_id=1):
    return [
        {
            "name": f"hit_{index}",
            "smiles": "CCO",
            "import_batch_id": 1,
            "source_index": index,
            "docking_run_id": 1,
            "score": score,
            "score_type": "vina_score",
            "pose": structure_payload(f"pose {index}\n", "pdbqt", SERIES_POSES),
            "pose_rank": 1,
            "receptor_molecule_id": receptor_id,
            # Only a `full` payload keeps these.
            "logp": 1.23,
            "heavy_atom_count": 3,
            "models": [structure_payload(f"model {index}\n", "sdf")],
        }
        for index in range(count)
    ]


def test_cap_binds_before_a_permissive_threshold(project):
    """The plan's check: predicate passes everything, cap=10 → exactly 10 rows."""
    gate = HitGate(cap=10)
    project_db = project.workspace.project_db
    ingest_hits(project_db, hit_rows(40), gate=gate)
    ingest_hits(project_db, hit_rows(40), gate=gate)  # incremental: the count carries over
    assert len(strata_all_molecules(project_db)) == 10
    assert len(DockingResultStore(project_db).list()) == 10
    assert gate.full


def test_threshold_binds_before_the_cap(project):
    gate = HitGate(cap=100, threshold=-8.5)
    kept = ingest_hits(project.workspace.project_db, hit_rows(3, score=-9.0) + hit_rows(5, score=-7.0), gate=gate)
    assert len(kept) == 3


def test_light_payload_keeps_smiles_and_pose_but_no_descriptors(project):
    project_db = project.workspace.project_db
    ingest_hits(project_db, hit_rows(1), gate=HitGate(cap=5))
    [molecule] = strata_all_molecules(project_db)
    [result] = [DockingResultStore.to_record(r) for r in DockingResultStore(project_db).list()]
    [smiles_repr] = MoleculeRepresentationStore(project_db).list(
        molecule_id=molecule.id, repr_type="smiles_isomeric"
    )
    assert smiles_repr["value"] == "CCO"
    assert molecule.logp is None and molecule.heavy_atom_count is None
    assert not MoleculeModelStore(project_db).list()
    # The pose is the hit's only 3D: one payload, held by the molecule and by its result.
    assert molecule.current_payload_id is None and molecule.stored_payload_id == result.pose_payload_id
    assert read_structure(project_db, result.pose_payload_id) == ("pose 0\n", "pdbqt")
    assert result.score == -9.0
    assert result.ligand_molecule_id == molecule.id


def test_full_payload_brings_descriptors_and_conformers(project):
    project_db = project.workspace.project_db
    ingest_hits(project_db, hit_rows(1), gate=HitGate(cap=5), payload="full")
    [molecule] = strata_all_molecules(project_db)
    assert molecule.logp == 1.23 and molecule.heavy_atom_count == 3
    (model,) = [MoleculeModelStore.to_record(r) for r in MoleculeModelStore(project_db).list()]
    assert read_structure(project_db, model.payload_id) == ("model 0\n", "sdf")


def test_a_cap_is_not_optional():
    with pytest.raises(ValueError):
        HitGate(cap=0)


def test_off_target_results_reuse_the_reference_hit_molecule(project):
    project_db = project.workspace.project_db
    receptors = [
        MoleculeRecord(name=name, molecule_type="protein", is_receptor=True)
        for name in ("reference", "off-target")
    ]
    strata_add(project_db, receptors)
    receptor_ids = [int(row.id) for row in receptors]
    reference = hit_rows(1, receptor_id=receptor_ids[0])
    off_target = hit_rows(1, receptor_id=receptor_ids[1])
    ingest_hits(project_db, reference, gate=HitGate(cap=1), reuse_existing=True)
    ingest_hits(project_db, off_target, gate=HitGate(cap=1), reuse_existing=True)
    ingest_hits(project_db, off_target, gate=HitGate(cap=1), reuse_existing=True)  # retry is idempotent

    molecules = [m for m in strata_all_molecules(project_db) if m.is_ligand]
    results = sorted(
        (DockingResultStore.to_record(r) for r in DockingResultStore(project_db).list()),
        key=lambda row: row.receptor_molecule_id,
    )
    assert len(molecules) == 1
    assert [row.receptor_molecule_id for row in results] == receptor_ids
    assert {row.ligand_molecule_id for row in results} == {molecules[0].id}
    # The retry wrote the off-target pose again: the one it replaced is released, and the
    # reference pose stays as the molecule's structure.
    report = payload_store(project_db).check()
    assert report.ok and report.unreferenced == []
    assert molecules[0].stored_payload_id == results[0].pose_payload_id
    assert results[1].pose_payload_id != results[0].pose_payload_id
