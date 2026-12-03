import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, "//src")


def test_molecule_state_metadata_reports_2d_molecule_without_explicit_hydrogens():
    pytest.importorskip("rdkit")

    from rdkit import Chem

    from amdockvs.chemistry.state import mol_has_3d, mol_has_explicit_hs, molecule_state_metadata

    mol = Chem.MolFromSmiles("CCO")
    assert mol is not None

    assert mol_has_3d(mol) is False
    assert mol_has_explicit_hs(mol) is False
    assert molecule_state_metadata(mol) == {
        "state": {
            "has_3d": False,
            "has_hs": False,
            "conformer_count": 0,
        }
    }


def test_molecule_state_metadata_reports_3d_molecule_with_explicit_hydrogens():
    pytest.importorskip("rdkit")

    from rdkit import Chem
    from rdkit.Chem import AllChem

    from amdockvs.chemistry.state import mol_has_3d, mol_has_explicit_hs, molecule_state_metadata

    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert mol is not None
    assert AllChem.EmbedMolecule(mol, randomSeed=0xF00D) == 0

    assert mol_has_3d(mol) is True
    assert mol_has_explicit_hs(mol) is True

    state = molecule_state_metadata(mol)
    assert state["state"]["has_3d"] is True
    assert state["state"]["has_hs"] is True
    assert state["state"]["conformer_count"] == 1


def _prepared_ligand(tmp_path):
    """A project with one ligand that is prepared for docking, and the payload its prep holds."""
    from ms_flow.core.database import ProjectStore
    from strata_seed import strata_add

    from amdockvs.core.payloads import payload_store, structure_payload
    from amdockvs.core.constants import SERIES_MOLECULES
    from amdockvs.models import LigandPrep, MoleculeRecord

    store = ProjectStore.open_at(tmp_path / "project.db")
    payloads = payload_store(store)
    with store.get_session() as session:
        current, prepared = payloads.put(session, [
            structure_payload("built\n$$$$\n", ".sdf", SERIES_MOLECULES),
            structure_payload("REMARK prepared\n", ".pdbqt", SERIES_MOLECULES),
        ])
        session.commit()
    # As an import leaves it: the structure it came with, and the one it docks from now.
    ligand = strata_add(store, MoleculeRecord(
        name="lig", molecule_type="small_molecule", is_ligand=True, has_3d=True,
        stored_payload_id=current, current_payload_id=current,
    ))
    strata_add(store, LigandPrep(molecule_id=int(ligand.id), family="ad4", payload_id=prepared))
    return store, int(ligand.id), int(prepared)


def _ligand_batches(store, **params):
    """Drive the real feed: what it hands out is what a chunk rewrites."""
    from amdockvs.chemistry.jobs import ligand_chemistry_job

    return list(ligand_chemistry_job.build_chunks(
        {"operation": "generate_3d", "params": {"random_seed": 7}, **params},
        config={"project_db": store},
    ))


def test_building_a_ligand_again_invalidates_its_docking_preparation(tmp_path):
    """RR-06: nothing records which geometry a preparation was made from, so pointing a ligand
    at a new conformer left its old preparation standing and docking reported itself ready --
    it would have docked a structure the ligand no longer has."""
    pytest.importorskip("rdkit")
    from ms_flow.core.database import ProjectStore

    from amdockvs.project.strata_store import LigandPrepStore, StrataMoleculeStore

    store, ligand_id, _prepared_payload = _prepared_ligand(tmp_path)
    try:
        assert LigandPrepStore(store).list()

        batches = _ligand_batches(store)

        assert [int(row["id"]) for batch in batches for row in batch["rows"]] == [ligand_id]
        assert LigandPrepStore(store).list() == []
        # The ligand itself, and the structure it now docks from, are untouched.
        assert StrataMoleculeStore(store).get_record(ligand_id).current_payload_id is not None
    finally:
        ProjectStore.clear_cached_stores()


def test_a_scope_that_the_run_itself_changes_still_invalidates_its_ligands(tmp_path):
    """RR-06: the scope is a query over the fields the run rewrites. Asking it again once the
    run has ended asks about a library the run has changed -- `is_minimized=False` no longer
    holds the ligand it just minimized -- and invalidates nothing. The ids are taken on the way
    out instead, before a chunk touches any of them."""
    pytest.importorskip("rdkit")
    from ms_flow.core.database import ProjectStore
    from strata_seed import strata_update_molecule

    from amdockvs.chemistry.jobs import invalidate_ligand_preparations
    from amdockvs.project.strata_store import LigandPrepStore

    store, ligand_id, _prepared_payload = _prepared_ligand(tmp_path)
    try:
        batches = list(ligand_batches_for_unminimized(store))
        assert [int(row["id"]) for batch in batches for row in batch["rows"]] == [ligand_id]

        # The run minimizes it: the scope it was selected by no longer holds it.
        strata_update_molecule(store, ligand_id, is_minimized=True)
        assert [row["id"] for batch in ligand_batches_for_unminimized(store) for row in batch["rows"]] == []

        # Its preparation went on the way out, not from that emptied scope.
        assert LigandPrepStore(store).list() == []
        assert invalidate_ligand_preparations(store, [{"id": ligand_id}]) == 0
    finally:
        ProjectStore.clear_cached_stores()


def ligand_batches_for_unminimized(store):
    from amdockvs.chemistry.jobs import ligand_chemistry_job

    return list(ligand_chemistry_job.build_chunks(
        {"operation": "minimize", "params": {}, "ligand_filters": {"is_minimized": False}},
        config={"project_db": store},
    ))


def test_a_preparation_of_a_ligand_outside_the_run_is_left_alone(tmp_path):
    """Only the run's own scope: a set of one ligand does not invalidate the others."""
    pytest.importorskip("rdkit")
    from ms_flow.core.database import ProjectStore
    from strata_seed import strata_add

    from amdockvs.models import LigandPrep, MoleculeRecord
    from amdockvs.project.strata_store import LigandPrepStore, StrataMoleculeStore

    store, ligand_id, _payload = _prepared_ligand(tmp_path)
    try:
        stored_pid = StrataMoleculeStore(store).get_record(ligand_id).stored_payload_id
        other = strata_add(store, MoleculeRecord(
            name="other", molecule_type="small_molecule",
            is_ligand=True, has_3d=True, stored_payload_id=stored_pid,
        ))
        strata_add(store, LigandPrep(molecule_id=int(other.id), family="ad4", payload_id=None))
        other_id = int(other.id)

        _ligand_batches(store, ligand_filters={"id": ligand_id})

        assert [int(row["molecule_id"]) for row in LigandPrepStore(store).list()] == [other_id]
    finally:
        ProjectStore.clear_cached_stores()


def test_the_fast_fragment_and_hydrogen_checks_answer_as_before():
    from rdkit import Chem

    from amdockvs.chemistry.state import mol_has_explicit_hs
    from amdockvs.molecules.fragments import single_ligand_component

    cases = {"CCO": True, "CCO.[Na+]": False, "[Na+]": False, "C[Hg]C": False, "O": False, "C": False, "CC": True,
             "c1ccccc1B(O)O": True}
    assert {s: single_ligand_component(Chem.MolFromSmiles(s)) for s in cases} == cases
    assert not mol_has_explicit_hs(Chem.MolFromSmiles("CCO"))
    assert mol_has_explicit_hs(Chem.AddHs(Chem.MolFromSmiles("CCO")))


def _docking_result(store, ligand_id: int) -> int:
    """One screening result for the ligand, as a finished run leaves it."""
    from amdockvs.docking.results.repository import docking_run_id
    from amdockvs.models.docking import DockingResult
    from amdockvs.project.strata_store import DockingResultStore

    run = docking_run_id(store, run_id="r1", engine="vina", run_kind="screening",
                         protocol={"hash": "ph1", "label": "Vina"})
    DockingResultStore(store).upsert([DockingResult.build_row(
        docking_run_id=run, receptor_molecule_id=999, ligand_molecule_id=ligand_id,
        pose_rank=1, score=-8.0)])
    return len(DockingResultStore(store).list())


def test_a_structural_change_discards_the_ligands_docking_results(tmp_path):
    """Protonating a ligand makes it another molecule: a pose of the old one is not a result of
    the new one, so it goes and the pair is docked again. Moving the atoms it already has (a new
    conformer, a minimisation) keeps them."""
    pytest.importorskip("rdkit")
    from ms_flow.core.database import ProjectStore

    from amdockvs.project.strata_store import DockingResultStore

    store, ligand_id, _prepared = _prepared_ligand(tmp_path)
    try:
        assert _docking_result(store, ligand_id) == 1
        handed = [int(row["id"]) for b in _ligand_batches(store, operation="minimize") for row in b["rows"]]
        assert handed == [ligand_id]  # it was in the batch, and kept its result anyway
        assert len(DockingResultStore(store).list()) == 1

        handed = [int(row["id"]) for b in _ligand_batches(store, operation=[["protonate", {"ph": 7.4}]])
                  for row in b["rows"]]
        assert handed == [ligand_id]
        assert DockingResultStore(store).list() == []
    finally:
        ProjectStore.clear_cached_stores()
