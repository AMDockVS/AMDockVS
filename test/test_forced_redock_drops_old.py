"""A forced re-dock drops its pairs' older results when it starts, and Docked speaks of the selection."""
from ms_flow.core.database.project import ProjectStore

from amdockvs.docking.repository import molecule_scope_spec
from amdockvs.docking.results.repository import drop_redocked_pairs
from amdockvs.docking.results.tables import receptor_progress
from amdockvs.models import DockingResultRecord, DockingRun, MoleculeRecord
from amdockvs.project.strata_store import DockingResultStore
from amdockvs.screening.campaign import plan_targets
from strata_seed import strata_add


def test_a_forced_redock_drops_the_older_results_of_its_pairs_only(tmp_path):
    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(
            db,
            MoleculeRecord(id=1, name="rec", is_receptor=True),
            *(MoleculeRecord(id=i, name=f"l{i}", is_ligand=True) for i in (2, 3, 4)),
            DockingRun(id=1, run_id="old", engine="vina", run_kind="screening", protocol_hash="h"),
            DockingRun(id=2, run_id="new", engine="vina", run_kind="screening", protocol_hash="h"),
            DockingRun(id=3, run_id="other", engine="vina", run_kind="screening", protocol_hash="x"),
            *(DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=i, docking_run_id=1, pose_rank=1, score=-7.0)
              for i in (2, 3, 4)),
            DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=2, docking_run_id=2, pose_rank=1, score=-7.2),
            DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=3, docking_run_id=3, pose_rank=1, score=-6.8),
        )
        # Skipping ligands 2 and 3: both were docked before, and the run has 2 of 3 as its selection.
        plan_targets(db, docking_run_id=2, receptors=[{"receptor_id": 1, "ligands_done": 2}],
                     ligands_total=2, engine="vina")
        assert receptor_progress(db, [1], "h")[1]["ligands"] == 2
        assert receptor_progress(db, [1], "h")[1]["progress"] == 3  # the 2 skipped + the 1 it recorded

        # Ligands 2 and 3 are re-docked; 4 is outside the selection, run 3 is another program.
        scope = molecule_scope_spec(entity_kind="ligand", engine="ad4", extra_filters={"id__in": [2, 3]}, order=())
        assert drop_redocked_pairs(db, docking_run_id=2, receptor_ids=[1], ligand_scope=scope,
                                   engine="vina", protocol_hash="h") == 2
        left = {(int(r["docking_run_id"]), int(r["ligand_molecule_id"])) for r in DockingResultStore(db).list()}
        assert left == {(1, 4), (2, 2), (3, 3)}

        # Forced: nothing of its pairs is left to count, so Docked is what this run has recorded.
        plan_targets(db, docking_run_id=2, receptors=[{"receptor_id": 1, "ligands_done": 0}],
                     ligands_total=2, engine="vina")
        assert receptor_progress(db, [1], "h")[1]["progress"] == 1
    finally:
        db.dispose()


def test_legacy_failed_pairs_do_not_count_or_get_skipped(tmp_path):
    from amdockvs.docking.repository import docked_ligands_spec
    from amdockvs.docking.results.repository import count_docked_pairs, existing_result_pairs, list_results
    from amdockvs.molecules.scope_ids import relation_ids

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(
            db,
            DockingRun(id=1, run_id="run", engine="unidock", run_kind="screening", protocol_hash="h"),
            DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=2, docking_run_id=1,
                                pose_rank=1, error="CUDA error"),
            DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=3, docking_run_id=1,
                                pose_rank=1, score=-7.0),
        )
        plan_targets(db, docking_run_id=1, receptors=[{"receptor_id": 1, "ligands_done": 0}],
                     ligands_total=2, engine="unidock")
        assert receptor_progress(db, [1], "h")[1]["progress"] == 1
        assert relation_ids(db, docked_ligands_spec(receptor_id=1, engine="unidock")).ids().tolist() == [3]
        assert existing_result_pairs(db, engine="unidock") == {(1, 3, "")}
        assert count_docked_pairs(db, engine="unidock") == 1
        assert [hit.ligand_id for hit in list_results(db)] == [3]
    finally:
        db.dispose()
