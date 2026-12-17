"""Run Docking pressed while the preparation is still running.

The run is submitted right away (so the monitor shows it waiting) and its feed resolves what is
prepared when it starts, instead of the panel freezing the ready receptors at submit time.
"""
from types import SimpleNamespace

from ms_flow.core.database.project import ProjectStore

from amdockvs.docking.jobs import count_pending_docking_pairs
from amdockvs.docking.planning import DockingProtocol, DockingRunRequest
from amdockvs.docking.submission import DockingSubmissionService
from amdockvs.models.docking import BindingSite, LigandPrep, ReceptorPrep
from amdockvs.models.molecules import MoleculeRecord

from payload_seed import seed_payload
from strata_seed import seed_structure, strata_add

N_LIGANDS = 4


def _counted(store):
    # No explicit box: each receptor docks in its own stored grid, as a real run does.
    return count_pending_docking_pairs(
        project_db=store,
        engine="vina",
        preparation_engine="ad4",
        ligand_set_id=None,
        receptor_set_id=None,
        ligand_filters=None,
        receptor_filters=None,
        protocol_metadata=None,
        skip_existing=True,
    )


def test_the_feed_picks_up_a_grid_stored_after_the_run_was_submitted(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db")
    receptor_payload = seed_payload(store, "REMARK receptor\n", "pdbqt")
    receptor = MoleculeRecord(name="rec", is_receptor=True, has_3d=True)
    ligands = [MoleculeRecord(name=f"lig_{index}", is_ligand=True) for index in range(N_LIGANDS)]
    strata_add(store, receptor, *ligands)
    for row in (receptor, *ligands):
        seed_structure(store, row.id, "REMARK mol\n", "pdbqt")
    strata_add(
        store,
        ReceptorPrep(receptor_molecule_id=receptor.id, rigid_payload_id=receptor_payload),
        *(LigandPrep(molecule_id=row.id, prepared=True) for row in ligands),
    )
    # Prepared, but its binding site is what the receptor preparation is still computing.
    assert _counted(store) == 0

    strata_add(store, BindingSite(molecule_id=receptor.id, name="site", is_active=True,
                                  center_x=0.0, center_y=0.0, center_z=0.0,
                                  size_x=20.0, size_y=20.0, size_z=20.0))
    assert _counted(store) == N_LIGANDS


def test_a_run_sent_during_the_preparation_does_not_require_readiness():
    calls = []
    runtime = SimpleNamespace(
        docking=SimpleNamespace(check_protocol=lambda **_kwargs: None,
                                run=lambda **kwargs: calls.append(kwargs) or f"job-{len(calls)}"),
        molecules=SimpleNamespace(filter=lambda scope, **_kwargs: scope),
        is_queue=lambda _name: False,
    )
    request = DockingRunRequest(run_kind="docking", ligand_scope=object(), receptor_scope=object(),
                               protocols=(DockingProtocol("vina", "Vina"),), wait_for_preparation=True)
    DockingSubmissionService(runtime).submit(request, receptor_ids=(1, 2))
    assert [call["check_required"] for call in calls] == [False]
