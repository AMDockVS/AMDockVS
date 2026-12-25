"""Top-N recovery: the best-scored ligands of a receptor, ranked over the results already stored.

The base of the off-target funnel (`selected_from_receptor_id`) and of bringing back only the
relevant poses from a host instead of every result. One ligand docked in two sites of the same
receptor is one candidate, ranked by its best pose.
"""
from __future__ import annotations

from ms_flow.core.database.project import ProjectStore

from amdockvs.docking.repository import top_ligands_spec
from amdockvs.docking.results.repository import docking_run_id
from amdockvs.models.docking import DockingResult
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project.strata_query import strata_ids
from amdockvs.project.strata_store import DockingResultStore

from strata_seed import strata_add

SCORES = {0: -9.0, 1: -8.0, 2: -7.0, 3: -6.0, 4: -5.0}  # ligand index -> its best score


def _project(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db")
    receptor = MoleculeRecord(name="rec", is_receptor=True)
    ligands = [MoleculeRecord(name=f"lig_{i}", is_ligand=True) for i in SCORES]
    strata_add(store, receptor, *ligands)
    run = docking_run_id(store, run_id="r1", engine="vina", run_kind="screening",
                         protocol={"hash": "ph1", "label": "Vina"})
    rows = [
        DockingResult.build_row(docking_run_id=run, receptor_molecule_id=receptor.id,
                                ligand_molecule_id=ligands[i].id, pose_rank=1, score=score)
        for i, score in SCORES.items()
    ]
    # The worst ligand also docked in a second site, with a better score than its first: ranking
    # by MIN(score) per ligand must promote it, and still count it once.
    rows.append(DockingResult.build_row(docking_run_id=run, receptor_molecule_id=receptor.id,
                                        ligand_molecule_id=ligands[4].id, pose_rank=1, score=-8.5))
    # A pose that is not the best of its output never ranks.
    rows.append(DockingResult.build_row(docking_run_id=run, receptor_molecule_id=receptor.id,
                                        ligand_molecule_id=ligands[3].id, pose_rank=2, score=-20.0))
    DockingResultStore(store).upsert(rows)
    return store, receptor.id, [row.id for row in ligands]


def _top(store, receptor_id, *, protocol_hash: str = "ph1", **kwargs) -> list[int]:
    spec = top_ligands_spec(receptor_id=receptor_id, engine="", protocol_hash=protocol_hash, **kwargs)
    return strata_ids(store, spec, key="ligand_molecule_id")


def test_the_top_n_ranks_each_ligand_by_its_best_pose(tmp_path):
    store, receptor_id, ligands = _project(tmp_path)

    assert _top(store, receptor_id, top_n=3) == [ligands[0], ligands[4], ligands[1]]
    assert _top(store, receptor_id, top_n=100) == [
        ligands[0], ligands[4], ligands[1], ligands[2], ligands[3]]  # one row per ligand
    # By threshold, with top_n as the ceiling.
    assert _top(store, receptor_id, top_n=100, max_score=-8.0) == [ligands[0], ligands[4], ligands[1]]
    assert _top(store, receptor_id, top_n=2, max_score=-8.0) == [ligands[0], ligands[4]]
    assert _top(store, receptor_id, top_n=3, protocol_hash="other") == []
    store.dispose()
