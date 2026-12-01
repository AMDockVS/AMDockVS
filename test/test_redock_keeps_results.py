"""A forced re-dock replaces a result only once it has another one for the same docking, and a result
that goes takes what was computed from it."""
from ms_flow.core.database.project import ProjectStore
from payload_seed import seed_payload
from strata_seed import strata_add

from amdockvs.core.constants import SERIES_POSES
from amdockvs.core.payloads import PAYLOAD_CACHE
from amdockvs.docking.results.repository import docking_run_id, supersede_results
from amdockvs.models.docking import DockingResult, InteractionsResult
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project.deletion import delete_docking_results
from amdockvs.project.strata_store import DockingResultStore, InteractionStore


def test_only_the_pairs_docked_again_lose_their_older_rows(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db")
    try:
        names = ["old_a", "old_b", "untouched", "redocking", "qvina", "protocol", "new"]
        pose = {name: seed_payload(store, f"{name}\n", "sdf", SERIES_POSES) for name in names}
        receptor_payload = seed_payload(store, "receptor\n", "pdb")
        label = {pid: name for name, pid in pose.items()}
        receptor = MoleculeRecord(name="rec", is_receptor=True)
        ligands = [MoleculeRecord(name=f"lig_{i}", is_ligand=True) for i in range(2)]
        strata_add(store, receptor, *ligands)
        again, untouched = ligands[0].id, ligands[1].id

        def result(ligand, run, name, *, engine="vina", kind="screening", protocol="h"):
            ran = docking_run_id(store, run_id=run, engine=engine, run_kind=kind, protocol={"hash": protocol})
            return DockingResult(receptor_molecule_id=receptor.id, ligand_molecule_id=ligand, docking_run_id=ran,
                                 pose_payload_id=pose[name])

        strata_add(
            store,
            [
                result(again, "old", "old_a"), result(again, "old", "old_b"),  # the two poses the new run replaces
                result(untouched, "old", "untouched"),  # a pair the new run did not get to
                result(again, "old", "redocking", kind="redocking"),  # another kind of run
                result(again, "old", "qvina", engine="qvina"),  # another engine
                result(again, "old", "protocol", protocol="other"),  # another protocol
                result(again, "new", "new"),
            ],
        )
        # every result has a contact computed from its pose
        results = {int(row["id"]): label[row["pose_payload_id"]] for row in DockingResultStore(store).list()}
        strata_add(
            store,
            [
                InteractionsResult(receptor_payload_id=receptor_payload, pose_payload_id=pid, interaction_type="hydrophobic",
                                   residue="ALA1:A")
                for pid in pose.values()
            ],
        )
        # ...and files someone opened: the cached pose and the diagram drawn from it
        cache = tmp_path / PAYLOAD_CACHE
        cache.mkdir(parents=True)
        for pid in pose.values():
            for name in (f"{pid}.sdf", f"{pid}.sdf.rank1.diagram.json"):
                (cache / name).write_text("")
        cached = lambda: sorted({label[int(path.name.split(".")[0])] for path in cache.iterdir()})
        stored = lambda: sorted(label[pid] for pid in store.payloads.kinds(pose.values()))

        assert supersede_results(store, run_id="") == 0
        assert supersede_results(store, run_id="new") == 2
        left = sorted(label[row["pose_payload_id"]] for row in DockingResultStore(store).list())
        assert left == ["new", "protocol", "qvina", "redocking", "untouched"]
        assert supersede_results(store, run_id="new") == 0  # and once is enough

        def contacts():
            return sorted(label[row["pose_payload_id"]] for row in InteractionStore(store).list())

        # the contacts, the pose payload and the cached files of a dropped result went with it
        assert contacts() == left
        assert stored() == left and cached() == left
        by_hand = next(result_id for result_id, name in results.items() if name == "qvina")
        assert delete_docking_results(store, [by_hand]) == 1
        assert contacts() == stored() == cached() == [name for name in left if name != "qvina"]

        # a pose that is also a molecule's structure (a promoted hit) outlives its result
        strata_add(store, MoleculeRecord(name="hit", is_ligand=True, stored_payload_id=pose["protocol"]))
        doomed = [result_id for result_id, name in results.items() if name == "protocol"]
        assert delete_docking_results(store, doomed) == 1
        assert "protocol" in stored() and "protocol" in cached()
    finally:
        store.dispose()
