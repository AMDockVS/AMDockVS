"""Cascade row deletion: deleting a molecule also removes its docking results and complexes;
deleting a complex removes its results but keeps the molecules."""
from ms_flow.core.database.project import ProjectStore
from ms_flow.strata import orphans
from payload_seed import seed_payload
from strata_seed import seed_structure, strata_add, strata_all_molecules

from amdockvs.core.payloads import PAYLOAD_CACHE
from amdockvs.project.deletion import clear_derived, delete_complexes, delete_molecules
from amdockvs.project.strata_store import (
    ActivityStore,
    BindingSiteStore,
    ComplexStore,
    DockingResultStore,
    FingerprintStore,
    LigandPrepStore,
    MoleculeModelStore,
    StrataMoleculeStore,
    StructureStore,
)
from amdockvs.models import (
    ComplexRecord,
    DockingResultRecord,
    DockingRun,
    LigandPrep,
    FingerprintRecord,
    LigandActivity,
    MoleculeModel,
    MoleculeRecord,
)


def _seed(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db")
    strata_add(
        store,
        MoleculeRecord(id=1, name="rec", is_receptor=True),
        MoleculeRecord(id=2, name="lig", is_ligand=True),
        ComplexRecord(id=1, receptor_molecule_id=1, ligand_molecule_id=2, purpose="reference"),
        DockingRun(id=1, engine="vina"),
        *(
            DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=2, docking_run_id=1, pose_rank=rank)
            for rank in (1, 2)
        ),
    )
    return store


def _counts(db):
    return (
        len(strata_all_molecules(db)),
        len(ComplexStore(db).list()),
        len(DockingResultStore(db).list()),
    )


def test_delete_molecule_cascades_results_and_complexes(tmp_path):
    db = _seed(tmp_path)
    try:
        assert orphans(db, {"molecules": [1]}) == {   # the check sees what would dangle
            ("complexes", "ligand_molecule_id"): [2], ("docking_results", "ligand_molecule_id"): [2]}
        deleted = delete_molecules(db, [2])  # delete the ligand
        assert deleted == 1
        assert orphans(db, {"molecules": [1]}) == {}   # the declared relations left no dangling row
        mols, complexes, results = _counts(db)
        assert mols == 1            # only the receptor remains
        assert complexes == 0       # the pair referencing the ligand is gone
        assert results == 0         # both poses gone
    finally:
        ProjectStore.clear_cached_stores()


def test_delete_complex_keeps_molecules(tmp_path):
    db = _seed(tmp_path)
    try:
        deleted = delete_complexes(db, [1])
        assert deleted == 1
        mols, complexes, results = _counts(db)
        assert mols == 2            # molecules untouched
        assert complexes == 0
        assert results == 0         # the pair's docking results removed
    finally:
        ProjectStore.clear_cached_stores()


def test_delete_receptor_cleans_only_unshared_reference_ligands(tmp_path):
    db = _seed(tmp_path)
    try:
        strata_add(
            db,
            MoleculeRecord(id=3, name="another receptor", is_receptor=True),
            MoleculeRecord(id=4, name="exclusive reference", is_ligand=True, usage_class="reference"),
            MoleculeRecord(id=5, name="shared reference", is_ligand=True, usage_class="reference"),
            MoleculeRecord(id=6, name="promoted ligand", is_ligand=True),
            *(
                ComplexRecord(receptor_molecule_id=1, ligand_molecule_id=ligand_id, purpose="reference")
                for ligand_id in (4, 5, 6)
            ),
            ComplexRecord(receptor_molecule_id=3, ligand_molecule_id=5, purpose="reference"),
        )

        assert delete_molecules(db, [1]) == 1
        assert {m.id for m in strata_all_molecules(db)} == {2, 3, 5, 6}
        complexes = ComplexStore(db).list_records()
        assert [(c.receptor_molecule_id, c.ligand_molecule_id) for c in complexes] == [(3, 5)]

        assert delete_molecules(db, [3]) == 1
        assert {m.id for m in strata_all_molecules(db)} == {2, 6}
    finally:
        ProjectStore.clear_cached_stores()


def _project(tmp_path):
    """Three ligands with structures (`StructureStore`); 2 also owns a model, a preparation and a
    fingerprint and is the reference of a complex; a cached copy of every payload was opened once."""
    store = ProjectStore.open_at(tmp_path / "project.db")
    ids = {name: seed_payload(store, f"{name}\n", "sdf") for name in ("model", "pae", "frozen")}
    strata_add(
        store,
        MoleculeRecord(id=2, name="a", is_ligand=True),
        MoleculeRecord(id=3, name="b", is_ligand=True),
        MoleculeRecord(id=4, name="c", is_ligand=True),
        MoleculeModel(molecule_id=2, payload_id=ids["model"], data_payload_id=ids["pae"]),
        LigandPrep(molecule_id=2, prepared=True),
        FingerprintRecord(molecule_id=2, fp_type="morgan", fp_binary=b""),
        LigandActivity(molecule_id=2, activity_type="IC50", value=1.0),
        ComplexRecord(receptor_molecule_id=3, ligand_molecule_id=2, purpose="redocking",
                      reference_ligand_payload_id=ids["frozen"]),
    )
    for mid, slot, text in ((2, "stored", "a"), (2, "current", "a_edit"), (3, "stored", "b"), (4, "stored", "c")):
        seed_structure(store, mid, text, slot=slot)
    cache = tmp_path / PAYLOAD_CACHE
    cache.mkdir(parents=True)
    for pid in ids.values():
        (cache / f"{pid}.sdf").write_text("x")
    stored = lambda: {name for name, pid in ids.items() if pid in store.payloads.kinds(ids.values())}
    cached = lambda: {name for name, pid in ids.items() if (cache / f"{pid}.sdf").exists()}
    return store, stored, cached


def test_clear_derived_keeps_the_compound_and_its_structure(tmp_path):
    db, stored, cached = _project(tmp_path)
    try:
        clear_derived(db, [2])
        assert MoleculeModelStore(db).list() == []
        assert FingerprintStore(db).list() == []
        assert LigandPrepStore(db).list() == []
        assert len(ActivityStore(db).list()) == 1   # describes the compound: stays
        for kept in (stored(), cached()):
            assert not {"model", "pae"} & kept          # what was computed from it went
            assert "frozen" in kept
        assert set(StructureStore(db).read([2], "stored")) == set(StructureStore(db).read([2], "current")) == {2}
    finally:
        ProjectStore.clear_cached_stores()


def test_delete_molecule_releases_only_its_own_payloads(tmp_path):
    db, stored, cached = _project(tmp_path)
    try:
        assert delete_molecules(db, [2, 3]) == 2
        assert ActivityStore(db).list() == []
        assert ComplexStore(db).list() == []
        assert stored() == cached() == set()
        assert set(StructureStore(db).read([2, 3, 4])) == {4}
        delete_molecules(db, [4])
        assert StructureStore(db).read([4]) == {}
        assert db.payloads.check().clean
    finally:
        ProjectStore.clear_cached_stores()


def test_a_payload_a_result_still_holds_survives_the_molecule(tmp_path):
    db, stored, _ = _project(tmp_path)
    try:
        pose = seed_payload(db, "pose\n", "sdf")
        strata_add(
            db,
            DockingRun(id=1, engine="vina"),
            DockingResultRecord(receptor_molecule_id=4, ligand_molecule_id=4, docking_run_id=1, pose_payload_id=pose),
        )
        delete_molecules(db, [3])
        assert set(db.payloads.kinds([pose])) == {pose}   # the other molecule's result still shows it
    finally:
        ProjectStore.clear_cached_stores()


def test_deleting_a_ligand_row_takes_its_run_poses_only(tmp_path):
    from types import SimpleNamespace

    from amdockvs.docking.api import DockingAPI

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(
            db,
            DockingRun(id=1, run_id="r1", engine="vina", protocol_hash="h"),
            DockingRun(id=2, run_id="r2", engine="vina", protocol_hash="h"),
            *(
                DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=ligand, docking_run_id=run,
                                    pose_rank=rank)
                for ligand, run, rank in ((2, 1, 1), (2, 1, 2), (2, 2, 1), (3, 1, 1))
            ),
        )
        api = DockingAPI.__new__(DockingAPI)
        api.runtime = SimpleNamespace(_require_active_project=lambda: None,
                                      workspace=SimpleNamespace(project_db=db))
        assert api.delete_results([1], with_siblings=True) == 2
        left = {(r["ligand_molecule_id"], r["docking_run_id"]) for r in DockingResultStore(db).list()}
        assert left == {(2, 2), (3, 1)}
    finally:
        ProjectStore.clear_cached_stores()


def test_a_failed_cascade_leaves_the_project_unchanged(tmp_path, monkeypatch):
    db, stored, cached = _project(tmp_path)
    try:
        before = (
            {m.id for m in strata_all_molecules(db)},
            len(ComplexStore(db).list()), len(ActivityStore(db).list()),
            len(MoleculeModelStore(db).list()), len(LigandPrepStore(db).list()),
            stored(), cached(), StructureStore(db).read([2, 3, 4]),
        )
        files = {p for p in tmp_path.rglob("*") if p.is_file()}

        def boom(self, ids):
            raise RuntimeError("disk full")

        monkeypatch.setattr(StrataMoleculeStore, "delete", boom)   # the last step of the cascade
        try:
            delete_molecules(db, [2, 3])
        except RuntimeError:
            pass
        else:
            raise AssertionError("the injected failure did not reach the caller")
        monkeypatch.undo()

        after = (
            {m.id for m in strata_all_molecules(db)},
            len(ComplexStore(db).list()), len(ActivityStore(db).list()),
            len(MoleculeModelStore(db).list()), len(LigandPrepStore(db).list()),
            stored(), cached(), StructureStore(db).read([2, 3, 4]),
        )
        assert after == before
        assert {p for p in tmp_path.rglob("*") if p.is_file()} - files <= {
            # A grouped table's writer lock stays by design (ms_flow I1): no data.
            p for p in tmp_path.rglob("*")
            if p.suffix in {".db-wal", ".db-shm", ".lock"} or p.name.endswith(("-wal", "-shm"))
        }
        assert delete_molecules(db, [2, 3]) == 2   # and the same call still works afterwards
    finally:
        ProjectStore.clear_cached_stores()


def test_a_new_build_retires_the_previous_build_versions(tmp_path):
    """Original + latest Build stay; an earlier Build's versions go, and their payloads with Repair,
    unless a docking result still holds them."""
    from amdockvs.project.storage import repair_if_idle

    store = ProjectStore.open_at(tmp_path / "project.db")
    try:
        ids = {name: seed_payload(store, f"{name}\n", "sdf") for name in
               ("original", "fixed", "protonated", "conf1", "conf2", "docked")}
        strata_add(
            store,
            MoleculeRecord(id=1, name="rec", is_receptor=True),
            MoleculeModel(molecule_id=1, payload_id=ids["original"], source="imported"),
            MoleculeModel(molecule_id=1, payload_id=ids["fixed"], source="fixed"),
            MoleculeModel(molecule_id=1, payload_id=ids["protonated"], source="protonated"),
            MoleculeModel(molecule_id=1, payload_id=ids["docked"], source="minimized"),
            MoleculeModel(molecule_id=1, payload_id=ids["conf1"], source="etkdg", build=7),
            MoleculeModel(molecule_id=1, payload_id=ids["conf2"], source="etkdg", build=7),
            DockingRun(id=1, engine="vina"),
            DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=1, docking_run_id=1,
                                receptor_payload_id=ids["docked"]),
        )
        assert MoleculeModelStore(store).prune_superseded() == 3
        kept = {r["payload_id"] for r in MoleculeModelStore(store).list(molecule_id=1)}
        assert kept == {ids["original"], ids["conf1"], ids["conf2"]}
        assert MoleculeModelStore(store).prune_superseded() == 0
        repair_if_idle(store, busy=False)
        alive = set(store.payloads.kinds(ids.values()))
        assert alive == {ids["original"], ids["conf1"], ids["conf2"], ids["docked"]}
    finally:
        ProjectStore.clear_cached_stores()


def test_rows_left_pointing_to_a_deleted_site_are_found_and_repaired(tmp_path):
    """A pose docked in a site, or for a complex, goes with it; a complex keeps its pair when its
    activity goes. A row a deletion missed (written by older code) is what Check counts and
    Repair removes, as the parent's deletion would have."""
    from amdockvs.project.deletion import repair_row_orphans, row_orphans
    from amdockvs.project.storage import storage_stats

    db = _seed(tmp_path)
    try:
        aid = ActivityStore(db).insert([{"molecule_id": 2, "activity_type": "IC50", "value": 1.0}])[0]
        ComplexStore(db).upsert([{**ComplexStore(db).list()[0], "activity_id": aid}])
        site = BindingSiteStore(db).upsert([{"molecule_id": 1, "name": "gone"}])[0]
        DockingResultStore(db).upsert([DockingResultRecord.build_row(
            receptor_molecule_id=1, ligand_molecule_id=2, docking_run_id=1, pose_rank=3, binding_site_id=site)])
        BindingSiteStore(db).delete([site])  # its results left behind, as before the relation
        assert row_orphans(db) == {("docking_results", "binding_site_id"): [site]}
        assert storage_stats(db.payloads, project=db).rows == 1
        assert repair_row_orphans(db) == 1 and row_orphans(db) == {}
        assert sorted(r["pose_rank"] for r in DockingResultStore(db).list()) == [1, 2]

        ActivityStore(db).delete([aid])
        assert ComplexStore(db).list()[0]["activity_id"] is None and row_orphans(db) == {}
    finally:
        db.dispose()
