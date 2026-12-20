"""What the storage panel shows, and how the project's Strata containers stay healthy by themselves:
a fast check when it opens, and the blobs no row holds released once no job runs."""
from random import Random

import pytest

from ms_flow.core.database.project import ProjectStore
from payload_seed import seed_payload
from strata_seed import strata_add, strata_all_molecules, strata_update_molecule

from amdockvs.core.payloads import payload_store
from amdockvs.models.molecules import (
    MoleculeRecord,
    drop_deferred_indexes,
    ensure_molecule_indexes,
    molecule_indexes_ready,
)
from amdockvs.project.deletion import delete_molecules
from amdockvs.project.strata_store import BlobStore, ComplexStore, MoleculeModelStore, StrataMoleculeStore
from amdockvs.project.storage import (
    check_storage,
    compact_if_idle,
    compact_storage,
    configure_strata_storage,
    repair_if_idle,
    storage_stats,
)


def _project(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    configure_strata_storage(store)
    ensure_molecule_indexes(store)  # safe no-op in Strata-only mode
    mols = [MoleculeRecord(name=f"m{i}", is_ligand=True) for i in range(12)]
    strata_add(store, mols)
    # Complex references are what a molecule still keeps as payloads (the rest has its own containers).
    blobs = BlobStore(store).put([(Random(i).randbytes(300), "pdb", "default") for i in range(len(mols))])
    ComplexStore(store).upsert([  # one write, as an import makes; incompressible bytes
        {"receptor_molecule_id": m.id, "ligand_molecule_id": m.id, "reference_ligand_payload_id": blob}
        for m, blob in zip(mols, blobs)
    ])
    return store, mols


def _held_bytes(store, molecule_id):
    return [payload_store(store).get(row["reference_ligand_payload_id"])
            for row in ComplexStore(store).list() if row["ligand_molecule_id"] == molecule_id]


def test_compaction_waits_for_the_jobs_and_keeps_what_is_left_readable(tmp_path):
    store, mols = _project(tmp_path)
    try:
        delete_molecules(store, [m.id for idx, m in enumerate(mols, 1) if idx % 3])  # two thirds die
        orphan = seed_payload(store, "a job's blob, its row not written yet")
        assert compact_if_idle(store, busy=True) is None
        assert compact_if_idle(store, busy=False)["released"] == 1
        assert orphan not in payload_store(store).kinds([orphan])
        assert compact_if_idle(store, busy=False) is None  # nothing left to gain
        assert compact_storage(payload_store(store))["tables"] == ["blobs.default"]
        kept = strata_all_molecules(store)
        assert [row.name for row in kept] == ["m2", "m5", "m8", "m11"]
        assert [_held_bytes(store, row.id) for row in kept] == [[Random(i).randbytes(300)] for i in (2, 5, 8, 11)]
        assert storage_stats(payload_store(store), full=True).healthy
    finally:
        ProjectStore.clear_cached_stores()


def test_a_volume_that_is_mostly_alive_is_left_alone(tmp_path):
    store, mols = _project(tmp_path)
    try:
        delete_molecules(store, [mols[0].id])
        assert compact_if_idle(store, busy=False) is None
    finally:
        ProjectStore.clear_cached_stores()


def test_a_replaced_model_goes_once_the_jobs_end(tmp_path):
    store, mols = _project(tmp_path)
    try:
        models = MoleculeModelStore(store)
        built, rebuilt = models.upsert([  # two Builds: the second replaces the first
            {"molecule_id": mols[0].id, "structure": (text, "pdb"), "source": "protonated", "build": build}
            for build, text in enumerate(("built", "rebuilt"), 1)])
        assert compact_if_idle(store, busy=True) is None  # a running job's model has no row yet
        compact_if_idle(store, busy=False)
        assert check_storage(store)[0] == "info"
        assert [row["id"] for row in models.list(molecule_id=mols[0].id)] == [rebuilt]
        assert models.structure(rebuilt) == (b"rebuilt", "pdb") and models.structure(built) == (None, "")
    finally:
        ProjectStore.clear_cached_stores()


def test_storage_check_skips_reference_scan_for_a_library_without_payloads(tmp_path, monkeypatch):

    store = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(store)
        StrataMoleculeStore(store).append([{"name": "inline", "record": b"CCO", "format": "smiles"}])
        monkeypatch.setattr(
            StrataMoleculeStore, "iter_molecules", lambda *_a, **_kw: pytest.fail("inline library scanned"),
        )
        assert check_storage(store)[0] == "info"
    finally:
        store.dispose()


def test_the_check_reports_by_how_bad_it_is(tmp_path):
    store, _mols = _project(tmp_path)
    try:
        assert check_storage(store)[0] == "info"
        seed_payload(store, "nobody holds this")
        level, _, text = check_storage(store)
        assert level == "warning" and "1 unused" in text
        with pytest.raises(RuntimeError):  # a running job's fresh structure has no row yet
            repair_if_idle(store, busy=True)
        assert repair_if_idle(store, busy=False) == 1 and check_storage(store)[0] == "info"
    finally:
        ProjectStore.clear_cached_stores()


def test_storage_stats_count_the_files_and_the_leftovers(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(store)
        blobs = payload_store(store)
        assert storage_stats(blobs).size == 0

        ids = [seed_payload(store, "ATOM %d\n" % i, "pdb") for i in range(3)]
        stats = storage_stats(blobs)
        assert stats.files and stats.size > 0 and stats.unreferenced == 3 and stats.healthy
        assert "3 leftover" in stats.summary()

        assert blobs.release(ids[:2]) == 2  # no row holds them
        assert storage_stats(blobs).unreferenced == 1
        assert compact_storage(blobs)["tables"] == ["blobs.default"]
        assert blobs.get(ids[2]) == b"ATOM 2\n" and storage_stats(blobs, full=True).healthy
    finally:
        ProjectStore.clear_cached_stores()


def test_storage_upkeep_waits_for_active_jobs_without_sqlite_molecule_indexes(tmp_path):
    store, _mols = _project(tmp_path)
    try:
        # Strata-only projects have no SQLite amd_molecules table, so index helpers are no-ops
        # and upkeep is gated only by active jobs (busy=True).
        drop_deferred_indexes(store)
        assert molecule_indexes_ready(store) is True
        assert compact_if_idle(store, busy=True) is None
        with pytest.raises(RuntimeError):
            repair_if_idle(store, busy=True)
        ensure_molecule_indexes(store)
        assert repair_if_idle(store, busy=False) == 0
    finally:
        ProjectStore.clear_cached_stores()


def test_idle_upkeep_folds_tables_of_many_small_writes(tmp_path):
    store, mols = _project(tmp_path)
    try:
        for name in ("a", "b", "c") * 10:  # thirty single-row state writes, one live row
            strata_update_molecule(store, mols[0].id, name=name)
        assert compact_if_idle(store, busy=True) is None
        assert "molecule_state:core" in compact_if_idle(store, busy=False)["deltas"]
        assert StrataMoleculeStore(store).state.deltas("core") == 0
        assert compact_if_idle(store, busy=False) is None
        assert strata_all_molecules(store)[0].name == "c"
    finally:
        ProjectStore.clear_cached_stores()


def test_state_writes_only_the_groups_a_patch_touches(tmp_path):
    store, mols = _project(tmp_path)
    try:
        a, b = mols[0].id, mols[1].id
        strata_update_molecule(store, a, mw=180.5, pains_matches=["x"])
        strata_update_molecule(store, a, name="renamed")
        strata_update_molecule(store, b, extra_data={"k": 1})
        state = StrataMoleculeStore(store).state
        assert {g: len(state.presence(g)) for g in state.groups} == {"core": 1, "descriptors": 1, "pains": 1, "extras": 1,
                                                                       "properties": 0}  # untouched, so empty
        rows = {r["id"]: r for r in StrataMoleculeStore(store).iter_molecules(include_excluded=True)}
        assert rows[a]["name"] == "renamed" and rows[a]["mw"] == 180.5 and "x" in rows[a]["pains_matches_json"]
        assert rows[b]["name"] == "m1" and rows[b]["mw"] is None and '"k"' in rows[b]["extra_data_json"]
        StrataMoleculeStore(store).delete([b])
        assert StrataMoleculeStore(store).deleted([a, b]) == {b}
        assert [m.id for m in strata_all_molecules(store)][:2] == [a, mols[2].id]
    finally:
        ProjectStore.clear_cached_stores()


def test_rdkit2d_block_is_columns_cleared_and_deleted_with_the_molecule(tmp_path, caplog):
    from amdockvs.project.deletion import clear_derived
    from amdockvs.project.strata_store import RDKIT2D, DescriptorBlockStore

    store, mols = _project(tmp_path)
    try:
        a, b = mols[0].id, mols[1].id
        blocks = DescriptorBlockStore(store)
        blocks.upsert([{"molecule_id": a, "block": RDKIT2D, "values_json": {"MolWt": 46.07, "NotADescriptor": 1}},
                       {"molecule_id": b, "block": RDKIT2D, "values_json": '{"MolWt": 18.0}'}])
        assert [(r["molecule_id"], r["values_json"]) for r in blocks.list(molecule_ids=[a, b])] == [
            (a, {"MolWt": 46.07}), (b, {"MolWt": 18.0})]
        clear_derived(store, [a])
        delete_molecules(store, [b])
        assert DescriptorBlockStore(store).list() == [] and DescriptorBlockStore(store).table().num_rows == 0
        blocks.groups.set_protocol(RDKIT2D, {"rdkit": "2000.01.1"})
        blocks.upsert([{"molecule_id": a, "values_json": {"MolWt": 46.07}}])
        assert "RDKit" in caplog.text and blocks.table()["molecule_id"].to_pylist() == [a]
    finally:
        ProjectStore.clear_cached_stores()


def test_a_project_of_an_older_layout_is_refused_and_a_new_one_takes_the_current(tmp_path):
    from amdockvs.project.storage import open_strata_storage

    store = ProjectStore.open_at(tmp_path / "new" / "project.db", storage_mode="strata")
    old = ProjectStore.open_at(tmp_path / "old" / "project.db", storage_mode="strata")
    try:
        open_strata_storage(store)
        seed_payload(store, "kept")
        open_strata_storage(store)  # reopened: its layout is the current one
        (tmp_path / "old" / "data").mkdir()
        (tmp_path / "old" / "data" / "part.arrows").write_bytes(b"")  # data with no layout mark
        with pytest.raises(ValueError, match="re-import"):
            open_strata_storage(old)
    finally:
        ProjectStore.clear_cached_stores()
