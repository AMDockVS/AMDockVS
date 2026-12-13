"""Whole-library molecule reads over a large state."""
from ms_flow.core.database import ProjectStore
from strata_seed import strata_add

from amdockvs.models.molecules import MoleculeRecord


def test_batch_state_reads_match_scoped_reads(tmp_path):
    """Whole-library and by-id reads apply the same state, tombstones and role overrides."""
    from ms_flow.strata import set_role_overrides

    from amdockvs.project import strata_store
    from amdockvs.project.strata_query import strata_count

    store = ProjectStore.open_at(tmp_path / "project.db")
    try:
        ids = [m.id for m in strata_add(store, [MoleculeRecord(name=f"m{i}", smiles="C" * (i + 1)) for i in range(6)])]
        molecules = strata_store.StrataMoleculeStore(store)
        molecules.update([{"id": ids[1], "name": "renamed", "excluded": True}])
        molecules.delete([ids[2]])

        set_role_overrides(store, {ids[1]: 2})
        columns = ("id", "name", "excluded", "role_mask")
        scanned = molecules.table(columns=columns).sort_by("id").select(columns)
        scoped = molecules.table(columns=columns, ids=set(ids)).sort_by("id").select(columns)
        physical = set(molecules.table(columns=("entity_id",))["entity_id"].to_pylist())
        assert scanned.equals(scoped)
        assert scanned.equals(molecules.table(columns=columns, ids=physical).sort_by("id").select(columns))
        assert {"id": ids[1], "name": "renamed", "excluded": True, "role_mask": 2} in scanned.to_pylist()
        assert strata_count(store, "amd_molecules", filters={"excluded": False}) == 4
        assert strata_count(store, "amd_molecules") == 5
    finally:
        ProjectStore.clear_cached_stores()


def test_state_written_between_batches_is_visible(tmp_path):
    from amdockvs.project.strata_store import StrataMoleculeStore

    store = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(store, MoleculeRecord(name="first", smiles="C"))
        second = strata_add(store, MoleculeRecord(name="second", smiles="CC"))
        molecules = StrataMoleculeStore(store)
        batches = molecules._molecule_batches(columns=("name",), batch_shards=1, include_excluded=True)
        assert next(batches)["name"].to_pylist() == ["first"]
        molecules.update([{"id": second.id, "name": "updated"}])
        assert next(batches)["name"].to_pylist() == ["updated"]
    finally:
        ProjectStore.clear_cached_stores()
