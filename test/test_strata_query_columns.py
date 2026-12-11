"""Whole-library molecule reads over a large state."""
from ms_flow.core.database import ProjectStore
from strata_seed import strata_add

from amdockvs.models.molecules import MoleculeRecord


def test_large_state_reads_match_in_memory(tmp_path, monkeypatch):
    """A whole-library read over a large state (looked up on disk) sees what the in-memory one does,
    and a count streams the molecules it scans once."""
    from amdockvs.project import strata_store
    from amdockvs.project.strata_query import strata_count

    store = ProjectStore.open_at(tmp_path / "project.db")
    try:
        ids = [m.id for m in strata_add(store, [MoleculeRecord(name=f"m{i}", smiles="C" * (i + 1)) for i in range(6)])]
        molecules = strata_store.StrataMoleculeStore(store)
        molecules.update([{"id": ids[1], "name": "renamed", "excluded": True}])
        molecules.delete([ids[2]])

        def read():
            table = molecules.table(columns=("id", "name", "excluded")).sort_by("id")
            return (table.select(["id", "name", "excluded"]).to_pylist(),
                    strata_count(store, "amd_molecules", filters={"excluded": False}),
                    strata_count(store, "amd_molecules"))

        in_memory = read()
        assert in_memory[1:] == (4, 5) and {"id": ids[1], "name": "renamed", "excluded": True} in in_memory[0]
        monkeypatch.setattr(strata_store, "STATE_IN_MEMORY_ROWS", 0)
        assert read() == in_memory
    finally:
        ProjectStore.clear_cached_stores()
