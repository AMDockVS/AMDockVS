"""Ligand preparations live in their own container: the PDBQT bytes are a column there, not a payload."""
from ms_flow.core.database import ProjectStore


def test_prep_bytes_live_in_the_container_and_travel_as_places(tmp_path):
    from amdockvs.core.payloads import placed_column, read_placed
    from amdockvs.project.strata_store import LigandPrepStore

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        store = LigandPrepStore(db)
        store.upsert([{"molecule_id": 1, "family": "ad4", "pdbqt": "REMARK one\n"},
                      {"molecule_id": 2, "family": "ad4", "pdbqt": None, "error": "boom"},
                      {"molecule_id": 3, "family": "ad4", "pdbqt": b"REMARK three\n"}])
        with db.engine.connect() as conn:
            assert conn.exec_driver_sql("SELECT count(*) FROM ms_payloads").scalar() == 0
        assert [(r["molecule_id"], r["prepared"], r["error"]) for r in store.list()] == [
            (1, True, None), (2, False, "boom"), (3, True, None)]
        assert store.pdbqt([1, 2, 3]) == {1: b"REMARK one\n", 3: b"REMARK three\n"}

        # A worker on another disk: the container travels, the place says where the bytes are.
        items = [{"id": i, "ligand": placed_column(p, "ad4_pdbqt")} for i, p in store.places([1, 3]).items()]
        assert {item["id"]: item["ligand"] for item in read_placed(items, "ligand")} == {
            1: b"REMARK one\n", 3: b"REMARK three\n"}

        assert store.clear([1, 2]) == 2  # a forced preparation: status and bytes go
        assert [r["molecule_id"] for r in store.list()] == [3] and store.pdbqt([1]) == {}
        store.delete([3])
        assert store.list() == []
    finally:
        db.dispose()
