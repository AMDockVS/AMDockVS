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


def test_a_preparation_job_keeps_its_small_writes_apart_until_they_are_whole(tmp_path):
    from amdockvs.core.rows import encoded_ligand_preps
    from amdockvs.docking.preparation.jobs import PREP_UPSERT
    from amdockvs.project.storage import release_emptied_files
    from amdockvs.project.strata_store import LigandPrepStore

    def result(ids, text="job"):
        rows = [{"molecule_id": i, "family": "ad4", "pdbqt": f"{text} {i}\n"} for i in ids]
        return {"ligand_preps": encoded_ligand_preps(rows), "molecule_failures": []}

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        store, handler = LigandPrepStore(db), PREP_UPSERT({}, {"project_db": db})
        groups = store.groups
        handler.write([result(range(1, 5))])
        handler.write([result(range(5, 9))])
        assert groups._segment_files("ad4_pdbqt") and len(store.pdbqt(range(1, 9))) == 8  # read at once

        assert store.clear([1]) == 1  # while the job runs: a new structure, and a row of something else
        store.upsert([{"molecule_id": 2, "family": "ad4", "pdbqt": "by hand\n"}])
        handler.on_job_terminal("canceled")

        assert not groups._segment_files("ad4") and not groups._segment_files("ad4_pdbqt")
        assert store.pdbqt(range(1, 9)) == {2: b"by hand\n", **{i: f"job {i}\n".encode() for i in range(3, 9)}}
        assert [row["molecule_id"] for row in store.list()] == list(range(2, 9))

        def files():
            return {path for path in (tmp_path / "preparation").rglob("*.arrows")}

        before = files()
        assert release_emptied_files(db, busy=True) == 0 and files() == before
        assert release_emptied_files(db, busy=False) > 0 and files() < before
        assert store.pdbqt(range(1, 9)) == {2: b"by hand\n", **{i: f"job {i}\n".encode() for i in range(3, 9)}}
    finally:
        db.dispose()
