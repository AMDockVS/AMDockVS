"""Structures go in as Strata payloads and come back with their format across project reopens."""
import sqlite3

from ms_flow.core.database.project import ProjectStore

from amdockvs.core.payloads import molecule_payload_id, read_structure
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project.storage import configure_strata_storage
from payload_seed import seed_payload
from strata_seed import strata_add, strata_all_molecules


def test_a_molecule_reads_back_its_current_structure_and_format(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(store)
        stored = seed_payload(store, "CCO\n", "smi")
        current = seed_payload(store, "mol\n\n\nM  END\n$$$$\n", ".SDF")
        strata_add(
            store,
            MoleculeRecord(name="lig", stored_payload_id=stored, current_payload_id=current),
            MoleculeRecord(name="raw", stored_payload_id=stored),
        )
        rows = strata_all_molecules(store)
        assert [molecule_payload_id(r) for r in rows] == [current, stored]
        assert read_structure(store, current) == ("mol\n\n\nM  END\n$$$$\n", "sdf")
        assert read_structure(store, stored) == ("CCO\n", "smi")
    finally:
        ProjectStore.clear_cached_stores()


def test_strata_project_stores_structures_as_payloads_without_molecule_path_table(tmp_path, monkeypatch):
    from amdockvs.runtime import AMDockVSRuntime

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    runtime = AMDockVSRuntime()
    try:
        summary = runtime.create_project(name="strata-payloads", folder=tmp_path / "proj")
        db = runtime.workspace.project_db
        stored = seed_payload(db, "CCO\n", "smi")
        current = seed_payload(db, "mol\n\n\nM  END\n$$$$\n", ".SDF")
        strata_add(db, MoleculeRecord(name="lig", stored_payload_id=stored, current_payload_id=current))
        db_path = db.db_path
        runtime.close_project()

        with sqlite3.connect(db_path) as conn:
            tables = {row[0] for row in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        assert "amd_molecules" not in tables
        assert "stored_path" not in MoleculeRecord.model_fields
        assert "current_path" not in MoleculeRecord.model_fields

        runtime.open_project(summary.id)
        reopened = runtime.workspace.project_db
        rows = strata_all_molecules(reopened)
        assert len(rows) == 1
        assert molecule_payload_id(rows[0]) == current
        assert read_structure(reopened, current) == ("mol\n\n\nM  END\n$$$$\n", "sdf")
        assert read_structure(reopened, stored) == ("CCO\n", "smi")
    finally:
        runtime.shutdown()
