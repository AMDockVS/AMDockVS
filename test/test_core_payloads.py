"""Molecule structures live in their own container (`StructureStore`) and come back with their
format across project reopens."""
import sqlite3

from amdockvs.chemistry.structures import molecule_structure, molecule_structures
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project.strata_store import StructureStore
from strata_seed import seed_structure, strata_add, strata_all_molecules

SDF = "mol\n\n\nM  END\n$$$$\n"


def test_structure_store_writes_reads_versions_and_deletes(tmp_path, monkeypatch):
    from amdockvs.runtime import AMDockVSRuntime

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="structures", folder=tmp_path / "proj")
        db = runtime.workspace.project_db
        lig, raw = strata_add(db, MoleculeRecord(name="lig"), MoleculeRecord(name="raw"))
        seed_structure(db, lig.id, "CCO\n", "smi", slot="stored")
        seed_structure(db, lig.id, SDF, "sdf")
        seed_structure(db, raw.id, "CCO\n", "smi", slot="stored")
        lig, raw = strata_all_molecules(db)
        assert (lig.has_stored, lig.has_current, raw.has_stored, raw.has_current) == (True, True, True, False)
        assert molecule_structure(db, lig) == (SDF.encode(), "sdf")
        assert molecule_structure(db, lig, original=True) == (b"CCO\n", "smi")
        assert molecule_structure(db, raw) == (b"CCO\n", "smi")
        assert molecule_structures(db, [lig, raw]) == {lig.id: (SDF.encode(), "sdf"), raw.id: (b"CCO\n", "smi")}

        store = StructureStore(db)
        before = store.versions([lig.id, raw.id])
        assert set(before) == {lig.id, raw.id}
        seed_structure(db, lig.id, SDF.replace("mol", "edited"), "sdf")
        after = store.versions([lig.id, raw.id])
        assert after[lig.id] != before[lig.id] and after[raw.id] == before[raw.id]

        store.delete([raw.id])
        assert raw.id not in store.read([raw.id]) and raw.id not in store.versions([raw.id])
    finally:
        runtime.shutdown()


def test_structures_survive_a_reopen_without_a_molecule_path_table(tmp_path, monkeypatch):
    from amdockvs.runtime import AMDockVSRuntime

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    runtime = AMDockVSRuntime()
    try:
        summary = runtime.create_project(name="strata-structures", folder=tmp_path / "proj")
        db = runtime.workspace.project_db
        lig = strata_add(db, MoleculeRecord(name="lig"))
        seed_structure(db, lig.id, "CCO\n", "smi", slot="stored")
        seed_structure(db, lig.id, SDF, "sdf")
        db_path = db.db_path
        runtime.close_project()

        with sqlite3.connect(db_path) as conn:
            tables = {row[0] for row in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        assert "amd_molecules" not in tables
        assert "stored_path" not in MoleculeRecord.model_fields
        assert "current_path" not in MoleculeRecord.model_fields

        runtime.open_project(summary.id)
        reopened = runtime.workspace.project_db
        (row,) = strata_all_molecules(reopened)
        assert molecule_structure(reopened, row) == (SDF.encode(), "sdf")
        assert molecule_structure(reopened, row, original=True) == (b"CCO\n", "smi")
    finally:
        runtime.shutdown()
