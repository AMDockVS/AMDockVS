"""Docking result stores: an old project gets the columns added since."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def test_an_old_project_gets_the_columns_added_since(tmp_path):
    """In Strata-only mode, `receptor_preps` is an Arrow DeltaCollection with `warnings` in its schema."""
    from amdockvs.project.strata_store import RECEPTOR_PREP_SCHEMA, ReceptorPrepStore
    from amdockvs.runtime import AMDockVSRuntime

    runtime = AMDockVSRuntime()
    runtime.create_project(name="digests", folder=tmp_path)
    try:
        db = runtime.workspace.project_db
        assert "warnings" in RECEPTOR_PREP_SCHEMA.names
        store = ReceptorPrepStore(db)
        assert "warnings" in store.table().schema.names
        store.upsert([{"receptor_molecule_id": 1, "family": "ad4", "warnings": "missing residue"}])
        [row] = store.list(receptor_molecule_id=1)
        assert row["warnings"] == "missing residue"
    finally:
        runtime.close_project()

