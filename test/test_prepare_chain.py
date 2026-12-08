"""One ligand preparation builds what the engine needs first: 3D and Hs for those that lack them."""
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from amdockvs.runtime import AMDockVSRuntime
from test_amdock_runtime import _make_smiles_file, _patch_fake_home, _wait_completed


def test_the_chain_excludes_what_it_cannot_build_and_prepares_the_rest():
    pytest.importorskip("ms_adtools")
    from amdockvs.docking.preparation.tasks import prepare_ligands_chain

    payload = {"entity_kind": "ligand", "engine": "ad4", "build": {"3d": True, "hs": True}, "rows": [
        {"id": 1, "has_3d": False, "has_hs": False, "structure": b"CCO", "structure_kind": "smi"},
        {"id": 2, "has_3d": False, "has_hs": False, "structure": b"not a molecule", "structure_kind": "smi"},
    ]}
    out = prepare_ligands_chain(payload)
    built = {row["id"]: row for row in out["molecules"]}
    assert built[1]["has_3d"] and built[1]["has_hs"]
    assert [row["id"] for row in out["molecule_failures"]] == [2]  # excluded, never prepared
    preps = {row["molecule_id"]: row for row in out["ligand_preps"]}
    assert set(preps) == {1} and preps[1]["error"] is None


def test_prepare_ligands_builds_3d_and_hs_in_the_same_job(tmp_path, monkeypatch):
    pytest.importorskip("ms_adtools")
    _patch_fake_home(monkeypatch, tmp_path)
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="chain", folder=tmp_path / "chain")
        ligands = tmp_path / "ligands.smi"
        _make_smiles_file(ligands, count=4)
        _wait_completed(runtime, runtime.loader.load_ligands([ligands], batch_size=4, executor_name="thread"))
        scope = runtime.molecules.select(role="ligand")
        assert not any(row.has_3d for row in runtime.molecules.stream(scope))

        from amdockvs.docking.api import MissingLigand3DError

        with pytest.raises(MissingLigand3DError):  # asked not to build: refused, as before
            runtime.docking.prepare_ligands(build_3d=False, executor_name="thread")
        _wait_completed(runtime, [runtime.docking.prepare_ligands(batch_size=4, executor_name="thread")])

        rows = list(runtime.molecules.stream(scope))
        assert rows and all(row.has_3d and row.has_hs and not row.excluded for row in rows)
        assert runtime.docking.check_required()["counts"]["ligands_missing"] == 0
    finally:
        runtime.close_project()
