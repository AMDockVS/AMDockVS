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
    from ms_flow.strata import unpack_table
    from amdockvs.docking.preparation.tasks import prepare_ligands_chain

    payload = {"entity_kind": "ligand", "engine": "ad4", "build": {"3d": True, "hs": True}, "rows": [
        {"id": 1, "has_3d": False, "has_hs": False, "structure": b"CCO", "structure_kind": "smi"},
        {"id": 2, "has_3d": False, "has_hs": False, "structure": b"not a molecule", "structure_kind": "smi"},
    ]}
    out = prepare_ligands_chain(payload)
    built = {row["id"]: row for part in out["molecules"] for row in unpack_table(part).to_pylist()}
    assert built[1]["has_3d"] and built[1]["has_hs"]
    assert [row["id"] for row in out["molecule_failures"]] == [2]  # excluded, never prepared
    [structures] = out["molecule_structures"]  # one container each: the 3D structure, the engine's input
    assert (structures.group, structures.keys.tolist()) == ("current", [1])
    preps = {part.group: part.table().to_pylist() for part in out["ligand_preps"]}
    assert preps["ad4"] == [{"id": 1, "ad4_ok": True, "ad4_error": None}]
    assert [row["id"] for row in preps["ad4_pdbqt"]] == [1] and b"ROOT" in preps["ad4_pdbqt"][0]["ad4_pdbqt"]


def test_the_steps_a_row_needs_follow_the_chosen_methods():
    from amdockvs.docking.preparation.tasks import build_operations

    build = {"3d": True, "hs": True, "protonate": {"method": "dimorphite", "ph": 7.0}, "embed": {}}
    # No 3D: protonated with the chosen method first, since embedding only adds generic Hs.
    assert [name for name, _ in build_operations({}, build)] == ["protonate", "generate_3d"]
    # 3D without Hs: dimorphite goes through SMILES and drops the coordinates, so it embeds again.
    assert [name for name, _ in build_operations({"has_3d": True}, build)] == ["protonate", "generate_3d"]
    explicit = {**build, "protonate": {"method": "explicit_hs"}}
    assert [name for name, _ in build_operations({"has_3d": True}, explicit)] == ["protonate"]
    assert build_operations({"has_3d": True, "has_hs": True}, build) == []  # straight to the engine
    assert build_operations({}, {"3d": False, "hs": False}) == []  # not asked for
    assert build_operations({}, build)[0][1]["ph"] == 7.0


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
        job_id = runtime.docking.prepare_ligands(batch_size=2, executor_name="thread")
        # The scope is counted before the feed runs: 4 ligands in chunks of 2 is a known total.
        assert runtime.get_job_status(job_id).chunks_total == 2
        _wait_completed(runtime, [job_id])

        rows = list(runtime.molecules.stream(scope))
        assert rows and all(row.has_3d and row.has_hs and not row.excluded for row in rows)
        assert runtime.docking.check_required()["counts"]["ligands_missing"] == 0
        assert runtime.docking.prepare_ligands(skip_empty=True) is None
    finally:
        runtime.close_project()


def test_a_scope_of_prepared_ligands_reports_none_missing(tmp_path, monkeypatch):
    """A run scope that already filters by "prepared" (the catalog's own filter) holds no
    unprepared ligand: the check must not drop that filter and count the whole library."""
    pytest.importorskip("ms_adtools")
    _patch_fake_home(monkeypatch, tmp_path)
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="scoped", folder=tmp_path / "scoped")
        ligands = tmp_path / "ligands.smi"
        _make_smiles_file(ligands, count=4)
        _wait_completed(runtime, runtime.loader.load_ligands([ligands], batch_size=4, executor_name="thread"))
        ids = sorted(row.id for row in runtime.molecules.stream(runtime.molecules.select(role="ligand")))
        half = runtime.molecules.filter(runtime.molecules.select(role="ligand"), filters={"id__in": ids[:2]})
        _wait_completed(runtime, [runtime.docking.prepare_ligands(ligand_set=half, executor_name="thread")])

        whole = runtime.docking.check_required()["counts"]
        assert (whole["ligands_total"], whole["ligands_ready"], whole["ligands_missing"]) == (4, 2, 2)
        prepared = runtime.molecules.filter(runtime.molecules.select(role="ligand"), filters={"prepared": True})
        scoped = runtime.docking.check_required(ligand_set=prepared)["counts"]
        assert (scoped["ligands_total"], scoped["ligands_ready"], scoped["ligands_missing"]) == (2, 2, 0)

        # Same for the 3D precondition: a prepared ligand has coordinates.
        whole_3d = runtime.docking.check_ligand_preparation_required()["counts"]
        assert (whole_3d["ligands_total"], whole_3d["ligands_missing_has_3d"]) == (4, 2)
        scoped_3d = runtime.docking.check_ligand_preparation_required(ligand_set=prepared)["counts"]
        assert (scoped_3d["ligands_total"], scoped_3d["ligands_missing_has_3d"]) == (2, 0)
    finally:
        runtime.close_project()
