"""A library repacked after a strong cut (M12b): one job, the same ligands in fuller shards, the
previous generation kept, gone back to, and deleted by hand."""
from __future__ import annotations

import pytest

pytest.importorskip("rdkit")


@pytest.fixture
def runtime(tmp_path, monkeypatch):
    from amdockvs.runtime import AMDockVSRuntime

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("MOLSUITE_HOME", str(tmp_path / "molsuite"))
    monkeypatch.setenv("AMDOCK_HOME", str(tmp_path / "amdock"))
    monkeypatch.setenv("AMDOCK_OFFLINE", "1")
    rt = AMDockVSRuntime()
    rt.create_project(name="repack", folder=tmp_path / "project")
    yield rt
    rt.shutdown()


def _usable(db):
    from ms_flow.core.data import catalog

    return sorted(i for row in catalog.shards(db) for i in (row.get("record_ids") or
                                                             range(row["base_id"], row["base_id"] + row["slot_count"])))


@pytest.mark.parametrize("strata", [False, True], ids=["ipc", "strata"])
def test_a_repacked_library_keeps_its_ligands_and_the_old_one_comes_back(runtime, tmp_path, strata):
    from ms_flow.core.data import catalog, container
    from amdockvs.molecules.storage import ShardStore

    source = tmp_path / "lib.smi"
    source.write_text("".join(f"{'C' * (i + 1)}O mol{i}\n" for i in range(12)))
    states = runtime.wait_for_jobs(list(runtime.loader.shard_ligands([str(source)], executor_name="thread",
                                                                     shard_size=4, strata=strata)), timeout_s=60)
    assert all(str(state.status).endswith("completed") for state in states.values()), states
    db = runtime.workspace.project_db
    old = catalog.active_generation_id(db)
    rows = runtime.shards.molecule_index().page(0, 20)
    ShardStore(db).exclude([row.id for row in rows if int(row.name[3:]) % 3], reason="filter")
    before = _usable(db)
    assert before == [0, 3, 6, 9] and len(list(catalog.shards(db))) == 3
    before_ids = {row.id: row.strata_id for row in runtime.shards.molecule_index().page(0, 20)}
    assert sorted(value for value in before_ids.values() if value is not None) == ([1, 4, 7, 10] if strata else [])

    assert runtime.loader.repack_offer() is None
    job = runtime.loader.repack_library(executor_name="thread")
    state = runtime.wait_for_jobs([job], timeout_s=60)[job]
    assert str(state.status).endswith("completed"), state
    new = catalog.active_generation_id(db)
    assert new != old and len(list(catalog.shards(db))) == 1 and _usable(db) == before
    index = runtime.shards.molecule_index()
    assert {row.id: row.strata_id for row in index.page(0, 20)} == before_ids
    if strata:
        assert index.by_strata_id(2) is None
        assert index.by_strata_id(7).name == "mol6"

    # Rebuild only the physical indexes. Public IDs still resolve from the logical catalogue.
    for row in catalog.files(db):
        info, shards = container.read_index(row["path"])
        container.index_path(row["path"]).unlink()
        assert container.rebuild_index(row["path"], app=info["app"]) == len(shards)
    project_id = runtime.active_context.id
    runtime.close_project()
    runtime.open_project(project_id)
    db = runtime.workspace.project_db
    assert {row.id: row.strata_id for row in runtime.shards.molecule_index().page(0, 20)} == before_ids

    listed = {row["id"]: row for row in runtime.loader.library_generations()}
    assert listed[new]["active"] and listed[old]["kept"] and listed[old]["records"] == 12
    runtime.loader.go_back_generation(old)
    assert catalog.active_generation_id(db) == old and len(list(catalog.shards(db))) == 3
    runtime.loader.delete_generation(new)
    assert new not in {row["id"] for row in runtime.loader.library_generations()}
