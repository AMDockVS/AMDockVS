"""§3 end to end: an `htpvs` import shards the library and never materializes a molecule.

The plan's check, run for real: 3 SDF files in, shards on disk, `screening_shards` populated,
`molecules` empty. Then the same step list that `run_ligand_pipeline` would run over rows,
run over the shards instead — and a second run that does nothing, because the shards are done.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from amdockvs import AMDockVSRuntime
from amdockvs.molecules.storage import ShardStore, shard_scope_spec


def _make_sdf(path: Path, count: int, prefix: str):
    from rdkit import Chem

    writer = Chem.SDWriter(str(path))
    try:
        for idx in range(count):
            mol = Chem.MolFromSmiles("CCO" if idx % 2 == 0 else "CCN")
            mol.SetProp("_Name", f"{prefix}_{idx:03d}")
            writer.write(mol)
    finally:
        writer.close()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
@pytest.mark.parametrize("strata", [False, True], ids=["ipc", "strata"])
def test_htpvs_import_shards_and_the_pipeline_runs_over_them(tmp_path, monkeypatch, strata):
    pytest.importorskip("rdkit")
    monkeypatch.setenv("HOME", str(tmp_path))

    files = [tmp_path / f"lib_{name}.sdf" for name in "abc"]
    for index, path in enumerate(files):
        _make_sdf(path, 20, f"L{index}")

    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="htp", folder=tmp_path / "project")
        store = ShardStore(runtime.workspace.project_db)
        assert not runtime.has_shards()  # nothing imported yet
        job_ids = runtime.loader.shard_ligands(files, executor_name="thread", shard_size=8, strata=strata)
        final = runtime.wait_for_jobs(job_ids, timeout_s=240, poll_s=0.05)
        assert all(row.status == "completed" for row in final.values())

        shards = list(store.iter_rows())
        assert len(shards) == 9  # 3 files x 20 molecules, 8 per shard -> 3 shards each
        assert store.record_count() == 60
        assert all(Path(row["path"]).is_file() for row in shards)
        ids = {row.id: row.strata_id for row in runtime.shards.molecule_index().page(0, 60)}
        assert set(ids.values()) == (set(range(1, 61)) if strata else {None})

        # The whole point of the mode: no ligand ever became a row.
        assert runtime.molecules.count(runtime.molecules.select(role="ligand")) == 0
        # ...and that, not a flag chosen at creation, is what makes this a campaign project.
        assert runtime.has_shards()

        status = runtime.chemistry.run_shard_pipeline(
            ["standardize", "generate_3d", "minimize"], executor_name="thread", wait=True
        )
        assert status.status == "completed"

        # The run wrote a new generation; the store reads only the active one. Its parent is
        # still on disk (kept for a redo), so a raw table read would see 18.
        done = list(store.iter_rows(shard_scope_spec()))
        assert len(done) == 9
        assert store.record_count() == 60
        for row in done:
            output = Path(row["path"])
            assert output.is_file()
            if strata:
                assert output.parent.parent.relative_to(runtime.active_context.path).as_posix() == "datos/ligandos/v1"
            else:
                assert output.parent.name.startswith("gen_")
                assert output.parent.name.endswith("_standardize+generate_3d+minimize")
        assert not set(row["path"] for row in done) & set(row["path"] for row in shards)
        # 3D is what the pipeline was asked for, so the shard now carries conformers...
        from amdockvs.chemistry.shards import read_shard

        out_ids, out_mols = read_shard(done[0]["path"], done[0]["shard_index"])  # sources share a container
        assert out_mols and all(mol.GetNumConformers() > 0 for mol in out_mols)
        # ...and the ids came through the pipeline: a shard is addressed, not just stacked.
        source_shard = next(row for row in shards if (row["scope"], row["base_id"]) == (done[0]["scope"], done[0]["base_id"]))
        in_ids, _in_mols = read_shard(source_shard["path"], source_shard["shard_index"])
        assert out_ids and set(out_ids) <= set(in_ids)

        # A second run is the next generation, not a no-op: it reads the one above, and the
        # window stays two deep, so the imported shards (now a grandparent) are gone.
        again = runtime.chemistry.run_shard_pipeline(
            ["standardize"], executor_name="thread", wait=True
        )
        assert again.status == "completed"
        chained = list(store.iter_rows(shard_scope_spec()))
        assert len(chained) == 9 and store.record_count() == 60
        if strata:
            assert all(Path(row["path"]).parent.parent.name == "v1" for row in chained)
        else:
            assert all(Path(row["path"]).parent.name.endswith("_standardize") for row in chained)
        assert not any(Path(row["path"]).exists() for row in shards)
        assert {row.id: row.strata_id for row in runtime.shards.molecule_index().page(0, 60)} == ids
    finally:
        runtime.shutdown()
