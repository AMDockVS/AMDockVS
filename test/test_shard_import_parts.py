"""A worker-written import. Each span is filtered and written by a worker as a part of molecule
rows with planned project ids (the import's ranges at source ordinal * F); the parent only commits
the parts."""
from pathlib import Path

import pytest
from sqlmodel import select

import amdockvs.io.jobs as jobs
from amdockvs.io.batches import register_batches
from amdockvs.project.molecule_pages import MoleculePageIndex
from amdockvs.io.shards import shard_import_writer, write_ligand_span
from amdockvs.models import ImportBatch
from amdockvs.project.strata_store import StrataMoleculeStore
from amdockvs.runtime import AMDockVSRuntime

SMILES = ["CCO", "CCN", "CCC", "CCCl", "CCBr", "c1ccccc1", "CC(=O)O", "CCCCO", "OCCO", "NCCN"]


@pytest.fixture
def make_runtime(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    made = []

    def make(name="p"):
        rt = AMDockVSRuntime()
        rt.create_project(name=name, folder=tmp_path / name)
        made.append(rt)
        return rt

    yield make
    for rt in made:
        rt.close_project()


def _library(folder: Path, name: str, smiles) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / name
    path.write_text("".join(f"{s} m{i}\n" for i, s in enumerate(smiles)))
    return path


def _job(rt, files, *, run="r1", shard_size=4, prefilter=None, **options):
    """(params, config, chunks) of the import, as the job would plan them."""
    db = rt.workspace.project_db
    params = {"file_paths": [str(f) for f in files], "batch_size": shard_size, "run": run,
              "import_batch_ids": register_batches(db, files, kind="shards"), **options}
    if prefilter:
        params["prefilter"] = prefilter
    config = {"project_db": db, "project_resources": rt.workspace.get_project_resource_map()}
    return params, config, list(jobs.shard_ligand_chunks(params, config))


def _commit(params, config, results, *, finish=True):
    writer = shard_import_writer(params, config)
    for result in results:
        writer.handle("chunk", result)
    writer.flush() if finish else writer.close()


def _molecules(db):
    """(batch, source ordinal, id, name, record) of every molecule, in id order."""
    rows = StrataMoleculeStore(db).iter_molecules(
        include_excluded=True, columns=["id", "name", "record", "import_batch_id", "source_index"])
    return sorted((r["import_batch_id"], r["source_index"], r["id"], r["name"], r["record"]) for r in rows)


def _imported(db):
    with db.get_session() as session:
        return sorted(int(b.n_imported) for b in session.exec(select(ImportBatch)).all())


def test_ids_do_not_depend_on_completion_order(make_runtime, tmp_path, monkeypatch):
    monkeypatch.setattr(jobs, "SHARD_IMPORT_SPAN_RECORDS", 3)
    files = [_library(tmp_path / "src", "a.smi", SMILES), _library(tmp_path / "src", "b.smi", SMILES[:7])]
    seen = []
    for name, order in (("forward", 1), ("backward", -1)):
        rt = make_runtime(name)
        params, config, chunks = _job(rt, files)
        assert len(chunks) == 4 + 3
        _commit(params, config, [write_ligand_span(chunk) for chunk in chunks[::order]])
        seen.append(_molecules(rt.workspace.project_db))
        # Out-of-order parts still page in id order (shard-level page index).
        pages = MoleculePageIndex.open(rt.workspace.project_db, {})
        ids = [row["id"] for row in pages.page(0, 100)]
        assert ids == sorted(ids) and len(ids) == 17 and pages.offset_after(ids[4]) == 5
    assert seen[0] == seen[1] and len(seen[0]) == 17
    first = [m for m in seen[0] if m[0] == seen[0][0][0]]
    assert [m[1] for m in first] == list(range(10)) and [m[3] for m in first] == [f"m{i}" for i in range(10)]
    assert first[0][4] == b"CCO m0"  # the record is the molecule's structure


def test_a_killed_import_resumes_without_duplicates(make_runtime, tmp_path, monkeypatch):
    from amdockvs.io import loaders

    monkeypatch.setattr(jobs, "SHARD_IMPORT_SPAN_RECORDS", 3)
    rt = make_runtime()
    db = rt.workspace.project_db
    source = _library(tmp_path / "src", "a.smi", SMILES)
    manifest = {"source_versions": {str(source): loaders.source_version(source)},
                "span_records": 3, "span_bytes": jobs.SHARD_MAX_BYTES}
    params, config, chunks = _job(rt, [source], **manifest)
    _commit(params, config, [write_ligand_span(chunk) for chunk in chunks[:2]], finish=False)  # killed
    before = _molecules(db)
    assert len(before) == 6

    def rescan(**kwargs):
        pytest.fail("resume opened the source planner despite having a manifest")

    monkeypatch.setattr(loaders, "iter_record_offsets", rescan)
    monkeypatch.setattr(jobs, "SHARD_IMPORT_SPAN_RECORDS", 9)
    monkeypatch.setattr(jobs, "SHARD_MAX_BYTES", 1)
    resumed = list(jobs.shard_ligand_chunks(params, config))
    assert resumed == chunks  # same spans, same ids
    _commit(params, config, [write_ligand_span(chunk) for chunk in resumed])
    after = _molecules(db)
    assert [m[1] for m in after] == list(range(10)) and set(before) <= set(after)
    assert _imported(db) == [10]
    folder = Path(resumed[0]["part"]["dir"])
    assert not [p for p in folder.iterdir() if p.name.startswith(".part-")]  # no part is left behind


def test_shard_manifest_rejects_a_replaced_source(make_runtime, tmp_path):
    rt = make_runtime()
    source = _library(tmp_path / "src", "a.smi", SMILES)
    with pytest.raises(ValueError, match="span_size"):
        rt.loader.shard_ligands([source], shard_size=1, span_size=32768, executor_name="thread")
    [job] = rt.loader.shard_ligands([source], span_size=4, executor_name="thread")
    assert rt.wait_for_jobs([job], timeout_s=60)[job].status == "completed"
    assert len(_molecules(rt.workspace.project_db)) == 10
    params = rt.workspace.origin(job)["params"]
    config = {"project_db": rt.workspace.project_db, "project_resources": rt.workspace.get_project_resource_map()}
    chunks = list(jobs.shard_ligand_chunks(params, config))
    assert [chunk["span_count"] for chunk in chunks] == [4, 4, 2]

    replacement = source.with_name("replacement.smi")
    replacement.write_text(source.read_text().replace("CCO", "CCN", 1))
    replacement.replace(source)
    with pytest.raises(ValueError, match="Import source changed"):
        list(jobs.shard_ligand_chunks(params, config))
    with pytest.raises(ValueError, match="Import source changed"):
        write_ligand_span(chunks[0])


def test_fan_out_over_the_limit_skips_the_record(make_runtime, tmp_path):
    many = ".".join(f"c1ccccc1{'C' * i}" for i in range(14))  # more than 8 molecules from one record
    rt = make_runtime()
    db = rt.workspace.project_db
    params, config, chunks = _job(rt, [_library(tmp_path / "src", "a.smi", ["CCO", many, "CCN.c1ccccc1O"])],
                                  prefilter={"split_fragments": True})
    _commit(params, config, [write_ligand_span(chunk) for chunk in chunks])
    mols = _molecules(db)
    assert [m[1] for m in mols] == [0] + [2] * (len(mols) - 1)  # ordinal 1 skipped
    ids = [m[2] for m in mols]
    assert ids[1] - ids[0] == 16 and ids[1:] == list(range(ids[1], ids[1] + len(ids) - 1))  # ordinal * 8 + k
    assert _imported(db) == [len(ids)]


def test_imported_counts_are_idempotent(make_runtime, tmp_path):
    rt = make_runtime()
    db = rt.workspace.project_db
    params, config, chunks = _job(rt, [_library(tmp_path / "src", "a.smi", SMILES)])
    results = [write_ligand_span(chunk) for chunk in chunks]
    _commit(params, config, results)
    _commit(params, config, results)  # the same receipts again: committed before, counted once
    assert _imported(db) == [10] and len(_molecules(db)) == 10


def test_the_parent_sees_no_record(make_runtime, tmp_path, monkeypatch):
    import ms_flow.core.data.container as container

    rt = make_runtime()
    db = rt.workspace.project_db
    encode = container.encode

    def refused(*_a, **_k):
        raise AssertionError("the parent encoded a shard")

    params, config, chunks = _job(rt, [_library(tmp_path / "src", "a.smi", SMILES)])
    results = [write_ligand_span(chunk) for chunk in chunks]  # the worker
    for result in results:
        for receipt in result:
            assert "records" not in receipt and not any(isinstance(v, bytes) for v in receipt.values()), receipt
    monkeypatch.setattr(container, "encode", refused)
    _commit(params, config, results)
    monkeypatch.setattr(container, "encode", encode)
    assert len(_molecules(db)) == 10


def test_a_source_over_the_id_bits_is_refused(make_runtime, tmp_path):
    rt = make_runtime()
    _params, _config, (chunk,) = _job(rt, [_library(tmp_path / "src", "a.smi", SMILES)],
                                      prefilter={"split_fragments": True})
    chunk = {**chunk, "span_first_index": (1 << 32) // 8}
    with pytest.raises(ValueError, match=str((1 << 32) // 8)):
        write_ligand_span(chunk)


def test_a_filtered_record_leaves_a_hole_and_its_ordinal(make_runtime, tmp_path):
    rt = make_runtime()
    db = rt.workspace.project_db
    params, config, chunks = _job(rt, [_library(tmp_path / "src", "a.smi", ["CCO", "CCCCCCCCCC", "CCN"])],
                                  prefilter={"max_heavy_atoms": 5})
    _commit(params, config, [write_ligand_span(chunk) for chunk in chunks])
    mols = _molecules(db)
    assert [m[1] for m in mols] == [0, 2] and mols[1][2] - mols[0][2] == 2  # planned ids: a hole


def test_two_imports_take_disjoint_ids(make_runtime, tmp_path):
    rt = make_runtime()
    db = rt.workspace.project_db
    for name, run in (("a.smi", "r1"), ("b.smi", "r2")):
        params, config, chunks = _job(rt, [_library(tmp_path / "src", name, SMILES[:2])], run=run)
        _commit(params, config, [write_ligand_span(chunk) for chunk in chunks])
    mols = _molecules(db)
    assert len(mols) == 4 and len({m[2] for m in mols}) == 4 and len({m[0] for m in mols}) == 2
