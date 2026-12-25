import json
from contextlib import ExitStack
from pathlib import Path
from random import Random

import pytest
from ms_flow.api import ProjectStore
from ms_flow.strata import ContainerReferences, Table
from sqlalchemy.exc import OperationalError

from amdockvs.chemistry.structures import molecule_structure, molecule_structures, prepared_ligand_structures
from amdockvs.core.payloads import read_placed
from amdockvs.docking.repository import with_input_references
from amdockvs.project.interchange import import_project_ligands, parse_project_selection
from amdockvs.project.storage import open_strata_storage
from amdockvs.project.strata_store import DescriptorBlockStore, DockingResultStore, LigandPrepStore, StrataMoleculeStore
from amdockvs.runtime import AMDockVSRuntime


def _project(path, stack):
    store = ProjectStore.open_at(path, storage_mode="strata")
    stack.callback(store.dispose)
    open_strata_storage(store)
    return store


@pytest.mark.parametrize("mode", ["copy", "reference"])
def test_import_ligands_resolves_origins_and_writes_locally(tmp_path, mode):
    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        target = _project(tmp_path / "target" / "project.db", stack)
        source_molecules = StrataMoleculeStore(origin)
        source_ids = source_molecules.append([
            {"name": "inline", "record": b"CCO", "format": "smi"},
            {"name": "structured", "stored_structure": (b"original", "sdf"),
             "current_structure": (b"source structure", "sdf"), "properties_json": '{"key":"value"}'},
        ])
        spare, = source_molecules.append([{"name": "not selected"}])
        LigandPrepStore(origin).upsert([{"molecule_id": source_ids[1], "pdbqt": b"source preparation"}])
        target_molecules = StrataMoleculeStore(target)
        existing = target_molecules.append([{"name": "existing"}])[0]
        assert source_ids[0] == existing
        assert import_project_ligands(target, origin.db_path, mode=mode, molecule_ids=source_ids) == 2
        ids = {row["name"]: row["id"] for row in target_molecules.iter_molecules()}
        inline, mid = ids["inline"], ids["structured"]
        assert ids["existing"] == existing and inline != existing

        assert molecule_structure(target, target_molecules.get(inline)) == (b"CCO", "smi")
        assert molecule_structure(target, target_molecules.get(mid), original=True) == (b"original", "sdf")
        assert target_molecules.properties(mid) == {"key": "value"}
        wire = list(with_input_references(target, [{"id": mid}]))
        assert read_placed(wire, "ligand")[0]["ligand"] == b"source preparation"
        if mode == "reference":
            assert str(wire[0]["ligand"][0]).startswith(str(origin.db_path.parent))
            retained = next((origin.db_path.parent / ".strata-references").glob("*/*.arrows"))
            assert retained.stat().st_nlink >= 2
            assert not (target.db_path.parent / "preparation" / "ligands" / "ad4_pdbqt").exists()

        source_molecules.update([{"id": source_ids[1], "current_structure": (b"edited upstream", "sdf")}])
        LigandPrepStore(origin).upsert([{"molecule_id": source_ids[1], "pdbqt": b"edited upstream"}])
        LigandPrepStore(origin).groups.repack()
        source_molecules.delete([spare])
        assert source_molecules.repack()
        assert molecule_structure(target, target_molecules.get(inline)) == (b"CCO", "smi")
        assert LigandPrepStore(target).pdbqt([mid]) == {mid: b"source preparation"}
        assert molecule_structure(target, target_molecules.get(mid)) == (b"source structure", "sdf")

        target_molecules.update([{"id": mid, "current_structure": (b"local structure", "sdf")}])
        LigandPrepStore(target).upsert([{"molecule_id": mid, "pdbqt": b"local preparation"}])
        DockingResultStore(target).upsert([{"docking_run_id": 1, "receptor_molecule_id": existing,
                                          "ligand_molecule_id": mid, "score": -6.5}])
        assert DockingResultStore(target).list(ligand_molecule_id=mid)[0]["score"] == -6.5
        assert DockingResultStore(origin).list() == []
        assert LigandPrepStore(origin).pdbqt([source_ids[1]]) == {source_ids[1]: b"edited upstream"}
        assert molecule_structure(target, target_molecules.get(mid)) == (b"local structure", "sdf")
        assert LigandPrepStore(target).pdbqt([mid]) == {mid: b"local preparation"}

        with pytest.raises(ValueError, match="could not be found"):
            import_project_ligands(target, origin.db_path, mode=mode, molecule_ids=[source_ids[0], 999])
        assert target_molecules.count() == 3
        if mode == "copy":
            origin.dispose()
            origin.db_path.parent.rename(tmp_path / "offline")
            assert molecule_structure(target, target_molecules.get(inline)) == (b"CCO", "smi")


def test_move_origin_and_reopen_reference(tmp_path):
    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        target = _project(tmp_path / "target" / "project.db", stack)
        StrataMoleculeStore(origin).append([{"name": "linked", "record": b"CC", "format": "smi"}])
        with pytest.raises(OperationalError, match="readonly"):
            readonly = ProjectStore.open_readonly(origin.db_path)
            stack.callback(readonly.dispose)
            readonly.allocate_sequence("invalid")
        assert import_project_ligands(target, origin.db_path, mode="reference") == 1
        row = next(StrataMoleculeStore(target).iter_molecules())
        origin.dispose()
        moved = origin.db_path.parent.rename(tmp_path / "moved")
        with pytest.raises(FileNotFoundError, match="Referenced Strata container"):
            molecule_structure(target, row)
        link, = (moved / ".strata-references").iterdir()
        relocated = ProjectStore.open_readonly(moved)
        stack.callback(relocated.dispose)
        ContainerReferences.relocate(target, link.name, relocated)
        reopened = ProjectStore.open_readonly(target.db_path)
        stack.callback(reopened.dispose)
        assert molecule_structure(reopened, row) == (b"CC", "smi")


def test_loader_imports_into_the_active_project(tmp_path):
    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        mid, = StrataMoleculeStore(origin).append([{"record": b"CCO", "format": "smi", "name": "source"}])
        runtime = AMDockVSRuntime()
        runtime.create_project("receiving project", tmp_path / "local")
        stack.callback(runtime.close_project)
        job_id = runtime.loader.submit_project_ligands(origin.db_path, mode="reference", molecule_ids=[mid])
        job = runtime.wait_for_job(job_id)
        assert job.status == "completed", job
        project = runtime.workspace.project_db
        row = next(StrataMoleculeStore(project).iter_molecules())
        assert row["name"] == "source"
        assert molecule_structure(project, row) == (b"CCO", "smi")


def test_project_job_filters_multiple_worker_chunks(tmp_path):
    from amdockvs.project.strata_store import molecule_version

    with ExitStack() as stack:
        source = _project(tmp_path / "origin" / "project.db", stack)
        molecule_version(source, "small_molecule", shard_rows=2)
        ids = StrataMoleculeStore(source).append([
            {"name": str(index), "format": "smi", "record": b"CCO" if index % 2 else b"CC"}
            for index in range(515)
        ])
        runtime = AMDockVSRuntime()
        runtime.create_project("filter target", tmp_path / "local")
        stack.callback(runtime.close_project)
        job_id = runtime.loader.submit_project_ligands(source.db_path, mode="copy",
                                                      prefilter={"include_smarts": ["[O]"]})
        job = runtime.wait_for_job(job_id)
        assert job.status == "completed", job
        snapshot, = runtime.workspace.jobs()
        assert snapshot.chunks_done == 3 and snapshot.chunks_failed == 0
        target = runtime.workspace.project_db
        rows = list(StrataMoleculeStore(target).iter_molecules())
        assert {int(row["name"]) for row in rows} == set(range(1, len(ids), 2))
        assert all(row["id"] == ids[int(row["name"])] for row in rows)
        assert not list((target.db_path.parent / "tmp").glob("project-import-*"))

        job_id = runtime.loader.submit_project_ligands(source.db_path, mode="copy", molecule_ids=[ids[1], 99999],
                                                      prefilter={"include_smarts": ["[O]"]})
        failed = runtime.wait_for_job(job_id)
        assert failed.status == "failed" and "could not be found" in failed.error
        assert StrataMoleculeStore(target).count() == len(rows)


def test_copy_keeps_free_ids_when_some_ids_collide(tmp_path):
    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        target = _project(tmp_path / "target" / "project.db", stack)
        first, second, third = StrataMoleculeStore(origin).append(
            [{"name": name, "record": b"CCO", "format": "smi"} for name in ("first", "second", "third")])
        store = StrataMoleculeStore(target)
        assert store.append([{"name": "existing"}]) == [first]
        assert import_project_ligands(target, origin.db_path, mode="copy") == 3
        rows = {row["name"]: row["id"] for row in store.iter_molecules()}
        assert rows["existing"] == first and rows["first"] > third
        assert rows["second"] == second and rows["third"] == third
        assert store.append([{"name": "next"}])[0] > rows["first"]


def test_copy_regroups_origin_shards_into_the_target_policy(tmp_path):
    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        target = _project(tmp_path / "target" / "project.db", stack)
        source = StrataMoleculeStore(origin)
        for start in range(0, 5123, 1000):
            source.append([{"record": b"CCO", "format": "smi"}] * min(5123 - start, 1000))
        progress = []
        assert import_project_ligands(target, origin.db_path, mode="copy", shard_rows=1024,
                                      progress=progress.append) == 5123
        library = Table.versioned(target, "molecules:small_molecule")
        file, = library.files()
        assert Table.file(file["path"]).index["n_records"].to_pylist() == [1024] * 5 + [3]
        assert library.policy()["shard_rows"] == 1024
        assert progress == sorted(progress) and progress[-1] == 100 and len(progress) > 2


def test_copy_orders_source_shards_before_regrouping(tmp_path):
    from ms_flow.strata import allocate

    from amdockvs.project.strata_store import molecule_version

    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        target = _project(tmp_path / "target" / "project.db", stack)
        source = StrataMoleculeStore(origin)
        allocate(origin, 6)
        molecule_version(origin, "small_molecule", shard_rows=2)
        for ids in ([3, 4], [1, 2], [5, 6]):
            source.append([{"id": mid, "record": b"CCO", "format": "smi"} for mid in ids])
        assert import_project_ligands(target, origin.db_path, mode="copy", shard_rows=3) == 6
        file, = Table.versioned(target, "molecules:small_molecule").files()
        assert [bound["first_id"] for bound in map(json.loads, Table.file(file["path"]).index["meta"].to_pylist())] == [1, 4]


def test_page_index_reads_previously_imported_overlapping_ranges(tmp_path):
    from ms_flow.strata import IdSet, allocate

    from amdockvs.project.molecule_pages import MoleculePageIndex

    with ExitStack() as stack:
        project = _project(tmp_path / "project" / "project.db", stack)
        allocate(project, 4)
        store = StrataMoleculeStore(project)
        for ids in ([1, 3], [2, 4]):
            store.append([{"id": mid, "name": str(mid)} for mid in ids])
        index = MoleculePageIndex.open(project, {"is_ligand": True, "excluded": False})
        assert index.total == 4
        assert index.offset_after(2) == 2
        assert [row["id"] for row in index.page(1, 2)] == [2, 3]
        assert [row["id"] for row in index.without(IdSet.from_ids([2, 3])).page(0, 2)] == [1, 4]


def test_copy_rotates_at_the_container_byte_limit(tmp_path, monkeypatch):
    from ms_flow.core.data import catalog

    from amdockvs.project import strata_store

    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        target = _project(tmp_path / "target" / "project.db", stack)
        rng = Random(1)
        StrataMoleculeStore(origin).append([{"record": rng.randbytes(1800), "format": "sdf"} for _ in range(10)])
        source, = Table.versioned(origin, "molecules:small_molecule").files()
        limit = Table.file(source["path"]).index["offset"][0].as_py() + 7200
        monkeypatch.setattr(catalog, "MAX_BYTES", limit)
        monkeypatch.setattr(strata_store, "MAX_FILE_BYTES", limit)
        assert import_project_ligands(target, origin.db_path, mode="copy", shard_rows=8) == 10
        files = list(Table.versioned(target, "molecules:small_molecule").files())
        assert len(files) > 1
        assert sum(file["n_records"] for file in files) == 10
        assert max(file["end"] for file in files) <= limit


@pytest.mark.parametrize("mode", ["copy", "reference"])
def test_project_selection_filters_and_selects_layers(tmp_path, mode):
    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        target = _project(tmp_path / "target" / "project.db", stack)
        source = StrataMoleculeStore(origin)
        ids = source.append([{"name": name, "format": "smi", "record": raw, "mw": 100}
                             for name, raw in [("ethane", b"CC"), ("ethanol", b"CCO"), ("methanol", b"CO")]])
        DescriptorBlockStore(origin).upsert([{"molecule_id": ids[1], "values_json": {"MolWt": 46.0}}])
        LigandPrepStore(origin).upsert([{"molecule_id": ids[1], "pdbqt": b"prepared"}])
        explicit, ranges = parse_project_selection(f"{ids[0]} - {ids[1]}")
        assert import_project_ligands(target, origin.db_path, mode=mode, molecule_ids=explicit,
                                      molecule_ranges=ranges, prefilter={"include_smarts": ["[O]"]},
                                      include_original=False, include_preparations=True) == 1
        ligand, = StrataMoleculeStore(target).iter_records()
        assert ligand.name == "ethanol" and ligand.mw == 100
        assert molecule_structure(target, ligand, original=True) == (None, "")
        assert LigandPrepStore(target).pdbqt([ligand.id]) == {ligand.id: b"prepared"}
        block, = DescriptorBlockStore(target).list(molecule_ids=[ligand.id])
        assert block["values_json"]["MolWt"] == 46.0


@pytest.mark.parametrize("mode", ["copy", "reference"])
def test_prepared_only_keeps_displayable_ligands(tmp_path, mode):
    from amdockvs.io.import_stats import IMPORTED, NO_PREPARED_INPUT

    pdbqt = (Path(__file__).parent / "data" / "1s63_ligand.pdbqt").read_bytes()
    with ExitStack() as stack:
        origin = _project(tmp_path / "origin" / "project.db", stack)
        target = _project(tmp_path / "target" / "project.db", stack)
        prepared, failed, _missing = StrataMoleculeStore(origin).append([
            {"name": name, "record": b"CCO", "format": "smi"}
            for name in ("prepared", "failed", "missing")
        ])
        LigandPrepStore(origin).upsert([{"molecule_id": prepared, "pdbqt": pdbqt},
                                       {"molecule_id": failed, "error": "no conformer"}])
        tally = {}
        assert import_project_ligands(target, origin.db_path, mode=mode,
                                      include_original=False, include_current=False, tally=tally) == 1
        assert tally == {IMPORTED: 1, NO_PREPARED_INPUT: 2}
        reopened = ProjectStore.open_readonly(target.db_path)
        stack.callback(reopened.dispose)
        ligand, = StrataMoleculeStore(reopened).iter_records()
        assert ligand.name == "prepared"
        assert molecule_structure(reopened, ligand, original=True)[0] is None
        assert prepared_ligand_structures(reopened, [ligand.id]) == {ligand.id: (pdbqt, "pdbqt")}
        assert molecule_structures(reopened, [ligand]) == {ligand.id: (pdbqt, "pdbqt")}
        assert LigandPrepStore(reopened).pdbqt([ligand.id]) == {ligand.id: pdbqt}
