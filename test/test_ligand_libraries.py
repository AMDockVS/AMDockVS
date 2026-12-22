from contextlib import ExitStack
from pathlib import Path

import pytest
from ms_flow.api import ProjectStore
from ms_flow.core.database import MasterDB
from ms_flow.library import library_info, list_libraries

from amdockvs.project.interchange import import_project_ligands
from amdockvs.project.libraries import LIBRARY_TYPES, create_ligand_library, export_ligands
from amdockvs.project.storage import open_strata_storage
from amdockvs.project.strata_store import DescriptorBlockStore, LigandPrepStore, StrataMoleculeStore


def _project(path, stack):
    store = ProjectStore.open_at(path, storage_mode="strata")
    stack.callback(store.dispose)
    open_strata_storage(store)
    return store


@pytest.fixture
def catalog(tmp_path, monkeypatch):
    monkeypatch.setenv("MOLSUITE_HOME", str(tmp_path / "home"))
    monkeypatch.delenv("MOLSUITE_LIBRARY_HOME", raising=False)
    return MasterDB(tmp_path / "projects.db")


def _origin(tmp_path, stack):
    origin = _project(tmp_path / "origin" / "project.db", stack)
    ids = StrataMoleculeStore(origin).append([{"name": name, "format": "smi", "record": raw}
                                              for name, raw in [("ethane", b"CC"), ("ethanol", b"CCO"), ("methanol", b"CO")]])
    LigandPrepStore(origin).upsert([{"molecule_id": ids[1], "pdbqt": b"prepared"}])
    DescriptorBlockStore(origin).upsert([{"molecule_id": ids[1], "values_json": {"MolWt": 46.0}}])
    return origin, ids


@pytest.mark.parametrize("mode", ["copy", "reference"])
def test_export_a_selection_and_import_the_library_into_another_project(tmp_path, catalog, mode):
    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("set", "amdockvs.prepared", catalog=catalog)
        assert [r.name for r in list_libraries(app_id="amdockvs", catalog=catalog)] == ["set"]
        assert export_ligands(origin, row.path, molecule_ids=ids[1:], marks="drop", catalog=catalog) == 2
        assert library_info(row.path)["revision"] == 1

        target = _project(tmp_path / "target" / "project.db", stack)
        assert import_project_ligands(target, row.path, mode=mode) == 2  # a library reads as a project
        names = {r.name: r.id for r in StrataMoleculeStore(target).iter_records()}
        assert sorted(names) == ["ethanol", "methanol"]
        assert LigandPrepStore(target).pdbqt([names["ethanol"]]) == {names["ethanol"]: b"prepared"}
        block, = DescriptorBlockStore(target).list(molecule_ids=[names["ethanol"]])
        assert block["values_json"]["MolWt"] == 46.0


def test_the_type_decides_what_is_exported(tmp_path, catalog):
    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("structures", "amdockvs.structures", catalog=catalog)
        assert export_ligands(origin, row.path, catalog=catalog) == 3
        library = ProjectStore.open_readonly(ProjectStore.resolve_db_path(row.path))
        stack.callback(library.dispose)
        assert LigandPrepStore(library).pdbqt(ids) == {}  # structures only: no preparation travels
    with pytest.raises(ValueError, match="type"):
        create_ligand_library("x", "amdockvs.unknown", catalog=catalog)
    assert set(LIBRARY_TYPES) >= {"amdockvs.structures", "amdockvs.prepared", "amdockvs.activities"}


def test_export_keeps_one_entry_per_inchikey_and_merges_onto_it(tmp_path, catalog):
    from amdockvs.io.import_stats import DUPLICATE
    from amdockvs.project.strata_store import ActivityStore

    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        ActivityStore(origin).insert([{"molecule_id": ids[1], "value": 5.0, "activity_type": "pIC50"}])
        row = create_ligand_library("actives", "amdockvs.activities", catalog=catalog)
        assert export_ligands(origin, row.path, catalog=catalog) == 3

        other = _project(tmp_path / "other" / "project.db", stack)
        again, *_ = StrataMoleculeStore(other).append([
            {"name": "ethanol again", "format": "smi", "record": b"OCC", "properties_json": '{"vendor": "X"}'},
            {"name": "ethane twin", "format": "smi", "record": b"CC"},
            {"name": "propane", "format": "smi", "record": b"CCC"},
            {"name": "propane again", "format": "smi", "record": b"C(C)C"},  # a duplicate inside one export
        ])
        ActivityStore(other).insert([{"molecule_id": again, "value": 5.0, "activity_type": "pIC50"},
                                     {"molecule_id": again, "value": 6.1, "activity_type": "pKi"}])
        tally = {}
        assert export_ligands(other, row.path, catalog=catalog, tally=tally) == 1  # only propane is new
        assert tally[DUPLICATE] == 3
        assert export_ligands(other, row.path, catalog=catalog) == 0  # again: nothing changes

        library = ProjectStore.open_readonly(ProjectStore.resolve_db_path(row.path))
        stack.callback(library.dispose)
        molecules = StrataMoleculeStore(library)
        found = {r.name: r for r in molecules.iter_records()}
        assert sorted(found) == ["ethane", "ethanol", "methanol", "propane"]
        keys = [k for b in molecules._molecule_batches(columns=("inchikey",), derive_ro5=False)
                for k in b["inchikey"].to_pylist()]
        assert len(set(keys)) == 4 and all(keys)
        ethanol = found["ethanol"].id
        assert sorted((a["activity_type"], a["value"]) for a in ActivityStore(library).list(molecule_id=ethanol)) == [
            ("pIC50", 5.0), ("pKi", 6.1)]  # the same measurement once, the new one added
        assert molecules.properties(ethanol) == {"vendor": "X"}  # what the entry lacked is filled in


def test_a_referenced_ligand_travels_as_its_whole_container(tmp_path, catalog):
    """By reference, a host that does not see this disk is sent the pinned library container
    itself (an ms_flow File), as with a copy: nothing on that side reads the library folder."""
    from ms_flow.engine import File

    from amdockvs.core.payloads import read_placed
    from amdockvs.docking.repository import with_input_references

    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("set", "amdockvs.prepared", catalog=catalog)
        export_ligands(origin, row.path, molecule_ids=[ids[1]], catalog=catalog)
        target = _project(tmp_path / "target" / "project.db", stack)
        import_project_ligands(target, row.path, mode="reference")
        (mid,) = [r.id for r in StrataMoleculeStore(target).iter_records()]

        (pair,) = with_input_references(target, [{"id": mid}])
        assert isinstance(pair["ligand"][0], File)
        assert ".strata-references" in str(pair["ligand"][0])  # the pinned link, not a live library file
        assert read_placed([pair], "ligand")[0]["ligand"] == b"prepared"


def test_the_chosen_parts_add_to_what_the_type_keeps(tmp_path, catalog):
    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("structures", "amdockvs.structures", catalog=catalog)
        export_ligands(origin, row.path, parts={"include_preparations": True}, catalog=catalog)
        library = ProjectStore.open_readonly(ProjectStore.resolve_db_path(row.path))
        stack.callback(library.dispose)
        assert list(LigandPrepStore(library).pdbqt([ids[1]]).values()) == [b"prepared"]
    with pytest.raises(ValueError, match="include_everything"):
        export_ligands(origin, row.path, parts={"include_everything": True}, catalog=catalog)


def test_loader_exports_from_the_active_project_as_a_job(tmp_path, catalog):
    from amdockvs.core.constants import RESOURCE_IMPORT_STATS
    from amdockvs.io.import_stats import drain_import_stats
    from amdockvs.runtime import AMDockVSRuntime

    with ExitStack() as stack:
        runtime = AMDockVSRuntime()
        runtime.create_project("exporting project", tmp_path / "local")
        stack.callback(runtime.close_project)
        mid, = StrataMoleculeStore(runtime.workspace.project_db).append([{"name": "x", "format": "smi", "record": b"CCO"}])
        row = create_ligand_library("hits", "amdockvs.structures")
        stats = runtime.get_project_resource_path(RESOURCE_IMPORT_STATS)
        for outcome in ({"imported": 1}, {"duplicate": 1}):
            job = runtime.wait_for_job(runtime.loader.submit_export_ligands(row.path, molecule_ids=[mid]))
            assert job.status == "completed", repr(job.error)
            assert drain_import_stats(stats, kind="export") == outcome
        assert library_info(row.path)["revision"] == 2
        assert drain_import_stats(stats) == {}  # an export is not reported as an import


@pytest.mark.parametrize("pick", [None, "ids"])  # all: the column copy; ids: the row-by-row import
def test_fingerprints_and_sets_go_to_the_library_and_come_back(tmp_path, catalog, pick):
    from amdockvs.project.strata_store import FingerprintStore, MoleculeSetStore

    bits = bytes(range(256))
    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        FingerprintStore(origin).upsert([{"molecule_id": ids[1], "fp_type": "morgan", "nbits": 2048, "radius": 2,
                                          "fp_binary": bits}])
        MoleculeSetStore(origin).create("hits", ids[1:])
        row = create_ligand_library("lib", "amdockvs.structures", catalog=catalog)
        export_ligands(origin, row.path, parts={"include_sets": True}, catalog=catalog)

        # A duplicate exported later in a set of its own lands on the entry the library has.
        other = _project(tmp_path / "other" / "project.db", stack)
        again, = StrataMoleculeStore(other).append([{"name": "ethane twin", "format": "smi", "record": b"CC"}])
        MoleculeSetStore(other).create("hits", [again])
        export_ligands(other, row.path, parts={"include_sets": True}, catalog=catalog)

        target = _project(tmp_path / "target" / "project.db", stack)
        MoleculeSetStore(target).create("hits")  # one of that name already: members go into it
        everything = dict(include_fingerprints=True, include_sets=True)
        library = ProjectStore.open_readonly(ProjectStore.resolve_db_path(row.path))
        stack.callback(library.dispose)
        chosen = None if pick is None else [r.id for r in StrataMoleculeStore(library).iter_records()]
        assert import_project_ligands(target, row.path, mode="copy", molecule_ids=chosen, **everything) == 3
        names = {r.id: r.name for r in StrataMoleculeStore(target).iter_records()}
        fp, = FingerprintStore(target).list()
        assert (names[fp["molecule_id"]], fp["fp_type"], fp["radius"], fp["fp_binary"]) == ("ethanol", "morgan", 2, bits)
        sets = MoleculeSetStore(target).list_sets()
        assert [s["name"] for s in sets] == ["hits"]
        assert sorted(names[m] for m in MoleculeSetStore(target).members(sets[0]["id"])) == [
            "ethane", "ethanol", "methanol"]


def test_an_export_takes_the_active_ligands_or_all_with_or_without_their_marks(tmp_path, catalog):
    """Active (the default) = not excluded and, with a docking preparation chosen, prepared: what
    passed every step, so a new project does not filter it again."""
    from amdockvs.project import molecule_marks

    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)  # ethane, ethanol (prepared), methanol
        molecule_marks.exclude(origin, [ids[0]], "PAINS")

        def exported(type_id, **options):
            row = create_ligand_library(f"lib{len(list_libraries(catalog=catalog))}", type_id, catalog=catalog)
            export_ligands(origin, row.path, catalog=catalog, **options)
            library = ProjectStore.open_readonly(ProjectStore.resolve_db_path(row.path))
            stack.callback(library.dispose)
            names = {r.id: r.name for r in StrataMoleculeStore(library).iter_records()}
            marked = {names[m]: reason for reason, got in molecule_marks.by_reason(library).items() for m in got.ids()}
            return sorted(names.values()), marked

        assert exported("amdockvs.prepared") == (["ethanol"], {})
        assert exported("amdockvs.structures") == (["ethanol", "methanol"], {})
        assert exported("amdockvs.structures", molecule_ids=ids[:2]) == (["ethanol"], {})
        assert exported("amdockvs.structures", marks="keep") == (["ethane", "ethanol", "methanol"], {"ethane": "PAINS"})
        assert exported("amdockvs.structures", marks="drop") == (["ethane", "ethanol", "methanol"], {})
        with pytest.raises(ValueError, match="marks"):
            exported("amdockvs.structures", marks="some")


def test_a_library_nothing_was_exported_to_has_no_sets(tmp_path, catalog):
    from amdockvs.project.libraries import LibraryContents, library_sets

    row = create_ligand_library("empty", "amdockvs.structures", catalog=catalog)
    assert library_sets(row.path) == []
    contents = LibraryContents(row.path, catalog=catalog)
    assert contents.groups() == []
    assert contents.entries(text="", group=None, offset=0, limit=2) == (0, [])


def test_a_library_set_picks_the_ligands_an_import_brings(tmp_path, catalog):
    from pathlib import Path

    from amdockvs.project.libraries import library_sets
    from amdockvs.project.strata_store import MoleculeSetStore
    from amdockvs.runtime import AMDockVSRuntime

    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        MoleculeSetStore(origin).create("ends", [ids[0], ids[2]])
        row = create_ligand_library("lib", "amdockvs.structures")
        export_ligands(origin, row.path, parts={"include_sets": True})
        sets = {s["name"]: s for s in library_sets(row.path)}
        assert sets["ends"]["n_members"] == 2

        runtime = AMDockVSRuntime()
        runtime.create_project("importing project", tmp_path / "local")
        stack.callback(runtime.close_project)
        job = runtime.wait_for_job(runtime.loader.submit_project_ligands(
            Path(row.path) / "project.db", mode="copy", from_set=sets["ends"]["id"]))
        assert job.status == "completed", repr(job.error)
        names = sorted(r.name for r in StrataMoleculeStore(runtime.workspace.project_db).iter_records())
        assert names == ["ethane", "methanol"]


def test_a_project_hears_once_that_a_library_it_imported_from_changed_or_is_gone(tmp_path, catalog):
    import shutil

    from ms_flow.library import library_changes

    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("set", "amdockvs.prepared", catalog=catalog)
        export_ligands(origin, row.path, molecule_ids=ids[:1], marks="drop", catalog=catalog)
        target = _project(tmp_path / "target" / "project.db", stack)
        import_project_ligands(target, row.path, mode="copy")
        assert library_changes(target, catalog=catalog) == []

        export_ligands(origin, row.path, molecule_ids=ids[1:], marks="drop", catalog=catalog)
        change, = library_changes(target, acknowledge=True, catalog=catalog)
        assert (change["name"], change["revision"], change["now"]) == ("set", 1, 2)
        assert library_changes(target, catalog=catalog) == []  # heard once

        shutil.rmtree(row.path)
        assert library_changes(target, catalog=catalog)[0]["now"] is None


def test_the_editor_pages_searches_deletes_and_keeps_sets_of_a_library(tmp_path, catalog):
    from ms_flow.library import library_info

    from amdockvs.project.libraries import LibraryContents, library_sets

    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("set", "amdockvs.prepared", catalog=catalog)
        export_ligands(origin, row.path, marks="drop", catalog=catalog)
        contents = LibraryContents(row.path, catalog=catalog)
        assert contents.groups() == []
        total, rows = contents.entries(text="", group=None, offset=0, limit=2)
        assert total == 3 and [r[1] for r in rows] == ["ethane", "ethanol"]
        assert contents.entries(text="ETHAN", group=None, offset=0, limit=10)[0] == 3  # case-blind
        assert [r[1] for r in contents.entries(text="meth", group=None, offset=0, limit=10)[1]] == ["methanol"]
        by_name = {r[1]: r[0] for r in contents.entries(text="", group=None, offset=0, limit=10)[1]}

        contents.create_group("alcohols", [by_name["ethanol"]])
        (group, name, n), = contents.groups()
        assert (name, n) == ("alcohols", 1)
        contents.add(group, [by_name["methanol"]])
        contents.remove(group, [by_name["ethanol"]])
        assert [r[1] for r in contents.entries(text="", group=group, offset=0, limit=10)[1]] == ["methanol"]
        contents.delete([by_name["methanol"]])  # it leaves its sets too
        assert contents.entries(text="", group=None, offset=0, limit=10)[0] == 2
        assert library_sets(row.path)[0]["n_members"] == 0
        contents.delete_group(group)
        assert contents.groups() == []
        assert library_info(row.path)["revision"] == 6  # the export, then one per edit
        from ms_flow.library import library_log

        log = library_log(row.path)
        assert [(line["action"], line["n"]) for line in log] == [
            ("export ligands", 3), ("new set", 1), ("add to set", 1), ("remove from set", 1), ("delete", 1),
            ("delete set", 0)]
        assert log[0]["from"] == str(tmp_path / "origin") and log[0]["amdockvs"] and log[0]["ms_adtools"]


def test_a_library_prepared_with_another_ms_adtools_warns_and_one_without_preparations_does_not(
        tmp_path, catalog, monkeypatch):
    import importlib.metadata

    from amdockvs.project.libraries import protocol_warning

    with ExitStack() as stack:
        origin, _ids = _origin(tmp_path, stack)
        prepared = create_ligand_library("prepared", "amdockvs.prepared", catalog=catalog)
        plain = create_ligand_library("plain", "amdockvs.structures", catalog=catalog)
        export_ligands(origin, prepared.path, catalog=catalog)
        export_ligands(origin, plain.path, catalog=catalog)
    made = importlib.metadata.version("ms_adtools")
    assert protocol_warning(prepared.path) is None  # same install
    real = importlib.metadata.version
    monkeypatch.setattr(importlib.metadata, "version", lambda p: "9.9" if p == "ms_adtools" else real(p))
    warning = protocol_warning(prepared.path)
    assert made in warning and "9.9" in warning
    assert protocol_warning(plain.path) is None  # nothing prepared: no protocol to differ


@pytest.mark.parametrize("mode", ["copy", "reference"])
def test_a_library_on_a_read_only_mount_still_lists_and_imports(tmp_path, catalog, mode):
    """An HPC share mounted read-only: nothing may be written next to the library, not even SQLite's
    -wal/-shm files or the reference hard links."""
    import os
    import stat

    from amdockvs.project.libraries import LibraryContents, protocol_warning

    if os.geteuid() == 0:
        pytest.skip("root writes through read-only permissions")
    with ExitStack() as stack:
        origin, _ids = _origin(tmp_path, stack)
        row = create_ligand_library("shared", "amdockvs.prepared", catalog=catalog)
        export_ligands(origin, row.path, catalog=catalog)
        folder = Path(row.path)
        paths = [folder, *folder.rglob("*")]
        for path in paths:
            path.chmod(path.stat().st_mode & ~(stat.S_IWUSR | stat.S_IWGRP | stat.S_IWOTH))
        stack.callback(lambda: [p.chmod(p.stat().st_mode | stat.S_IWUSR) for p in paths])

        assert LibraryContents(row.path, catalog=catalog).entries(text="", group=None, offset=0, limit=10)[0] == 1  # prepared only
        assert protocol_warning(row.path) is None
        target = _project(tmp_path / "target" / "project.db", stack)
        assert import_project_ligands(target, row.path, mode=mode) == 1
        assert [r.name for r in StrataMoleculeStore(target).iter_records()] == ["ethanol"]
