"""Receptors to a library and back: the structure, its binding sites and docking preparations."""
from contextlib import ExitStack

import pytest
from ms_flow.api import ProjectStore
from ms_flow.core.database import MasterDB

from amdockvs.project.interchange import import_project_receptors
from amdockvs.project.libraries import create_ligand_library, export_receptors, library_entries, receptor_entries
from amdockvs.project.molecule_schema import ROLE_LIGAND, ROLE_RECEPTOR
from amdockvs.project.storage import open_strata_storage
from amdockvs.project.strata_store import BindingSiteStore, BlobStore, ComplexStore, ReceptorPrepStore, StrataMoleculeStore

def _pdb(y=0.0):
    return b"".join(b"ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n" % (i, i, i * 3.8, y, 0)
                    for i in range(1, 6)) + b"END\n"


PDB = _pdb()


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
    molecules = StrataMoleculeStore(origin)
    ligand, = molecules.append([{"name": "ligand", "format": "smi", "record": b"CCO",
                                 "inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"}])
    molecules.append([{"name": "bystander", "format": "smi", "record": b"CCN"}])
    ids = molecules.append([{"name": name, "format": "pdb", "record": _pdb(y)} for name, y in (("1abc", 0), ("2xyz", 1))],
                           molecule_type="protein", role_mask=ROLE_RECEPTOR)
    site = BindingSiteStore(origin).upsert([{"molecule_id": ids[0], "site_id": "p1", "name": "pocket 1",
                                             "center_x": 1.0, "center_y": 2.0, "center_z": 3.0,
                                             "size_x": 20.0, "size_y": 20.0, "size_z": 20.0,
                                             "flex_residues": ["A:ALA:2"]}])[0]
    rigid, = BlobStore(origin).put([(b"rigid pdbqt", "pdbqt", "prepared")])
    ReceptorPrepStore(origin).upsert([{"receptor_molecule_id": ids[0], "family": "ad4", "binding_site_id": site,
                                       "rigid_payload_id": rigid}])
    pose, = BlobStore(origin).put([(b"reference pose", "sdf", "references")])
    ComplexStore(origin).upsert([{"name": "1abc-ethanol", "receptor_molecule_id": ids[0], "ligand_molecule_id": ligand,
                                  "purpose": "redocking", "binding_site_id": site, "activity_id": 7,
                                  "reference_ligand_payload_id": pose}])
    return origin, ids


def test_receptors_go_to_a_library_with_their_sites_and_preparations_and_come_back(tmp_path, catalog):
    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("targets", "amdockvs.receptors", catalog=catalog)
        assert export_receptors(origin, row.path, catalog=catalog) == 2  # the ligand stays behind

        target = _project(tmp_path / "target" / "project.db", stack)
        StrataMoleculeStore(target).append([{"name": "here", "format": "smi", "record": b"C"}])  # ids differ
        assert import_project_receptors(target, row.path) == 2
        found = {r.name: r for r in StrataMoleculeStore(target).iter_records(role_mask_any=ROLE_RECEPTOR)}
        assert sorted(found) == ["1abc", "2xyz"]
        receptor = found["1abc"].id
        site, = BindingSiteStore(target).list_records(molecule_id=receptor)
        assert (site.name, site.center_y, site.flex_residues) == ("pocket 1", 2.0, ["A:ALA:2"])
        prep, = ReceptorPrepStore(target).list_records(receptor_molecule_id=receptor)
        assert prep.binding_site_id == site.id
        assert BlobStore(target).get(prep.rigid_payload_id) == b"rigid pdbqt"
        assert not BindingSiteStore(target).list_records(molecule_id=found["2xyz"].id)
        pair, = ComplexStore(target).list_records()  # the complex and its reference ligand, not the bystander
        ligand = StrataMoleculeStore(target).get(pair.ligand_molecule_id)
        assert (pair.name, pair.receptor_molecule_id, pair.binding_site_id, pair.activity_id) == (
            "1abc-ethanol", receptor, site.id, None)
        assert ligand.name == "ligand"
        assert sorted(r.name for r in StrataMoleculeStore(target).iter_records(role_mask_any=ROLE_LIGAND)) == [
            "here", "ligand"]
        assert BlobStore(target).get(pair.reference_ligand_payload_id) == b"reference pose"


def test_a_receptor_selection_without_its_preparations(tmp_path, catalog):
    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("bare", "amdockvs.receptors", catalog=catalog)
        assert export_receptors(origin, row.path, molecule_ids=ids[:1], parts={"include_preparations": False},
                                catalog=catalog) == 1
        target = _project(tmp_path / "target" / "project.db", stack)
        assert import_project_receptors(target, row.path) == 1
        receptor, = StrataMoleculeStore(target).iter_records(role_mask_any=ROLE_RECEPTOR)
        assert len(BindingSiteStore(target).list_records(molecule_id=receptor.id)) == 1
        assert not ReceptorPrepStore(target).list_records(receptor_molecule_id=receptor.id)
        with pytest.raises(ValueError, match="parts"):
            export_receptors(origin, row.path, parts={"include_activities": True}, catalog=catalog)


def test_the_same_receptor_again_merges_its_new_sites_and_preparations_into_the_entry(tmp_path, catalog):
    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("targets", "amdockvs.receptors", catalog=catalog)
        assert export_receptors(origin, row.path, catalog=catalog) == 2
        assert export_receptors(origin, row.path, catalog=catalog) == 0  # same structures: nothing new

        site = BindingSiteStore(origin).upsert([{"molecule_id": ids[0], "site_id": "p2", "name": "pocket 2",
                                                 "center_x": 9.0, "center_y": 9.0, "center_z": 9.0,
                                                 "size_x": 15.0, "size_y": 15.0, "size_z": 15.0}])[0]
        flex, = BlobStore(origin).put([(b"p2 pdbqt", "pdbqt", "prepared")])
        ReceptorPrepStore(origin).upsert([{"receptor_molecule_id": ids[0], "family": "ad4", "binding_site_id": site,
                                           "rigid_payload_id": flex}])
        tally = {}
        assert export_receptors(origin, row.path, catalog=catalog, tally=tally) == 0
        assert tally.get("duplicate") == 2

        library = _project(row.path, stack)
        receptors = {r.name: r.id for r in StrataMoleculeStore(library).iter_records(role_mask_any=ROLE_RECEPTOR)}
        assert sorted(receptors) == ["1abc", "2xyz"]
        sites = BindingSiteStore(library).list_records(molecule_id=receptors["1abc"])
        assert sorted(s.name for s in sites) == ["pocket 1", "pocket 2"]
        preps = ReceptorPrepStore(library).list_records(receptor_molecule_id=receptors["1abc"])
        assert sorted(BlobStore(library).get(p.rigid_payload_id) for p in preps) == [b"p2 pdbqt", b"rigid pdbqt"]
        assert len(ComplexStore(library).list_records()) == 1
        assert len(list(StrataMoleculeStore(library).iter_records(role_mask_any=ROLE_LIGAND))) == 1


def test_a_library_lists_its_entries_and_only_the_picked_ones_come(tmp_path, catalog):
    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("targets", "amdockvs.receptors", catalog=catalog)
        export_receptors(origin, row.path, catalog=catalog)
        entries = library_entries(row.path)
        assert [name for _id, name in entries] == ["1abc", "2xyz"]  # the reference ligand is not an entry
        target = _project(tmp_path / "target" / "project.db", stack)
        assert import_project_receptors(target, row.path, molecule_ids=[entries[1][0]]) == 1
        receptor, = StrataMoleculeStore(target).iter_records(role_mask_any=ROLE_RECEPTOR)
        assert receptor.name == "2xyz" and not ComplexStore(target).list_records()
        with pytest.raises(ValueError, match="entries"):
            library_entries(create_ligand_library("hits", "amdockvs.structures", catalog=catalog).path)


def test_the_receptors_of_another_project_come_as_a_job(tmp_path, catalog):
    from amdockvs.core.constants import RESOURCE_IMPORT_STATS
    from amdockvs.io.import_stats import drain_import_stats
    from amdockvs.runtime import AMDockVSRuntime

    with ExitStack() as stack:
        origin, _ids = _origin(tmp_path, stack)
        entries = receptor_entries(origin.db_path)  # of a project, as of a library
        assert [name for _id, name in entries] == ["1abc", "2xyz"]
        runtime = AMDockVSRuntime()
        runtime.create_project("receiving project", tmp_path / "local")
        stack.callback(runtime.close_project)
        stats = runtime.get_project_resource_path(RESOURCE_IMPORT_STATS)
        for ids, outcome in (([entries[0][0]], {"imported": 1, "duplicate": 0}), (None, {"imported": 1, "duplicate": 1})):
            job = runtime.wait_for_job(runtime.loader.submit_project_receptors(origin.db_path, molecule_ids=ids))
            assert job.status == "completed", repr(job.error)
            assert drain_import_stats(stats) == outcome
        target = runtime.workspace.project_db
        found = StrataMoleculeStore(target).iter_records(role_mask_any=ROLE_RECEPTOR)
        assert [r.name for r in found] == ["1abc", "2xyz"]
        assert len(BindingSiteStore(target).list()) == len(ReceptorPrepStore(target).list()) == 1
        assert len(ComplexStore(target).list()) == 1


def test_deleting_a_library_receptor_takes_its_sites_preparations_and_complexes(tmp_path, catalog):
    from amdockvs.project.libraries import LibraryContents

    with ExitStack() as stack:
        origin, ids = _origin(tmp_path, stack)
        row = create_ligand_library("targets", "amdockvs.receptors", catalog=catalog)
        export_receptors(origin, row.path, catalog=catalog)
        contents = LibraryContents(row.path, catalog=catalog)
        assert contents.groups() is None  # receptors keep no sets
        total, rows = contents.entries(text="", group=None, offset=0, limit=10)
        assert total == 2 and [name for _id, name in rows] == ["1abc", "2xyz"]  # no reference ligand
        contents.delete([rows[0][0]])
        library = ProjectStore.open_readonly(ProjectStore.resolve_db_path(row.path))
        stack.callback(library.dispose)
        assert [r.name for r in StrataMoleculeStore(library).iter_records()] == ["2xyz"]
        assert not BindingSiteStore(library).list() and not ReceptorPrepStore(library).list()
        assert not ComplexStore(library).list_records()
