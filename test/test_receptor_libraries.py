"""Receptors to a library and back: the structure, its binding sites and docking preparations."""
from contextlib import ExitStack

import pytest
from ms_flow.api import ProjectStore
from ms_flow.core.database import MasterDB

from amdockvs.project.interchange import import_project_receptors
from amdockvs.project.libraries import create_ligand_library, export_receptors
from amdockvs.project.molecule_schema import ROLE_RECEPTOR
from amdockvs.project.storage import open_strata_storage
from amdockvs.project.strata_store import BindingSiteStore, BlobStore, ReceptorPrepStore, StrataMoleculeStore

PDB = b"".join(b"ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n" % (i, i, i * 3.8, 0, 0)
               for i in range(1, 6)) + b"END\n"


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
    molecules.append([{"name": "ligand", "format": "smi", "record": b"CCO"}])
    ids = molecules.append([{"name": name, "format": "pdb", "record": PDB} for name in ("1abc", "2xyz")],
                           molecule_type="protein", role_mask=ROLE_RECEPTOR)
    site = BindingSiteStore(origin).upsert([{"molecule_id": ids[0], "site_id": "p1", "name": "pocket 1",
                                             "center_x": 1.0, "center_y": 2.0, "center_z": 3.0,
                                             "size_x": 20.0, "size_y": 20.0, "size_z": 20.0,
                                             "flex_residues": ["A:ALA:2"]}])[0]
    rigid, = BlobStore(origin).put([(b"rigid pdbqt", "pdbqt", "prepared")])
    ReceptorPrepStore(origin).upsert([{"receptor_molecule_id": ids[0], "family": "ad4", "binding_site_id": site,
                                       "rigid_payload_id": rigid}])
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
