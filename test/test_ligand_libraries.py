from contextlib import ExitStack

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
        assert export_ligands(origin, row.path, molecule_ids=ids[1:], catalog=catalog) == 2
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
