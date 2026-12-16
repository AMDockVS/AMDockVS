from contextlib import ExitStack

import pytest
from ms_flow.api import ProjectStore
from ms_flow.strata import ContainerReferences
from sqlalchemy.exc import OperationalError

from amdockvs.chemistry.structures import molecule_structure
from amdockvs.core.payloads import read_placed
from amdockvs.docking.repository import with_input_references
from amdockvs.project.interchange import import_project_ligands
from amdockvs.project.storage import open_strata_storage
from amdockvs.project.strata_store import DockingResultStore, LigandPrepStore, StrataMoleculeStore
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
        assert runtime.loader.import_project_ligands(origin.db_path, mode="reference", molecule_ids=[mid]) == 1
        project = runtime.workspace.project_db
        row = next(StrataMoleculeStore(project).iter_molecules())
        assert row["name"] == "source"
        assert molecule_structure(project, row) == (b"CCO", "smi")
