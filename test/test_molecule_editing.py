"""The 2D editor's result: unchanged compound -> None, 2D stays 2D, 3D comes back where it was."""
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from amdockvs.molecules.editing import edited_structure


def _phenol_3d():
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1O"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    return mol


def _flat(mol):
    """What Ketcher hands back: the same atoms, drawn flat."""
    flat = Chem.Mol(mol)
    AllChem.Compute2DCoords(flat)
    return flat


def test_same_compound_is_no_edit():
    original = _phenol_3d()
    assert edited_structure(Chem.MolToMolBlock(_flat(original)), original) is None


def test_2d_edit_stays_2d():
    drawn = Chem.MolFromSmiles("c1ccccc1N")
    AllChem.Compute2DCoords(drawn)
    original = Chem.MolFromSmiles("c1ccccc1O")
    AllChem.Compute2DCoords(original)
    edited = edited_structure(Chem.MolToMolBlock(drawn), original)
    assert Chem.MolToSmiles(edited) == "Nc1ccccc1"
    assert not edited.GetConformer().Is3D()



def test_2d_edit_gives_drawn_atoms_explicit_hs_like_the_rest():
    original = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1C"))
    AllChem.Compute2DCoords(original)
    drawn = Chem.RWMol(original)
    oxygen = drawn.AddAtom(Chem.Atom(8))  # what Ketcher returns for a drawn "OH": the H implicit
    drawn.AddBond(0, oxygen, Chem.BondType.SINGLE)
    drawn.RemoveAtom(next(a.GetIdx() for a in drawn.GetAtomWithIdx(0).GetNeighbors() if a.GetAtomicNum() == 1))
    drawn = drawn.GetMol()
    Chem.SanitizeMol(drawn)
    AllChem.Compute2DCoords(drawn)
    edited = edited_structure(Chem.MolToMolBlock(drawn), original)
    assert all(atom.GetNumImplicitHs() == 0 for atom in edited.GetAtoms())
    assert not edited.GetConformer().Is3D()

def test_3d_edit_keeps_the_untouched_atoms_in_place():
    original = _phenol_3d()
    drawn = Chem.RWMol(Chem.RemoveHs(_flat(original)))
    oxygen = next(a.GetIdx() for a in drawn.GetAtoms() if a.GetSymbol() == "O")
    carbon = drawn.AddAtom(Chem.Atom(6))  # phenol -> anisole, drawn flat
    drawn.AddBond(oxygen, carbon, Chem.BondType.SINGLE)
    edited = edited_structure(Chem.MolToMolBlock(drawn), original)
    assert Chem.MolToSmiles(Chem.RemoveHs(edited)) == "COc1ccccc1"
    assert edited.GetNumAtoms() > edited.GetNumHeavyAtoms()  # the original had explicit Hs
    reference = Chem.RemoveHs(original).GetConformer().GetPositions()
    moved = Chem.RemoveHs(edited).GetConformer().GetPositions()[:7]  # ring + O keep their indices
    assert np.sqrt(((moved - reference) ** 2).sum(axis=1).mean()) < 0.3


if __name__ == "__main__":
    test_same_compound_is_no_edit()
    test_2d_edit_stays_2d()
    test_3d_edit_keeps_the_untouched_atoms_in_place()
    print("OK")


def _project(tmp_path, monkeypatch):
    """A one-ligand project (real ProjectStore, structure in `StructureStore`) with an activity."""
    from types import SimpleNamespace

    from ms_flow.core.database.project import ProjectStore
    from strata_seed import seed_structure, strata_add

    from amdockvs.models import LigandActivity, MoleculeRecord
    from amdockvs.molecules.api import MoleculeAPI

    db = ProjectStore.open_at(tmp_path / "project.db")
    imported = Chem.MolToMolBlock(_phenol_3d()).encode()
    mol = strata_add(db, MoleculeRecord(name="phenol", is_ligand=True, molecule_type="small_molecule"))
    assert mol.id == 1
    seed_structure(db, mol.id, imported, slot="stored")
    seed_structure(db, mol.id, imported)
    strata_add(db, LigandActivity(molecule_id=mol.id, value=5.0))
    runtime = SimpleNamespace(workspace=SimpleNamespace(project_db=db), _require_active_project=lambda: None)
    return MoleculeAPI(runtime), Chem.MolToMolBlock(_flat(Chem.AddHs(Chem.MolFromSmiles("c1ccccc1N")))), imported


def _slots(api, molecule_id):
    """(stored, current) bytes of a molecule (`StructureStore`), None for an empty slot."""
    from amdockvs.project.strata_store import StructureStore

    store = StructureStore(api.runtime.workspace.project_db)
    return tuple(store.read([molecule_id], slot).get(molecule_id, (None,))[0] for slot in ("stored", "current"))


def _smiles_of(api, molecule_id):
    return Chem.MolToSmiles(Chem.RemoveHs(Chem.MolFromMolBlock(api.molblock(molecule_id), removeHs=False)))


def test_edit_a_copy_leaves_the_molecule_and_its_activity(tmp_path, monkeypatch):
    api, drawn, imported = _project(tmp_path, monkeypatch)
    assert api.dependents(1) == {"activities": 1}
    new_id = api.edit(1, drawn, copy=True)
    assert new_id != 1
    assert _slots(api, 1) == (imported, imported) and api.dependents(1) == {"activities": 1}
    copy = api.get(new_id)
    assert copy.name == "phenol (edited)" and api.dependents(new_id) == {}
    stored, current = _slots(api, new_id)
    assert stored != imported and current is None  # the copy is born with the edit as its import
    assert _smiles_of(api, new_id) == "Nc1ccccc1" and _smiles_of(api, 1) == "Oc1ccccc1"


def test_replacing_drops_the_activity_and_keeps_the_original(tmp_path, monkeypatch):
    api, drawn, imported = _project(tmp_path, monkeypatch)
    assert api.edit(1, drawn) == 1
    stored, current = _slots(api, 1)
    assert stored == imported and current != imported
    assert api.dependents(1) == {}
    assert _smiles_of(api, 1) == "Nc1ccccc1"


@pytest.mark.parametrize("copy", [True, False])
def test_edit_clears_results_only_when_replacing(tmp_path, monkeypatch, copy):
    from strata_seed import strata_add

    from amdockvs.models import DockingResultRecord, DockingRun, FingerprintRecord, MoleculeRecord
    from amdockvs.project.strata_store import DockingResultStore, FingerprintStore

    api, drawn, imported = _project(tmp_path, monkeypatch)
    db = api.runtime.workspace.project_db
    rec = strata_add(db, MoleculeRecord(name="receptor", is_receptor=True))
    strata_add(
        db,
        DockingRun(id=1, engine="vina"),
        DockingResultRecord(receptor_molecule_id=rec.id, ligand_molecule_id=1, docking_run_id=1),
        FingerprintRecord(molecule_id=1, fp_type="morgan", fp_binary=b"fingerprint"),
    )

    # Reading for the editor and applying the same compound leave all results intact.
    assert api.edit(1, api.molblock(1)) is None
    assert api.dependents(1) == {"activities": 1, "docking results": 1}
    edited_id = api.edit(1, drawn, copy=copy)
    assert (edited_id != 1) is copy
    assert len(DockingResultStore(db).list()) == int(copy)
    assert len(FingerprintStore(db).list()) == int(copy)
    assert _slots(api, 1)[0] == imported
    assert api.dependents(1) == ({"activities": 1, "docking results": 1} if copy else {})


def test_editing_again_replaces_the_earlier_edit_but_never_the_import(tmp_path, monkeypatch):
    api, drawn, imported = _project(tmp_path, monkeypatch)
    api.edit(1, drawn)
    first = _slots(api, 1)[1]
    other = Chem.MolToMolBlock(_flat(Chem.AddHs(Chem.MolFromSmiles("c1ccccc1Cl"))))
    api.edit(1, other)

    stored, current = _slots(api, 1)
    assert stored == imported and current not in (first, imported)
    assert _smiles_of(api, 1) == "Clc1ccccc1"


def test_select_fragment_cuts_it_from_the_original_and_keeps_the_activity(tmp_path, monkeypatch):
    from strata_seed import strata_update_molecule

    from amdockvs.molecules.fragments import ligand_fragments
    from amdockvs.project.strata_store import ActivityStore, MoleculeRepresentationStore

    api, _drawn, imported = _project(tmp_path, monkeypatch)
    db = api.runtime.workspace.project_db
    salt = Chem.AddHs(Chem.MolFromSmiles("Oc1ccccc1.CC(=O)O"))
    salted = Chem.MolToMolBlock(salt).encode()
    fragmentation, _mols = ligand_fragments(salt)
    strata_update_molecule(
        db, 1, stored_structure=(salted, "sdf"), current_structure=(salted, "sdf"),
        extra_data={"fragmentation": fragmentation},
    )

    other = next(c for c in fragmentation["components"] if c["fragment_index"] != fragmentation["selected_fragment_index"])
    row = api.select_fragment(1, other["fragment_index"])

    stored, current = _slots(api, 1)
    assert stored == salted and current != salted
    smiles = MoleculeRepresentationStore(db).list(molecule_id=1, repr_type="smiles_canonical")[0]["value"]
    assert smiles == other["smiles"] == "CC(=O)O"
    assert row.extra_data["fragmentation"]["selected_fragment_index"] == other["fragment_index"]
    assert len(ActivityStore(db).list()) == 1  # measured on the imported compound
