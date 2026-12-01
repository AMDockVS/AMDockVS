"""A ligand typed from its CCD component keeps the stereochemistry its coordinates show.

The reader built the molecule atom by atom and set no chiral tags, so every SMILES made from it
was flat and Build's 3D generation picked an enantiomer.
"""
from __future__ import annotations

from pathlib import Path

import pytest

Chem = pytest.importorskip("rdkit.Chem")

# 5-fluorotryptophan: an amino acid, so the protonation tools have something to do.
FTR = "N[C@@H](Cc1c[nH]c2ccc(F)cc12)C(=O)O"


def _component(bonds: str) -> str:
    rows = "\n".join(f"XXX {a} {b} {o} N" for a, b, o in (bond.split("-") for bond in bonds.split()))
    return ("data_XXX\nloop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n"
            f"_chem_comp_bond.value_order\n_chem_comp_bond.pdbx_aromatic_flag\n{rows}\n")


def _read(tmp_path: Path, smiles: str, *, seed: int = 7):
    """`smiles` embedded, written as a PDB without hydrogens and read back through a CCD entry."""
    from rdkit.Chem import AllChem

    from amdockvs.io.ccd_bonds import ligand_from_cif

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    mol = Chem.RemoveHs(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    names = []
    for atom in mol.GetAtoms():
        names.append(f"{atom.GetSymbol()}{atom.GetIdx() + 1}")
        atom.SetMonomerInfo(Chem.AtomPDBResidueInfo(f" {names[-1]:<3}", residueName="XXX", residueNumber=1,
                                                    chainId="A", isHeteroAtom=True))
    orders = {1.0: "SING", 2.0: "DOUB", 3.0: "TRIP"}
    bonds = " ".join(f"{names[b.GetBeginAtomIdx()]}-{names[b.GetEndAtomIdx()]}-{orders[b.GetBondTypeAsDouble()]}"
                     for b in mol.GetBonds())
    cif, pdb = tmp_path / "XXX.cif", tmp_path / "ligand.pdb"
    cif.write_text(_component(bonds))
    pdb.write_text(Chem.MolToPDBBlock(mol, flavor=2))
    return ligand_from_cif(cif, pdb, "XXX")


@pytest.mark.parametrize("smiles", [
    "C[C@H](N)C(=O)O",
    "C[C@@H](N)C(=O)O",
    FTR,
    "C[C@H](O)[C@@H](N)C(=O)O",
    "C/C=C/CO",
    "C/C=C\\CO",
    "C[S@](=O)c1ccccc1",  # a sulfoxide is a real stereocenter: one oxygen only
])
def test_the_reader_marks_the_stereo_of_the_coordinates(tmp_path, smiles):
    assert Chem.MolToSmiles(_read(tmp_path, smiles)) == Chem.CanonSmiles(smiles)


@pytest.mark.parametrize("smiles", ["COP(=O)(O)OCC", "CCP(=O)(O)OC"])
def test_a_phosphate_is_not_a_stereocenter(tmp_path, smiles):
    assert Chem.MolToSmiles(_read(tmp_path, smiles)) == Chem.CanonSmiles(smiles)


def test_an_acid_beside_a_stereocenter_leaves_it_alone(tmp_path):
    smiles = "CC[C@H](N)COP(=O)(O)OC"
    assert Chem.MolToSmiles(_read(tmp_path, smiles)) == Chem.CanonSmiles(smiles)


@pytest.mark.parametrize("smiles", [FTR, FTR.replace("@@", "@")])
@pytest.mark.parametrize("method", ["dimorphite", "explicit_hs", "openbabel"])
def test_build_keeps_the_enantiomer_through_3d(tmp_path, monkeypatch, method, smiles):
    """Both enantiomers: 3D generation from a flat molecule gives the same one for each.

    Not pKasso: the library itself drops the chirality of an atom beside a group it ionizes.
    """
    from amdockvs.chemistry import service
    from amdockvs.integrations.envs import protonation_tool_status

    params = {"method": method, "ph": 7.4}
    if method == "openbabel":
        status = protonation_tool_status(None, method)
        if not status.installed:
            pytest.skip(f"{method} is not installed here: {status.message}")
        params["tool_command"] = str(status.command)
    ligand = _read(tmp_path, smiles)
    monkeypatch.setattr(service, "load_ligand_mol", lambda *_args: ligand)

    result = service.transform_ligand_rows(
        operations=[("protonate", params), ("generate_3d", {})],
        rows=[{"id": 1, "structure": b"read above", "structure_kind": "pdb"}],
    )

    assert result["failures"] == []
    mol = Chem.MolFromMolBlock(result["updates"][0]["current_payload_id"].data.decode(), removeHs=False)
    Chem.AssignStereochemistryFrom3D(mol)
    heavy = Chem.RemoveHs(mol)
    for atom in heavy.GetAtoms():
        atom.SetFormalCharge(0)
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(1 if atom.GetIsAromatic() and atom.GetSymbol() == "N" else atom.GetNumExplicitHs()
                              if atom.GetSymbol() == "C" else 0)
    Chem.SanitizeMol(heavy)
    assert Chem.MolToSmiles(heavy) == Chem.CanonSmiles(smiles)
