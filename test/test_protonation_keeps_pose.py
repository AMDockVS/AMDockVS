"""Protonation keeps the ligand's pose and stereo: Dimorphite and pKasso only see a SMILES.

What they return has no coordinates, so a 3D ligand came back as a flat 2D drawing, and pKasso
drops the chirality beside a group it ionizes even from a SMILES that states it.
"""
from __future__ import annotations

import numpy as np
import pytest

Chem = pytest.importorskip("rdkit.Chem")

TRYPTOPHAN = "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O"
LIGANDS = [
    TRYPTOPHAN,
    TRYPTOPHAN.replace("@@", "@"),
    "C[C@H](N)C(=O)NC[C@@H](O)c1ccccc1",
    "C/C=C\\CN",
    "OC(=O)CC(N)C(=O)O",
]


def _embedded(smiles: str, *, hydrogens: bool = False):
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol if hydrogens else Chem.RemoveHs(mol)


def _heavy_positions(mol):
    conformer = mol.GetConformer()
    return np.array([list(conformer.GetAtomPosition(atom.GetIdx()))
                     for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1])


def _run(method: str, mol):
    from amdockvs.chemistry.protonation import protonate_molecule_batch
    from amdockvs.integrations.envs import protonation_tool_status

    params = {"ph": 7.4, "model": "molgpka", "threads": 1}
    if method == "pkasso":
        status = protonation_tool_status(None, method)
        if not status.installed:
            pytest.skip(f"pkasso is not installed here: {status.message}")
        params["tool_command"] = str(status.command)
    return protonate_molecule_batch([(1, mol)], method=method, params=params)[1]


@pytest.mark.parametrize("hydrogens", [False, True], ids=["heavy", "with-hs"])
@pytest.mark.parametrize("smiles", LIGANDS)
def test_dimorphite_keeps_the_pose(smiles, hydrogens):
    source = _embedded(smiles, hydrogens=hydrogens)

    result = _run("dimorphite", source)

    assert result.GetConformer().Is3D()
    assert np.allclose(_heavy_positions(result), _heavy_positions(source))
    assert _unionized(result) == Chem.CanonSmiles(smiles)
    assert not any(atom.GetTotalNumHs() for atom in result.GetAtoms())  # every H is an atom


@pytest.mark.parametrize("smiles", LIGANDS[:2])
def test_pkasso_keeps_the_pose_and_the_enantiomer(smiles):
    source = _embedded(smiles)

    result = _run("pkasso", source)

    assert result.GetConformer().Is3D()
    assert np.allclose(_heavy_positions(result), _heavy_positions(source))
    assert _unionized(result) == Chem.CanonSmiles(smiles)


@pytest.mark.parametrize("method", ["dimorphite", "pkasso"])
def test_a_ligand_without_coordinates_keeps_its_stereo(method):
    """A SMILES library: no pose to keep, and pKasso alone would return this one flat."""
    result = _run(method, Chem.MolFromSmiles(LIGANDS[2]))

    assert result.GetNumConformers() == 0
    assert _unionized(result) == Chem.CanonSmiles(LIGANDS[2])


@pytest.mark.parametrize("flat", [False, True], ids=["no-coordinates", "2d-drawing"])
def test_dimorphite_carries_nothing_for_a_ligand_without_a_pose(monkeypatch, flat):
    """A screening library pays per ligand, and Dimorphite alone already keeps the stereo."""
    from rdkit.Chem import AllChem

    from amdockvs.chemistry import protonation

    monkeypatch.setattr(protonation, "_onto_input_atoms", lambda *_args: pytest.fail("no pose to carry"))
    source = Chem.MolFromSmiles(LIGANDS[2])
    if flat:
        AllChem.Compute2DCoords(source)

    assert _unionized(_run("dimorphite", source)) == Chem.CanonSmiles(LIGANDS[2])


def _unionized(mol) -> str:
    from rdkit.Chem.MolStandardize import rdMolStandardize

    return Chem.MolToSmiles(rdMolStandardize.Uncharger().uncharge(Chem.RemoveHs(mol)))


def test_the_tools_state_lands_on_the_right_atoms():
    """Which of two like oxygens or nitrogens is charged is the tool's answer, kept exactly."""
    from amdockvs.chemistry.protonation import _onto_input_atoms

    source = _embedded("OC(=O)CCNCC(=O)N")
    tool = Chem.AddHs(Chem.MolFromSmiles("NC(=O)C[NH2+]CCC([O-])=O"))

    result = _onto_input_atoms(source, tool)

    assert result is not tool
    assert [atom.GetAtomicNum() for atom in result.GetAtoms()] == [atom.GetAtomicNum() for atom in source.GetAtoms()]
    assert {atom.GetIdx(): atom.GetFormalCharge() for atom in result.GetAtoms() if atom.GetFormalCharge()} == {0: -1, 5: 1}


def test_another_tautomer_takes_the_pose_and_loses_the_center_it_flattened():
    from amdockvs.chemistry.protonation import _onto_input_atoms

    source = _embedded("C[C@H](C(C)=O)c1ccccc1")
    result = _onto_input_atoms(source, Chem.MolFromSmiles("CC(=C(C)O)c1ccccc1"))

    assert np.allclose(_heavy_positions(result), _heavy_positions(source))
    assert Chem.MolToSmiles(result, isomericSmiles=False) == Chem.CanonSmiles("CC(=C(C)O)c1ccccc1")
    assert "@" not in Chem.MolToSmiles(result)


@pytest.mark.parametrize("other", ["CCO", "CCCN"])
def test_a_tool_that_returns_other_atoms_is_left_as_it_came(other):
    from amdockvs.chemistry.protonation import _onto_input_atoms

    answer = Chem.MolFromSmiles(other)
    assert _onto_input_atoms(_embedded("CCCO"), answer) is answer


def test_build_reports_a_protonated_3d_ligand_as_3d():
    from amdockvs.chemistry.service import transform_ligand_rows

    source = Chem.MolToMolBlock(_embedded(TRYPTOPHAN)).encode()
    result = transform_ligand_rows(
        operations="protonate", rows=[{"id": 1, "structure": source, "structure_kind": "sdf"}],
        params={"method": "dimorphite", "ph": 7.4},
    )

    assert result["failures"] == []
    assert result["updates"][0]["state"]["has_3d"] is True
