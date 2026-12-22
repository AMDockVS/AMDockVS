"""A cocrystal ligand with an aromatic NH keeps its rings when the PDB lists no hydrogens.

Serotonin (SRO) came out of every protonation tool as a saturated ring system: its CCD component
was found, did not kekulize without the indole H, and the reader fell back to all single bonds.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import pytest

Chem = pytest.importorskip("rdkit.Chem")
gemmi = pytest.importorskip("gemmi")

DATA = Path(__file__).parent / "data"
SEROTONIN = "NCCc1c[nH]c2ccc(O)cc12"


@pytest.fixture(autouse=True)
def ccd_cache(tmp_path, monkeypatch):
    cache = tmp_path / "ccd"
    cache.mkdir()
    for source in DATA.glob("ccd_component_*.cif"):
        shutil.copy(source, cache / f"{source.stem.removeprefix('ccd_component_')}.cif")
    monkeypatch.setenv("AMDOCK_CCD_CACHE", str(cache))
    monkeypatch.setenv("AMDOCK_OFFLINE", "1")


def _deposited_pdb(code: str, path: Path, *, without: str = "") -> Path:
    """The component's heavy atoms as a PDB, with no hydrogens and no CONECT."""
    block = gemmi.cif.read(str(DATA / f"ccd_component_{code}.cif")).sole_block()
    structure = gemmi.Structure()
    structure.add_model(gemmi.make_structure_from_chemcomp_block(block)[0])
    structure.remove_hydrogens()
    if without:
        structure[0][0][0].remove_atom(without, "\0")
    structure.write_pdb(str(path))
    assert "CONECT" not in path.read_text()
    return path


@pytest.mark.parametrize("code,smiles", [
    ("SRO", SEROTONIN),
    ("FTR", "NC(Cc1c[nH]c2ccc(F)cc12)C(=O)O"),
    ("LIG", "c1ccc2c(c1)Cc1c-2n[nH]c1-c1ccncc1"),
    ("GD9", "CS(=O)(=O)N1CCN(Cc2cc3nc(-c4cccc5[nH]ncc45)nc(N4CCOCC4)c3s2)CC1"),
    ("ORO", "O=C(O)c1cc(=O)[nH]c(=O)[nH]1"),
    # Drawn with charged ring nitrogens: reads only as aromatic bonds, never as single/double.
    ("JZ8", "Cc1cc(Nc2ccc3ccccc3c2)n2ncnc2n1"),
])
def test_read_mol_keeps_the_rings_of_a_pdb_without_hydrogens(tmp_path, code, smiles):
    from amdockvs.io.formats import read_mol

    mol = read_mol(_deposited_pdb(code, tmp_path / "ligand.pdb"))

    assert Chem.MolToSmiles(mol, isomericSmiles=False) == Chem.CanonSmiles(smiles)
    assert mol.GetConformer().Is3D()


def test_an_unresolved_ring_atom_is_still_refused(tmp_path):
    """Without CH2 the benzene is an open chain, which sanitizes as single/double bonds."""
    from amdockvs.io.ccd_bonds import ligand_with_ccd_bonds

    path = _deposited_pdb("SRO", tmp_path / "ligand.pdb", without="CH2")
    assert "CH2" not in path.read_text()
    assert ligand_with_ccd_bonds(path) is None


def test_a_retry_that_leaves_loose_pieces_is_refused(tmp_path):
    """Another component under the same atom names: enough bonds match, but not into one molecule."""
    from amdockvs.io.ccd_bonds import ligand_from_cif

    path = _deposited_pdb("SRO", tmp_path / "ligand.pdb")
    lines = path.read_text().splitlines()
    atoms = [i for i, line in enumerate(lines) if line.startswith(("ATOM", "HETATM"))]
    oxygen = next(i for i in atoms if lines[i][12:16].strip() == "OH")
    lines[oxygen] = lines[oxygen][:12] + " O9 " + lines[oxygen][16:]  # no bond names it
    path.write_text("\n".join(lines) + "\n")

    assert ligand_from_cif(DATA / "ccd_component_SRO.cif", path, "SRO") is None


@pytest.mark.parametrize("method", ["dimorphite", "explicit_hs", "openbabel", "pkasso"])
@pytest.mark.parametrize("with_3d", [False, True], ids=["protonate", "protonate+3d"])
def test_build_keeps_serotonin_aromatic(tmp_path, method, with_3d):
    from amdockvs.chemistry.service import transform_ligand_rows
    from amdockvs.integrations.envs import protonation_tool_status

    params = {"method": method, "ph": 7.4, "model": "molgpka", "threads": 1}
    if method in {"openbabel", "pkasso"}:
        status = protonation_tool_status(None, method)
        if not status.installed:
            pytest.skip(f"{method} is not installed here: {status.message}")
        params["tool_command"] = str(status.command)
    data = _deposited_pdb("SRO", tmp_path / "ligand.pdb").read_bytes()

    result = transform_ligand_rows(
        operations=[("protonate", params), *([("generate_3d", {})] if with_3d else [])],
        rows=[{"id": 1, "structure": data, "structure_kind": "pdb"}],
    )

    assert result["failures"] == []
    [update] = result["updates"]
    mol = Chem.MolFromMolBlock(update["current_payload_id"].data.decode(), removeHs=False)
    assert update["descriptors"]["aromatic_ring_count"] == 2
    # The skeleton, whatever charges the tool gave it.
    heavy = Chem.RemoveHs(mol)
    assert heavy.HasSubstructMatch(Chem.MolFromSmarts("NCCc1c[nH]c2ccc(O)cc12"))
    assert not with_3d or update["state"]["has_3d"]
