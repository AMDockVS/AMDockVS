"""The import decision is pure: in goes a `Mol`, out comes the decision — without touching disk.

What is protected here and no import test covers: that a late rejection (the property gate,
which runs *after* the prep) still costs zero files written.
"""
from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from rdkit import Chem

from amdockvs.io.rows import active_small_molecule_criteria, evaluate_ligand_mol, ligand_row_fields
from amdockvs.io.import_stats import FILTERED_PROPERTY, NO_VALID_FRAGMENT
from amdockvs.io.payloads import ImportPrefilterPolicy
from amdockvs.models.molecules import MoleculeType


def test_a_salt_is_split_and_nothing_is_written(tmp_path):
    decision, reason = evaluate_ligand_mol(
        mol=Chem.MolFromSmiles("CCO.[Na+]"), metadata={}
    )
    assert reason is None and decision is not None
    assert Chem.MolToSmiles(decision.kept_mol) == "CCO"
    assert not any(tmp_path.rglob("*.sdf")), "evaluating must write nothing"

    row = ligand_row_fields({}, decision)
    assert "current_path" not in row and row["n_atoms"] == 3
    fragmentation = row["extra_data"]["fragmentation"]
    assert [c["smiles"] for c in fragmentation["components"]] == ["CCO", "[Na+]"]
    assert fragmentation["selected_fragment_index"] == 1
    assert row["canonical_smiles"] is None and row["pains_matches"] is None  # a library row: slim
    curated = ligand_row_fields({"usage_class": "reference"}, decision)
    assert curated["canonical_smiles"] == "CCO" and curated["inchikey"] == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    assert curated["pains_matches"] == []


def test_a_molecule_without_any_valid_fragment_is_rejected_with_a_reason(tmp_path):
    decision, reason = evaluate_ligand_mol(mol=Chem.MolFromSmiles(""), metadata={})
    assert decision is None and reason == NO_VALID_FRAGMENT


def test_a_late_property_rejection_still_costs_zero_files(tmp_path):
    strict = ImportPrefilterPolicy(max_heavy_atoms=1)
    decision, reason = evaluate_ligand_mol(
        mol=Chem.MolFromSmiles("CCO"),
        metadata={},
        prefilter=strict,
        criteria=active_small_molecule_criteria(strict, MoleculeType.SMALL_MOLECULE),
        molecule_kind=MoleculeType.SMALL_MOLECULE,
    )
    assert decision is None and reason == FILTERED_PROPERTY
    assert not any(tmp_path.rglob("*.sdf"))


def test_the_same_criteria_loosened_lets_the_same_molecule_through(tmp_path):
    loose = ImportPrefilterPolicy(max_heavy_atoms=50)
    decision, reason = evaluate_ligand_mol(
        mol=Chem.MolFromSmiles("CCO"),
        metadata={},
        prefilter=loose,
        criteria=active_small_molecule_criteria(loose, MoleculeType.SMALL_MOLECULE),
        molecule_kind=MoleculeType.SMALL_MOLECULE,
    )
    assert decision is not None and reason is None


def test_the_optional_prep_runs_before_the_gate_and_lands_in_the_row(tmp_path):
    decision, reason = evaluate_ligand_mol(
        mol=Chem.MolFromSmiles("CCO"),
        metadata={},
        prefilter=ImportPrefilterPolicy(add_hs=True),
    )
    assert reason is None and decision.kept_mol.GetNumAtoms() == 9
    assert ligand_row_fields({}, decision)["has_hs"] is True


def test_a_library_row_defers_the_costly_descriptors_unless_asked():
    decision, _ = evaluate_ligand_mol(mol=Chem.MolFromSmiles("CCOC(=O)c1ccccc1"), metadata={})
    slim = ligand_row_fields({}, decision)
    assert slim["mw"] > 0 and slim["tpsa"] > 0
    assert slim["logp"] is None and slim["hba"] is None and slim["rotatable_bonds"] is None
    for row in (ligand_row_fields({}, decision, all_descriptors=True), ligand_row_fields({"usage_class": "reference"}, decision)):
        assert row["logp"] is not None and row["hba"] == 2 and row["rotatable_bonds"] == 2


def test_the_gate_computes_only_the_deferred_descriptors_its_rules_read():
    policy = ImportPrefilterPolicy(max_rotatable_bonds=32)  # the UI default: must not pay for logP
    criteria = active_small_molecule_criteria(policy, MoleculeType.SMALL_MOLECULE)
    assert criteria.deferred_fields() == {"rotatable_bonds"} and not criteria.cheap().rules
    decision, _ = evaluate_ligand_mol(mol=Chem.MolFromSmiles("CCOC(=O)c1ccccc1"), metadata={}, prefilter=policy,
                                      criteria=criteria, molecule_kind=MoleculeType.SMALL_MOLECULE)
    descriptors = decision.filter_values.descriptors
    assert descriptors["rotatable_bonds"] == 2 and descriptors["logp"] is None
    assert decision.filter_values.ro5_violations is None
    ro5 = active_small_molecule_criteria(ImportPrefilterPolicy(require_ro5=True), MoleculeType.SMALL_MOLECULE)
    assert ro5.deferred_fields() == {"logp", "hba"}


def test_the_db_filter_skips_rows_without_the_descriptors_a_rule_reads():
    from sqlalchemy import and_
    from sqlalchemy.dialects import sqlite

    from amdockvs.molecules.filtering import evaluable

    ro5 = active_small_molecule_criteria(ImportPrefilterPolicy(require_ro5=True), MoleculeType.SMALL_MOLECULE)
    sql = str(and_(*evaluable(ro5)).compile(dialect=sqlite.dialect()))
    assert "logp IS NOT NULL" in sql and "hba IS NOT NULL" in sql and "rotatable_bonds" not in sql
