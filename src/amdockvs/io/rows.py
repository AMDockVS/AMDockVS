"""Pure import core: decide whether a molecule gets in, and with what values. Writes nothing.

In goes a ``Mol`` (or a raw row) plus the import policy; out comes the decision and the row
fields. No file, no session: that is why a late rejection costs zero writes, and why the same
code serves a normal import, an HTP shard or a multi-step job.

Building the structure payloads of the row lives in ``io/transformers/rows.py`` and only
runs over what survives here.

    python -m amdockvs.io.rows   # runs the checks
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from amdockvs.chemistry.descriptors import calculate_basic_descriptors, canonical_smiles, inchikey
from amdockvs.chemistry.filtering import evaluate_small_molecule_filter_values, molecule_pains_matches
from amdockvs.chemistry.state import molecule_state_metadata
from amdockvs.io.import_stats import FILTERED_PROPERTY, NO_VALID_FRAGMENT
from amdockvs.io.payloads import ImportPrefilterPolicy
from amdockvs.core.rows import sanitize_molecule_extra_data
from amdockvs.core.vocab import MoleculeType, MoleculeUsageClass, ReprType
from amdockvs.molecules.fragments import largest_ligand_fragment, ligand_fragments, single_ligand_component

# Descriptor columns of a small molecule, computed on the structure it keeps.
FRAGMENT_PROPERTY_FIELDS = (
    "mw",
    "logp",
    "hbd",
    "hba",
    "tpsa",
    "rotatable_bonds",
    "fragment_count",
    "ring_count",
    "aromatic_ring_count",
    "hetero_atom_count",
    "heavy_atom_count",
    "formal_charge",
    "fraction_csp3",
)


@dataclass(frozen=True)
class LigandDecision:
    """What survived every filter, still in memory and without a single payload built. Only the
    kept structure is ever stored; the other components stay listed in ``metadata``."""

    kept_mol: Any
    metadata: dict[str, Any]
    filter_values: Any = None  # the criteria's report, so the row does not compute it again


def metadata_map_from_row(row: dict[str, Any]) -> dict[str, Any]:
    return sanitize_molecule_extra_data(row.get("extra_data"))


def active_small_molecule_criteria(prefilter: ImportPrefilterPolicy | None, molecule_kind: str):
    if prefilter is None or not prefilter.is_active():
        return None
    if not prefilter.applies_to(molecule_kind):
        return None
    return prefilter.to_criteria()


def small_molecule_filter_values(mol, *, molecule_kind: str, pains: bool = True, full=True):
    if str(molecule_kind or "").strip().lower() != MoleculeType.SMALL_MOLECULE:
        return None
    return evaluate_small_molecule_filter_values(mol, pains=pains, full=full)


def htp_mol_filter(prefilter: ImportPrefilterPolicy | None, molecule_kind: str, *, with_criteria: bool = True):
    """A ``passes(mol) -> bool`` predicate for HTP import filtering, evaluated on the in-memory
    mol BEFORE any payload or DB write so huge libraries are culled cheaply. None when inactive.
    Without `with_criteria` it leaves out what the criteria judge (a ligand row applies them)."""
    if prefilter is None or not prefilter.is_active() or not prefilter.applies_to(molecule_kind):
        return None
    if not with_criteria and not prefilter._htp_active():
        return None
    return prefilter.mol_filter(with_criteria=with_criteria)


def cull_mol(mol, batch):
    """The mol the pre-materialization cull should judge. For a small-molecule ligand that's
    the fragment import will actually keep — filtering the raw multi-fragment record double-
    counts rotatable bonds / heavy atoms and wrongly rejects a molecule split across fragments.
    """
    is_ligand_sm = (
        str(batch.primary_role or batch.kind).strip().lower() == "ligand"
        and str(batch.molecule_kind or "").strip().lower() == MoleculeType.SMALL_MOLECULE
    )
    return largest_ligand_fragment(mol) if is_ligand_sm else mol


def prep_ligand_mol(mol, prefilter: ImportPrefilterPolicy | None):
    """Run the opt-in prep steps (add Hs / gen 3D / canonical tautomer) on the kept fragment,
    in memory, before any payload is built so a later rejection costs nothing."""
    if prefilter is None or not prefilter.prep_active():
        return mol

    from amdockvs.chemistry.standardization import prepare_import_structure

    prepped, changed = prepare_import_structure(
        mol,
        add_hs=bool(prefilter.add_hs),
        gen_3d=bool(prefilter.gen_3d),
        canonical_tautomer=bool(prefilter.canonical_tautomer),
    )
    return prepped if changed else mol  # the same object tells the row its stored form still holds


def evaluate_ligand_mol(
    *,
    mol,
    metadata: dict[str, Any] | None,
    prefilter: ImportPrefilterPolicy | None = None,
    criteria=None,
    molecule_kind: str = "",
) -> tuple[LigandDecision | None, str | None]:
    """Everything that can reject the molecule, in memory: fragmentation, prep and criteria.

    Returns ``(decision, None)`` or ``(None, reason)``. Order matters: the optional prep runs on
    the fragment that will be stored and *before* the property gate, because the criteria have to
    judge the molecule that actually gets stored.
    """
    resolved_metadata = dict(metadata or {})
    if single_ligand_component(mol):
        # Nothing to choose and nothing worth listing: the parsed (sanitized) mol is what's kept.
        kept_mol = mol
    else:
        analysis = ligand_fragments(mol)
        if analysis is None or not analysis[0]["selected_fragment_index"]:
            return None, NO_VALID_FRAGMENT
        fragmentation, fragment_mols = analysis
        resolved_metadata["fragmentation"] = fragmentation
        kept_mol = fragment_mols[fragmentation["selected_fragment_index"]]

    kept_mol = prep_ligand_mol(kept_mol, prefilter)
    report = None
    if criteria is not None:
        # The cheap descriptors first: a molecule they reject never pays for logP or PAINS.
        report = small_molecule_filter_values(kept_mol, molecule_kind=molecule_kind, pains=False, full=False)
        if report is not None and not report.passes(criteria.cheap()):
            return None, FILTERED_PROPERTY
        deferred = criteria.deferred_fields()
        if report is not None and (criteria.needs_pains() or deferred):
            report = small_molecule_filter_values(kept_mol, molecule_kind=molecule_kind, pains=criteria.needs_pains(),
                                                  full=deferred)
            if not report.passes(criteria):
                return None, FILTERED_PROPERTY
    return LigandDecision(kept_mol=kept_mol, metadata=resolved_metadata, filter_values=report), None


def structure_fields(mol, values=None, *, full: bool = True, all_descriptors: bool | None = None) -> dict[str, Any]:
    """The molecule columns that describe a small molecule's current structure.

    Without `full` the PAINS alerts and the identity keys (canonical SMILES, InChIKey) stay None:
    they are ~80 % of the chemistry, and the descriptor job computes them when asked
    (`alerts=True`). Without `all_descriptors` (default: `full`) the costly descriptors stay None
    too and the descriptor job fills them. What `values` already has (an import filter asked for
    it) is kept.
    """
    all_descriptors = full if all_descriptors is None else all_descriptors
    descriptors = values.descriptors if values is not None else None
    if descriptors is None or (all_descriptors and descriptors.get("logp") is None):
        descriptors = calculate_basic_descriptors(mol, full=all_descriptors)
    pains = values.pains_matches if values is not None else None
    if full and pains is None:
        pains = molecule_pains_matches(mol)
    state = dict(molecule_state_metadata(mol).get("state") or {})
    return {
        "n_atoms": int(mol.GetNumAtoms() or 0),
        **{key: descriptors.get(key) for key in FRAGMENT_PROPERTY_FIELDS},
        "pains_matches": None if pains is None else list(pains),
        "has_3d": bool(state.get("has_3d")),
        "has_hs": bool(state.get("has_hs")),
        "conformer_count": int(state.get("conformer_count") or 0),
        **(identity_fields(mol) if full else {"canonical_smiles": None, "inchikey": None}),
    }


def identity_fields(mol) -> dict[str, Any]:
    return {"canonical_smiles": canonical_smiles(mol) or None, "inchikey": inchikey(mol) or None}


def identity_representations(fields: dict[str, Any], **owner: Any) -> list[dict[str, Any]]:
    """The `identity_fields` in `fields` as molecule_representations rows; `owner` is
    molecule_id= or molecule_ref=. The molecule table has no identity columns."""
    return [{**owner, "repr_type": repr_type, "value": fields[key]}
            for repr_type, key in ((ReprType.INCHI_KEY, "inchikey"), (ReprType.SMILES_CANONICAL, "canonical_smiles"))
            if fields.get(key)]


def ligand_row_fields(row: dict[str, Any], decision: LigandDecision, *, all_descriptors: bool = False) -> dict[str, Any]:
    """Dumps the decision onto the row. Mutates and returns `row`, as the original code did.

    A library (`general`) row gets the cheap fields only, plus every descriptor with
    `all_descriptors`; a curated one (reference, activity) gets everything, since it is few and
    its identity is what activities match on.
    """
    import json

    full = str(row.get("usage_class") or MoleculeUsageClass.GENERAL) != MoleculeUsageClass.GENERAL
    row.update(structure_fields(decision.kept_mol, decision.filter_values, full=full,
                                all_descriptors=full or all_descriptors))
    row["extra_data"] = decision.metadata
    row["metadata_json"] = json.dumps(decision.metadata, ensure_ascii=True)
    return row


__all__ = [
    "FRAGMENT_PROPERTY_FIELDS",
    "LigandDecision",
    "active_small_molecule_criteria",
    "cull_mol",
    "evaluate_ligand_mol",
    "htp_mol_filter",
    "identity_fields",
    "identity_representations",
    "ligand_row_fields",
    "metadata_map_from_row",
    "prep_ligand_mol",
    "small_molecule_filter_values",
    "structure_fields",
]
