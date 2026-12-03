"""Presence and count checks over the project's Strata molecule containers."""

from __future__ import annotations

from ms_flow.core.data import catalog
from ms_flow.query import QuerySpec

from amdockvs.core.constants import TABLE_MOLECULES
from amdockvs.core.vocab import MoleculeType, MoleculeUsageClass


# The screening library: general-purpose small molecules in ligand role. Receptors, reference
# ligands (cocrystals) and QSAR training sets are *not* this.
GENERAL_LIGAND_FILTERS = {
    "is_ligand": True,
    "usage_class": MoleculeUsageClass.GENERAL,
    "molecule_type": MoleculeType.SMALL_MOLECULE,
}

def general_ligand_count(project_db) -> int:
    """How many screening ligands are in the project's Strata molecule containers."""
    from amdockvs.project.strata_query import strata_count

    return strata_count(
        project_db,
        QuerySpec(table=TABLE_MOLECULES, fields=("id",), filters=dict(GENERAL_LIGAND_FILTERS)),
    )


def has_ligand_rows(project_db) -> bool:
    """Is any live ligand present in the Strata molecule containers?"""
    return _has_row(project_db, "is_ligand")


def has_receptor_rows(project_db) -> bool:
    """Is any live receptor present in the Strata molecule containers?"""
    return _has_row(project_db, "is_receptor")


def _has_row(project_db, role: str) -> bool:
    from amdockvs.project.strata_store import (
        MOLECULE_COLLECTIONS,
        ROLE_LIGAND,
        ROLE_RECEPTOR,
        StrataMoleculeStore,
    )

    mask = ROLE_LIGAND if role == "is_ligand" else ROLE_RECEPTOR
    # O(1) container-level bitmask check first
    has_candidate = False
    for col_name, _ in MOLECULE_COLLECTIONS.values():
        ver = catalog.active_version_id(project_db, col_name)
        if ver is None:
            continue
        if any(
            True
            for _ in catalog.files(
                project_db,
                catalog.shard_spec(role=col_name, generation_id=ver),
                role_mask_any=mask,
            )
        ):
            has_candidate = True
            break
    if not has_candidate:
        return False
    return next(
        StrataMoleculeStore(project_db).iter_molecules(
            role_mask_any=mask, include_excluded=False, columns=("id",)
        ),
        None,
    ) is not None


__all__ = [
    "GENERAL_LIGAND_FILTERS",
    "general_ligand_count",
    "has_ligand_rows",
    "has_receptor_rows",
]
