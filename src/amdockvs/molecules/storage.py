"""Presence and count checks over the project's Strata molecule containers."""

from __future__ import annotations

from ms_flow.strata import Table
from ms_flow.query import QuerySpec

from amdockvs.core.constants import TABLE_MOLECULES
from amdockvs.core.vocab import MoleculeType, MoleculeUsageClass
from amdockvs.project.molecule_schema import MOLECULE_COLLECTIONS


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


def catalog_molecule_count(project_db) -> int:
    """Size of the active molecule containers, including rows hidden by state overlays."""
    return sum(Table.versioned(project_db, role).count() for role, _ in MOLECULE_COLLECTIONS.values())


def has_ligand_rows(project_db) -> bool:
    """Is any live ligand present in the Strata molecule containers?"""
    return _has_row(project_db, "is_ligand")


def has_receptor_rows(project_db) -> bool:
    """Is any live receptor present in the Strata molecule containers?"""
    return _has_row(project_db, "is_receptor")


def _has_row(project_db, role: str) -> bool:
    from amdockvs.project.strata_store import (
        ROLE_LIGAND,
        ROLE_RECEPTOR,
        StrataMoleculeStore,
    )

    mask = ROLE_LIGAND if role == "is_ligand" else ROLE_RECEPTOR
    # O(1) container-level bitmask check first
    if not any(row for name, _ in MOLECULE_COLLECTIONS.values()
               for row in Table.versioned(project_db, name).files(role_mask_any=mask)):
        return False
    store = StrataMoleculeStore(project_db)
    return next(
        (batch for batch in store._molecule_batches(
            role_mask_any=mask, include_excluded=False, columns=("id",), batch_shards=1, derive_ro5=False,
        ) if batch.num_rows),
        None,
    ) is not None


__all__ = [
    "GENERAL_LIGAND_FILTERS",
    "catalog_molecule_count",
    "general_ligand_count",
    "has_ligand_rows",
    "has_receptor_rows",
]
