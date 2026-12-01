from __future__ import annotations

from typing import Any

from sqlalchemy import UniqueConstraint, JSON
from sqlmodel import SQLModel, Field

from amdockvs.models.codes import code_field

from amdockvs.core.constants import (
    TABLE_MOLECULE_SET_MEMBERS,
    TABLE_MOLECULE_SETS,
    TABLE_MOLECULES,
)
# Centralised vocabulary - re-exported so existing imports keep working.
from amdockvs.core.vocab import SetPurpose


# ---------------------------------------------------------------------------
# MoleculeSet
# ---------------------------------------------------------------------------

class MoleculeSet(SQLModel, table=True):
    __tablename__ = TABLE_MOLECULE_SETS

    id: int | None = Field(default=None, primary_key=True)
    name: str      = Field(index=True)
    purpose: str   = code_field("set_purpose", SetPurpose.CUSTOM)
    description: str = Field(default="")


# ---------------------------------------------------------------------------
# MoleculeSetMember
# ---------------------------------------------------------------------------

class MoleculeSetMember(SQLModel):
    """Strata DTO for membership of a molecule in a set (stored in Arrow IPC set sidecars)."""

    __tablename__ = TABLE_MOLECULE_SET_MEMBERS

    id: int | None   = Field(default=None)
    molecule_id: int = Field()
    set_id: int      = Field()

    is_grid_reference:    bool = Field(default=False)
    use_as_pharmacophore: bool = Field(default=False)
    use_as_substructure:  bool = Field(default=False)


    @classmethod
    def build_row(
        cls,
        *,
        molecule_id: int,
        set_id: int,
        is_grid_reference: bool = False,
        crystal_pose_path: str = "",
        use_as_pharmacophore: bool = False,
        use_as_substructure: bool = False,
    ) -> dict[str, Any]:
        return {
            "molecule_id":          molecule_id,
            "set_id":               set_id,
            "is_grid_reference":    is_grid_reference,
            "crystal_pose_path":    crystal_pose_path,
            "use_as_pharmacophore": use_as_pharmacophore,
            "use_as_substructure":  use_as_substructure,
        }


# Temporary compatibility aliases while consumers migrate to the new set schema.
SetRecord = MoleculeSet
SetItemRecord = MoleculeSetMember
