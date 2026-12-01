from __future__ import annotations


from sqlalchemy import Index, JSON, UniqueConstraint
from sqlmodel import SQLModel, Field

from amdockvs.models.codes import code_field

from amdockvs.core.constants import (
    TABLE_PAYLOADS,
    TABLE_BINDING_SITES,
    TABLE_COMPLEXES,
    TABLE_LIGAND_ACTIVITIES,
    TABLE_MOLECULES,
)
from amdockvs.core.vocab import ComplexPurpose


class ComplexRecord(SQLModel):
    """Explicit receptor-ligand pair DTO backed by Strata ``complexes`` DeltaCollection."""

    __tablename__ = TABLE_COMPLEXES

    id: int | None = Field(default=None)
    name: str = Field(default="")

    receptor_molecule_id: int = Field()
    ligand_molecule_id: int = Field()
    reference_receptor_payload_id: int | None = Field(default=None)
    reference_ligand_payload_id: int | None = Field(default=None)

    binding_site_id: int | None = Field(default=None)
    activity_id: int | None = Field(default=None)

    purpose: str = Field(default=ComplexPurpose.REDOCKING)
    metadata_json: str = Field(default="{}")
