from __future__ import annotations

from sqlalchemy import UniqueConstraint
from sqlmodel import Field, SQLModel, JSON

from amdockvs.core.constants import (
    TABLE_DESCRIPTOR_BLOCKS,
    TABLE_FINGERPRINTS,
    TABLE_MOLECULES,
    TABLE_PAYLOADS,
)
# Centralised vocabulary - re-exported so existing imports keep working.
from amdockvs.core.vocab import FingerprintType


class DescriptorBlockRecord(SQLModel):
    """Strata DTO for a named block of descriptors of one molecule."""

    __tablename__ = TABLE_DESCRIPTOR_BLOCKS

    id: int | None = Field(default=None)
    molecule_id: int = Field()
    block: str = Field()
    values_json: dict = Field(default_factory=dict)
    payload_id: int | None = Field(default=None)


class FingerprintRecord(SQLModel):
    """Strata DTO for a molecular fingerprint."""

    __tablename__ = TABLE_FINGERPRINTS

    id: int | None = Field(default=None)
    molecule_id: int = Field()

    fp_type: str = Field()
    nbits: int = Field(default=2048)
    radius: int | None = Field(default=None)

    fp_binary: bytes = Field(default=b"")
    payload_id: int | None = Field(default=None)

