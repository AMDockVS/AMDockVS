"""What an `htpvs` project knows about a library it never materializes.

The shards themselves (path, id range, generation) are ms_flow's catalog
(`ms_flow.core.data.catalog`, table `ms_containers`: a row per container, a shard is a row group of
one); what is here is the domain around them.
Where a campaign's work went is the campaign's business (an ms_flow job in the journal), not a
table here: a campaign checksums the prepared files it sends itself (few big files, not one per
shard), so nothing here caches a digest a compaction would make stale.
"""

from __future__ import annotations

from sqlalchemy import UniqueConstraint
from sqlmodel import Field, SQLModel

from amdockvs.models.codes import code_field

from amdockvs.core.constants import (
    TABLE_DOCKING_RUNS,
    TABLE_SCREENING_TARGETS,
)
from amdockvs.core.vocab import TargetState


class ScreeningTarget(SQLModel):
    """Strata DTO for one receptor of one screening campaign."""

    __tablename__ = TABLE_SCREENING_TARGETS

    id: int | None = Field(default=None)
    docking_run_id: int = Field()
    receptor_molecule_id: int = Field(default=0)
    receptor_name: str = Field(default="")
    engine: str = Field(default="")
    ligands_total: int = Field(default=0)
    ligands_done: int = Field(default=0)
    hits: int = Field(default=0)
    imported: int = Field(default=0)
    state: str = Field(default=TargetState.SCHEDULED)
    state_keys: str = Field(default="")


__all__ = [
    "ScreeningTarget",
]
