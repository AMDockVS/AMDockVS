from __future__ import annotations

from datetime import datetime
from typing import Any

from sqlalchemy import DateTime, JSON, UniqueConstraint, Index
from sqlmodel import SQLModel, Field

from amdockvs.models.codes import code_field

from amdockvs.core.constants import (
    TABLE_CLUSTERING_RESULTS,
    TABLE_CLUSTERING_RUNS,
    TABLE_COLLECTIONS,
    TABLE_MOLECULES,
)
# Centralised vocabulary - re-exported so existing imports keep working.
from amdockvs.core.rows import clustering_rows
from amdockvs.core.vocab import ClusteringMethod, SimilarityMethod


# ---------------------------------------------------------------------------
# ClusteringResult
# ---------------------------------------------------------------------------

class ClusteringResult(SQLModel):
    """Strata DTO for a molecule's cluster assignment (stored in Strata snapshots)."""

    __tablename__ = TABLE_CLUSTERING_RESULTS

    id: int | None = Field(default=None)
    molecule_id: int = Field()
    cluster_run_id: str = Field()
    cluster_id: int = Field()
    is_centroid: bool = Field(default=False)
    method: str = Field(default=ClusteringMethod.BUTINA)
    fp_type: str = Field(default="")

    build_rows = staticmethod(clustering_rows)


class ClusteringRun(SQLModel, table=True):
    """Compact summary of a saved (applied) clustering run — the durable traceability record.

    The per-point graph data (2-D PCA coords + cluster/centroid flags) lives in a Strata collection
    (``output_collection_id``) / snapshot at ``snapshot_path``, NOT kept in SQLite.
    """

    __tablename__ = TABLE_CLUSTERING_RUNS

    id: int | None = Field(default=None, primary_key=True)
    run_id: str = Field(index=True)  # uuid
    created_at: datetime = Field(default_factory=datetime.now, sa_type=DateTime)
    method: str = code_field("clustering_method")
    threshold: float = Field(default=0.0)
    scope_label: str = Field(default="")     # e.g. "General", "Reference", "Set #3"
    fp_radius: int = Field(default=2)
    fp_nbits: int = Field(default=2048)
    n_molecules: int = Field(default=0)
    n_clusters: int = Field(default=0)
    n_reps: int = Field(default=0)
    snapshot_path: str = Field(default="")   # Arrow IPC snapshot / Strata path
    output_collection_id: int | None = Field(default=None, foreign_key=f"{TABLE_COLLECTIONS}.id", index=True)
    evr: list = Field(default_factory=list, sa_type=JSON)           # [pc1_var, pc2_var] for axis labels
    # ponytail: no longer written (sizes come from the run's Strata rows); kept so a project made
    # before inserts into its NOT NULL column.
    cluster_stats: list = Field(default_factory=list, sa_type=JSON)
