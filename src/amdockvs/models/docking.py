import operator
import sys
from datetime import datetime
from math import isfinite
from typing import Any

from sqlalchemy import DateTime, Index, JSON, UniqueConstraint
from sqlmodel import SQLModel, Field

from amdockvs.models.codes import code_field

from amdockvs.core.record_fields import DockingMetrics, DockingScore
from amdockvs.core.rows import binding_site_row, interaction_rows
from amdockvs.core.constants import (
    MIN_BOX_EDGE,
    TABLE_PAYLOADS,
    TABLE_BINDING_SITES,
    TABLE_COLLECTIONS,
    TABLE_DOCKING_RESULTS,
    TABLE_DOCKING_RUNS,
    TABLE_LIGAND_PREPS,
    TABLE_RECEPTOR_PREPS,
    TABLE_MOLECULES,
    TABLE_INTERACTION_RESULTS,
)
from amdockvs.core.vocab import BindingSiteSource


# ---------------------------------------------------------------------------
# BindingSite
# ---------------------------------------------------------------------------

def box_error(center, size, spacing: float | None = None) -> str | None:
    """Why a docking box is unusable (non-finite centre, an edge under MIN_BOX_EDGE, spacing <= 0), or None."""
    try:
        center, size = [float(v) for v in center], [float(v) for v in size]
    except (TypeError, ValueError):
        return "Box center and size must be numbers."
    if len(center) != 3 or len(size) != 3:
        return "Box center and size need three values (x, y, z)."
    if not all(isfinite(v) for v in center):
        return f"Box center {tuple(center)} is not a finite point."
    if not all(isfinite(v) and v >= MIN_BOX_EDGE for v in size):
        return f"Box size {tuple(size)} must be at least {MIN_BOX_EDGE:g} Å along every axis."
    if spacing is not None and not (isfinite(float(spacing)) and float(spacing) > 0):
        return f"Grid spacing {spacing} must be greater than 0 Å."
    return None



# `box_error` as the database asks it, for a stored site (spacing is not a column). A NaN is
# stored as NULL and fails every comparison; an infinity is stored as itself and passes no bound.
_FINITE = sys.float_info.max
DEFINED_BOX = (
    *((column, "gte", -_FINITE) for column in ("center_x", "center_y", "center_z")),
    *((column, "lte", _FINITE) for column in ("center_x", "center_y", "center_z")),
    *((column, "gte", MIN_BOX_EDGE) for column in ("size_x", "size_y", "size_z")),
    *((column, "lte", _FINITE) for column in ("size_x", "size_y", "size_z")),
)
_COMPARE = {"gt": (operator.gt, ">"), "gte": (operator.ge, ">="), "lte": (operator.le, "<=")}


def defined_box_filters() -> dict[str, float]:
    """`DEFINED_BOX` as `QuerySpec` filters on the binding-sites table."""
    return {f"{column}__{op}": value for column, op, value in DEFINED_BOX}


def defined_box_clauses(model=None) -> list:
    """`DEFINED_BOX` as SQLAlchemy clauses on `BindingSite` (or an alias of it)."""
    model = BindingSite if model is None else model
    return [_COMPARE[op][0](getattr(model, column), value) for column, op, value in DEFINED_BOX]


def defined_box_sql(alias: str) -> str:
    """`DEFINED_BOX` as an SQL condition on the binding-sites table under `alias`."""
    return " AND ".join(f"{alias}.{column} {_COMPARE[op][1]} {value!r}" for column, op, value in DEFINED_BOX)


class BindingSite(SQLModel):
    """Binding site / docking grid DTO backed by Strata ``binding_sites`` DeltaCollection."""

    __tablename__ = TABLE_BINDING_SITES

    id: int | None = Field(default=None)
    molecule_id: int = Field()
    is_active: bool = Field(default=False)

    name: str = Field(default="")
    source: str = Field(default=BindingSiteSource.MANUAL)
    source_ref: str = Field(default="")

    center_x: float | None = Field(default=None)
    center_y: float | None = Field(default=None)
    center_z: float | None = Field(default=None)
    size_x: float | None = Field(default=None)
    size_y: float | None = Field(default=None)
    size_z: float | None = Field(default=None)

    flex_residues: list = Field(default_factory=list)
    extra_data: dict | None = Field(default=None)

    @property
    def is_defined(self) -> bool:
        center = (self.center_x, self.center_y, self.center_z)
        size = (self.size_x, self.size_y, self.size_z)
        return None not in (*center, *size) and box_error(center, size) is None

    build_row = staticmethod(binding_site_row)


class ReceptorPrep(SQLModel):
    """Prepared receptor DTO backed by Strata ``receptor_preps`` DeltaCollection."""

    __tablename__ = TABLE_RECEPTOR_PREPS

    id: int | None = Field(default=None)
    receptor_molecule_id: int = Field()
    family: str = Field(default="ad4")
    binding_site_id: int = Field(default=0)
    rigid_payload_id: int | None = Field(default=None)
    flex_payload_id: int | None = Field(default=None)
    error: str | None = Field(default=None)
    warnings: str | None = Field(default=None)


class LigandPrep(SQLModel):
    """A ligand's preparation status for a family (`LigandPrepStore`; the PDBQT stays there)."""

    __tablename__ = TABLE_LIGAND_PREPS

    molecule_id: int = Field()
    family: str = Field(default="ad4")
    prepared: bool = Field(default=False)
    error: str | None = Field(default=None)


def prep_table(role_type: str):
    """`(model, molecule field name, field that is set when prepared)` of a role's preparations."""
    if str(role_type).strip().lower() == "receptor":
        return ReceptorPrep, "receptor_molecule_id", "rigid_payload_id"
    return LigandPrep, "molecule_id", "prepared"


# ---------------------------------------------------------------------------
# DockingRun (SQL control table) & DockingResult (Strata DTO)
# ---------------------------------------------------------------------------

class DockingRun(SQLModel, table=True):
    """What every pose of one docking job shares: the engine, the run kind and the protocol."""

    __tablename__ = TABLE_DOCKING_RUNS
    __table_args__ = (UniqueConstraint("run_id", "engine", "run_kind", "protocol_hash"),)

    id: int | None = Field(default=None, primary_key=True)
    run_id: str = Field(default="")
    engine: str = code_field("engine")
    run_kind: str = code_field("run_kind", "screening")
    protocol_hash: str = Field(default="", index=True)
    protocol_label: str = Field(default="")
    protocol: dict = Field(default_factory=dict, sa_type=JSON)
    output_collection_id: int | None = Field(default=None, foreign_key=f"{TABLE_COLLECTIONS}.id", index=True)
    created_at: datetime = Field(default_factory=datetime.now, sa_type=DateTime)


class DockingResult(SQLModel, DockingScore, DockingMetrics):
    """Docking pose result DTO backed by Strata ``docking_results`` DeltaCollection."""

    __tablename__ = TABLE_DOCKING_RESULTS

    id: int | None = Field(default=None)
    docking_run_id: int = Field()
    receptor_molecule_id: int = Field()
    ligand_molecule_id: int = Field()
    binding_site_id: int | None = Field(default=None)
    complex_id: int | None = Field(default=None)
    pose_rank: int = Field(default=1)

    score_type: str = Field(default="")
    rmsd_vs_reference: float | None = Field(default=None)

    pose_payload_id: int | None = Field(default=None)
    receptor_payload_id: int | None = Field(default=None)
    # The ligand structure that was docked: a Build gives the molecule a new one, and the
    # result is then stale even when `input_key` (receptor + box) still matches.
    ligand_payload_id: int | None = Field(default=None)
    input_key: str = Field(default="")

    error: str | None = Field(default=None)
    extra: dict | None = Field(default=None)

    @classmethod
    def build_row(
        cls,
        *,
        docking_run_id: int,
        receptor_molecule_id: int,
        ligand_molecule_id: int,
        binding_site_id: int | None = None,
        pose_rank: int = 1,
        score: float | None = None,
        score_type: str = "",
        pose_payload_id: int | None = None,
        **columns: Any,
    ) -> dict[str, Any]:
        return {
            "docking_run_id": docking_run_id,
            "receptor_molecule_id": receptor_molecule_id,
            "ligand_molecule_id": ligand_molecule_id,
            "binding_site_id": binding_site_id,
            "pose_rank": pose_rank,
            "score": score,
            "score_type": score_type,
            "pose_payload_id": pose_payload_id,
            **{key: value for key, value in columns.items() if key in cls.model_fields},
        }


# ---------------------------------------------------------------------------
# InteractionsResult (Strata DTO)
# ---------------------------------------------------------------------------

class InteractionsResult(SQLModel):
    """Protein-ligand interaction DTO backed by Strata ``interaction_results``."""

    __tablename__ = TABLE_INTERACTION_RESULTS

    id: int | None = Field(default=None)
    receptor_payload_id: int = Field()
    pose_payload_id: int = Field()

    interaction_type: str = Field()
    residue: str = Field()
    residue_index: int = Field(default=0)
    distance: float | None = Field(default=None)

    geometry: dict = Field(default_factory=dict)

    build_rows = staticmethod(interaction_rows)
