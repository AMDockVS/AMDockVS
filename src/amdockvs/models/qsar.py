from __future__ import annotations

from typing import Any
from datetime import datetime

from sqlalchemy import DateTime, JSON, UniqueConstraint, Index
from sqlmodel import SQLModel, Field

from amdockvs.models.codes import code_field

from amdockvs.core.record_fields import PredictionValues
from amdockvs.core.constants import (
    TABLE_COLLECTIONS,
    TABLE_LIGAND_ACTIVITIES,
    TABLE_MOLECULES,
    TABLE_PAYLOADS,
    TABLE_QSAR_MODEL_MEMBERS,
    TABLE_QSAR_MODELS,
    TABLE_QSAR_PREDICTIONS,
)


# ---------------------------------------------------------------------------
# LigandActivity
# ---------------------------------------------------------------------------

class LigandActivity(SQLModel):
    """Biological activity DTO backed by Strata ``ligand_activities`` DeltaCollection."""

    __tablename__ = TABLE_LIGAND_ACTIVITIES

    id: int | None   = Field(default=None)
    molecule_id: int = Field()

    value: float
    unit: str           = Field(default="")
    activity_type: str  = Field(default="")
    kind: str           = Field(default="continuous")
    description: str    = Field(default="")
    source: str         = Field(default="")

    @classmethod
    def build_row(
        cls,
        *,
        molecule_id: int,
        value: float,
        unit: str = "",
        activity_type: str = "",
        kind: str = "continuous",
        description: str = "",
        source: str = "",
    ) -> dict[str, Any]:
        return {
            "molecule_id":   molecule_id,
            "value":         value,
            "unit":          unit,
            "activity_type": activity_type,
            "kind":          kind,
            "description":   description,
            "source":        source,
        }


# ---------------------------------------------------------------------------
# QSARModel (SQL control table)
# ---------------------------------------------------------------------------

class QSARModel(SQLModel, table=True):
    """Trained or externally loaded QSAR model registry row (O(models) metadata)."""

    __tablename__ = TABLE_QSAR_MODELS

    id: int | None    = Field(default=None, primary_key=True)
    name: str         = Field(index=True)
    algorithm: str    = code_field("qsar_algorithm")
    target: str       = Field(default="")
    feature_type: str = code_field("feature_type")
    source: str       = Field(default="trained")
    task: str         = Field(default="regression")
    engine: str       = Field(default="sklearn")
    splitter: str     = Field(default="")

    n_train: int      = Field(default=0)
    n_test: int       = Field(default=0)
    test_r2: float | None      = Field(default=None)
    test_rmse: float | None    = Field(default=None)
    q2: float | None           = Field(default=None)
    test_mcc: float | None     = Field(default=None)
    test_roc_auc: float | None = Field(default=None)
    cv_mcc: float | None       = Field(default=None)

    model_path: str = Field(default="")
    model_payload_id: int | None = Field(default=None, foreign_key=f"{TABLE_PAYLOADS}.id", index=True)
    output_collection_id: int | None = Field(default=None, foreign_key=f"{TABLE_COLLECTIONS}.id", index=True)
    metrics: dict     = Field(default_factory=dict, sa_type=JSON)

    created_at: datetime = Field(default_factory=datetime.now, sa_type=DateTime)


# ---------------------------------------------------------------------------
# QSARModelMember (Strata DTO)
# ---------------------------------------------------------------------------

class QSARModelMember(SQLModel):
    """QSAR split member DTO backed by Strata ``qsar_model_members`` DeltaCollection."""

    __tablename__ = TABLE_QSAR_MODEL_MEMBERS

    model_id: int    = Field()
    molecule_id: int = Field()
    role: str        = Field(default="train")
    fold: int | None = Field(default=None)

    observed: float
    predicted: float
    probability: float | None     = Field(default=None)
    oof_predicted: float | None   = Field(default=None)
    oof_probability: float | None = Field(default=None)


# ---------------------------------------------------------------------------
# QSARPrediction (Strata DTO)
# ---------------------------------------------------------------------------

class QSARPrediction(SQLModel, PredictionValues):
    """Predicted activity DTO backed by Strata ``qsar_predictions``."""

    __tablename__ = TABLE_QSAR_PREDICTIONS

    id: int | None   = Field(default=None)
    molecule_id: int = Field()
    model_id: int    = Field()
