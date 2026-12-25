"""Shared column declarations for application records."""
from pydantic import BaseModel


class MolecularDescriptors(BaseModel):
    mw: float | None = None
    logp: float | None = None
    hbd: int | None = None
    hba: int | None = None
    tpsa: float | None = None
    rotatable_bonds: int | None = None
    fragment_count: int | None = None
    ring_count: int | None = None
    aromatic_ring_count: int | None = None
    hetero_atom_count: int | None = None
    heavy_atom_count: int | None = None
    formal_charge: int | None = None
    fraction_csp3: float | None = None


BASIC_DESCRIPTOR_FIELDS = tuple(MolecularDescriptors.model_fields)
EMPTY_DESCRIPTORS = dict.fromkeys(BASIC_DESCRIPTOR_FIELDS)


class PredictionValues(BaseModel):
    value: float
    confidence: float | None = None
    positive_probability: float | None = None
    ad_similarity: float | None = None


class DockingScore(BaseModel):
    docking_run_id: int
    score: float | None = None
    score_type: str = ""


class DockingMetrics(BaseModel):
    ligand_efficiency: float | None = None
    predicted_pki: float | None = None
    lle: float | None = None
    bei: float | None = None
    sei: float | None = None
    fit_quality: float | None = None
