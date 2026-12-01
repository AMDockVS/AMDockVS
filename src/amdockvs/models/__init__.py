from amdockvs.models.codes import CodeRecord, ensure_codes
from amdockvs.models.clustering import ClusteringResult, ClusteringRun
from amdockvs.models.complexes import ComplexRecord
from amdockvs.models.descriptors import (
    DescriptorBlockRecord,
    FingerprintRecord,
)
from amdockvs.models.molecules import (
    ImportBatch,
    MoleculeModel,
    MoleculeRecord,
    MoleculeRepresentation,
    MoleculeUsageClass,
)
from amdockvs.models.docking import (
    BindingSite,
    DockingResult,
    DockingRun,
    InteractionsResult,
    LigandPrep,
    ReceptorPrep,
    prep_table,
)
from amdockvs.models.screening import (
    ScreeningTarget,
)
from amdockvs.models.qsar import QSARModel, QSARModelMember, QSARPrediction, LigandActivity
from amdockvs.models.sets import MoleculeSet, MoleculeSetMember, SetRecord, SetItemRecord

from ms_flow.core.database import ensure_project_tables, register_lazy_tables, resolve_project_store

# Small, O(operations) app-level metadata tables (the ONLY amd_* SQL tables in project.db).
CONTROL_MODELS = (
    CodeRecord,
    ImportBatch,
    DockingRun,
    QSARModel,
    ClusteringRun,
    MoleculeSet,
)

# High-volume domain content DTOs: stored exclusively in Strata containers / Arrow sidecars under data/.
CONTENT_MODELS = (
    MoleculeRecord,
    MoleculeRepresentation,
    MoleculeModel,
    MoleculeSetMember,
    BindingSite,
    ComplexRecord,
    LigandActivity,
    ScreeningTarget,
    ReceptorPrep,
    LigandPrep,
    DescriptorBlockRecord,
    FingerprintRecord,
    DockingResult,
    InteractionsResult,
    QSARModelMember,
    QSARPrediction,
    ClusteringResult,
)


def ensure_control_tables(project) -> None:
    """Ensure all 6 AMDockVS control tables exist in ``project``."""
    ensure_project_tables(resolve_project_store(project).engine, *CONTROL_MODELS)


# Temporary compatibility aliases while callers migrate to the new schema.
LigandRecord = MoleculeRecord
ReceptorRecord = MoleculeRecord
DockingResultRecord = DockingResult
ActivityRecord = LigandActivity
QSARModelRecord = QSARModel
QSARPredictionRecord = QSARPrediction
QSARModelMemberRecord = QSARModelMember

__all__ = [
    "CONTROL_MODELS",
    "CONTENT_MODELS",
    "ensure_control_tables",
    "CodeRecord",
    "ensure_codes",
    "ImportBatch",
    "MoleculeRecord",
    "MoleculeRepresentation",
    "MoleculeModel",
    "MoleculeUsageClass",
    "LigandRecord",
    "ReceptorRecord",
    "BindingSite",
    "LigandPrep",
    "ReceptorPrep",
    "prep_table",
    "DescriptorBlockRecord",
    "FingerprintRecord",
    "ClusteringResult",
    "ClusteringRun",
    "ScreeningTarget",
    "ComplexRecord",
    "MoleculeSet",
    "MoleculeSetMember",
    "SetRecord",
    "SetItemRecord",
    "ActivityRecord",
    "LigandActivity",
    "DockingResultRecord",
    "DockingResult",
    "DockingRun",
    "QSARModelRecord",
    "QSARModel",
    "QSARModelMemberRecord",
    "QSARModelMember",
    "QSARPredictionRecord",
    "QSARPrediction",
    "InteractionsResult",
]
