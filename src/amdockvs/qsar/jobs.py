from __future__ import annotations

from dataclasses import replace
from pathlib import Path
from itertools import batched
from typing import Any, Iterator, Literal

from pydantic import BaseModel, Field

from ms_flow.query import QuerySpec
from ms_flow.table import pack_table
from amdockvs.core.jobs import job
from amdockvs.project.strata_query import molecule_tables, strata_pages
from amdockvs.project.strata_sinks import strata_graph_handler
from amdockvs.qsar.tasks import (
    _ALERT_COLUMNS,
    PREDICTION_COLUMNS,
    calculate_alerts_batch,
    calculate_descriptor_batch,
    calculate_identity_batch,
    predict_rows_task,
    train_model_task,
)

from amdockvs.chemistry.structures import structure_tables, with_structures
from amdockvs.core.payloads import far_from_disk
from amdockvs.core.configuration import DEFAULT_LIGAND_BATCH_SIZE
from amdockvs.core.constants import (
    AMDOCKVS_OFFLOADABLE_EXECUTORS,
    TABLE_DESCRIPTOR_BLOCKS,
    TABLE_FINGERPRINTS,
    TABLE_MOLECULES,
    TABLE_REPRESENTATIONS,
)
from amdockvs.core.record_fields import BASIC_DESCRIPTOR_FIELDS
from amdockvs.core.vocab import ReprType
from amdockvs.molecules.filtering import property_available, query_molecule_batches, scope_expr
from amdockvs.molecules.scopes import MoleculeScope
from amdockvs.models import (
    DescriptorBlockRecord,
    FingerprintRecord,
    MoleculeRecord,
    MoleculeRepresentation,
    QSARModelMemberRecord,
    QSARModelRecord,
    QSARPredictionRecord,
)
from amdockvs.core.worker_io import worker_file
from amdockvs.models.descriptors import FingerprintType
from amdockvs.project.sets import molecule_set_spec, prepared_molecules_spec


class DescriptorJobParams(BaseModel):
    batch_size: int = Field(default=DEFAULT_LIGAND_BATCH_SIZE, ge=1)
    molecule_set_id: int | None = Field(default=None, ge=1)
    molecule_filters: dict[str, Any] = Field(default_factory=dict)
    only_missing: bool = Field(default=False)
    # The alerts job: "missing" = PAINS never computed (JSON null, what a library import leaves).
    alerts: bool = Field(default=False)
    # The identity job: "inchikey" or "canonical_smiles"; "missing" = no such representation.
    identity: Literal["inchikey", "canonical_smiles"] | None = None
    compute_fingerprints: bool = Field(default=False)
    fp_radius: int = Field(default=2, ge=1)
    fp_nbits: int = Field(default=2048, ge=64)
    # The full RDKit 2D block the models train on; "missing" = no stored block.
    rdkit2d: bool = Field(default=False)
    # The molecules a training needs, when they are fewer than the scope.
    molecule_ids: list[int] | None = None
    filter_properties: tuple[str, ...] = ()
    exclusion_reason_prefix: str = ""


DESCRIPTOR_GRAPH_OUTPUT = strata_graph_handler(
    nodes=(
        {
            "name": "molecules",
            "model": MoleculeRecord,
            "columns": ["id", "n_atoms", *BASIC_DESCRIPTOR_FIELDS],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
            "validate_model": False,
        },
        {
            "name": "fingerprints",
            "model": FingerprintRecord,
            "columns": ["molecule_id", "fp_type", "nbits", "radius", "fp_binary"],
            "write_mode": "upsert",
            "conflict_keys": ["molecule_id", "fp_type", "nbits", "radius"],
            "validate_model": False,
        },
        {
            "name": "descriptor_blocks",
            "model": DescriptorBlockRecord,
            "columns": ["molecule_id", "block", "values_json", "payload_id"],
            "write_mode": "upsert",
            "conflict_keys": ["molecule_id", "block"],
            "validate_model": False,
        },
    ),
)


def _filter_scope(params: DescriptorJobParams):
    """``(scope, where, outputs)`` of a job that fills the filter properties its scope lacks: the
    molecules missing any of them, with their structure and which ones they have."""
    from ms_flow.table import all_of, col

    scope = MoleculeScope(filters=params.molecule_filters, source_set_id=params.molecule_set_id)
    known = {f"has_{field}": property_available(field) for field in params.filter_properties}
    where = scope_expr(scope, exclusion_reason_prefix=params.exclusion_reason_prefix) & ~all_of(known.values())
    outputs = {name: col(name) for name in ("has_stored", "has_current", "record", "format")}
    return scope, where, {**outputs, **known}


def scope_spec(params: DescriptorJobParams) -> QuerySpec:
    """The scope of a descriptor job, fully declared: it is the tool's only WHERE.

    Membership, preparation and "already has this fingerprint" live in other tables and go as
    subqueries; nothing library-sized is materialised in Python. Counting and iterating come from
    this same spec (`strata_count` / `strata_pages`), which is what keeps `total_chunks` and the feed
    from disagreeing.
    """
    if params.filter_properties:
        raise ValueError("a filter-properties scope is an expression (_filter_scope), not a QuerySpec")
    filters = dict(params.molecule_filters or {})
    limit = filters.pop("_limit", None)

    resolved: dict[str, Any] = {"is_ligand": True, "excluded": False}
    in_specs: list[QuerySpec] = []
    if params.molecule_set_id is not None:
        in_specs.append(molecule_set_spec(int(params.molecule_set_id)))
    if params.only_missing and params.compute_fingerprints:
        # "missing" = lacks this fingerprint, so we can add FPs to already-described ligands.
        fp_type = FingerprintType.ECFP6 if params.fp_radius >= 3 else FingerprintType.ECFP4
        resolved["id__not_in_subquery"] = QuerySpec(
            table=TABLE_FINGERPRINTS,
            fields=("molecule_id",),
            filters={"fp_type": fp_type, "nbits": int(params.fp_nbits), "radius": int(params.fp_radius)},
        )
    elif params.only_missing and params.rdkit2d:
        resolved["id__not_in_subquery"] = QuerySpec(
            table=TABLE_DESCRIPTOR_BLOCKS, fields=("molecule_id",), filters={"block": "rdkit2d"}
        )
    elif params.only_missing and params.identity:
        resolved["id__not_in_subquery"] = QuerySpec(
            table=TABLE_REPRESENTATIONS, fields=("molecule_id",), filters={"repr_type": IDENTITY_REPR[params.identity]}
        )
    elif params.only_missing and params.alerts:
        resolved["pains_any__is_null"] = True
    elif params.only_missing:
        resolved["logp__is_null"] = True  # logP: the last a library import defers

    has_3d_filter = filters.pop("has_3d", None)
    if has_3d_filter is not None:
        resolved["has_3d"] = bool(has_3d_filter)
    # workflow_filters emits "molecule_type__in"; accept "molecule_kind__in" as a legacy alias.
    molecule_type_in = filters.pop("molecule_type__in", None) or filters.pop("molecule_kind__in", None)
    if molecule_type_in:
        resolved["molecule_type__in"] = list(molecule_type_in)
    filters.pop("primary_context", None)
    filters.pop("primary_role", None)
    prepared_filter = filters.pop("prepared", None)
    prep_engine = str(filters.pop("prepared_engine_key", "") or "ad4").strip().lower()
    if prepared_filter is not None:
        in_specs.append(
            prepared_molecules_spec(role_type="ligand", engine=prep_engine, is_ready=bool(prepared_filter))
        )
    if in_specs:
        resolved["id__in_subquery"] = in_specs
    if "id__in" in filters:  # the scope's own pick (the table selection a tool runs on)
        resolved["id__in"] = [int(i) for i in filters["id__in"]]
    if params.molecule_ids is not None:
        resolved["id__in"] = [int(i) for i in params.molecule_ids]
    for key in ("n_atoms__gt", "n_atoms__gte", "n_atoms__lt", "n_atoms__lte", "mw__gte", "mw__lte", "fragment_count"):
        if key in filters:
            resolved[key] = filters[key]

    return QuerySpec(
        table=TABLE_MOLECULES,
        fields=("id", "has_stored", "has_current"),
        filters=resolved,
        limit=None if limit is None else int(limit),
    )


def rebatched(tables, size: int):
    """`tables` cut in tables of `size` rows (the last has what is left)."""
    import pyarrow as pa

    left = None
    for table in tables:
        if left is not None and left.num_rows:
            table = pa.concat_tables([left, table])
        whole = table.num_rows - table.num_rows % size
        for at in range(0, whole, size):
            yield table.slice(at, size)
        left = table.slice(whole)
    if left is not None and left.num_rows:
        yield left


def _iter_descriptor_batches(project_db, params: DescriptorJobParams, places: bool = False) -> Iterator[dict[str, Any]]:
    batch_size = max(1, int(params.batch_size))
    fp_spec = {"radius": int(params.fp_radius), "nbits": int(params.fp_nbits)} if params.compute_fingerprints else None
    if not params.filter_properties and not places:
        spec = replace(scope_spec(params), fields=("id", "has_stored", "has_current", "record", "format"))
        if (tables := molecule_tables(project_db, spec)) is not None:
            for table in rebatched(structure_tables(project_db, tables), batch_size):
                yield {"items": pack_table(table), "fp": fp_spec, "rdkit2d": bool(params.rdkit2d),
                       "identity": params.identity}
            return
    if params.filter_properties:
        scope, where, outputs = _filter_scope(params)
        batches = query_molecule_batches(project_db, scope, where, outputs, extra_columns=("record",))
        source = (row for _batch, result in batches for row in result.to_pylist())
    else:
        source = strata_pages(project_db, scope_spec(params), page_size=batch_size)
    rows = with_structures(project_db, source, places=places)
    for batch in batched(rows, batch_size):
        items = []
        for row in batch:
            item = {
                "molecule_id": int(row["id"]),
                "structure": row["structure"],
                "structure_kind": row["structure_kind"],
            }
            if params.filter_properties:
                item["missing_properties"] = [
                    field for field in params.filter_properties if not row[f"has_{field}"]
                ]
            items.append(item)
        yield {"items": items, "fp": fp_spec, "rdkit2d": bool(params.rdkit2d), "identity": params.identity}


@job(
    task=calculate_descriptor_batch,
    name="amdock_calculate_molecule_descriptors_job",
    params_model=DescriptorJobParams,
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
    result_handler_factory=DESCRIPTOR_GRAPH_OUTPUT,
)
def calculate_molecule_descriptors_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    parsed = DescriptorJobParams(**params)
    config_map = dict(config or {})
    project_db = config_map.get("project_db")
    if project_db is None:
        raise ValueError("calculate_molecule_descriptors_job requires project_db in config.")
    yield from _iter_descriptor_batches(project_db, parsed, places=far_from_disk(config_map))


ALERTS_GRAPH_OUTPUT = strata_graph_handler(
    nodes=(
        {
            "name": "molecules",
            "model": MoleculeRecord,
            "columns": ["id", *_ALERT_COLUMNS],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
            "validate_model": False,
        },
    ),
)

IDENTITY_GRAPH_OUTPUT = strata_graph_handler(
    nodes=(
        {
            "name": "molecule_representations",
            "model": MoleculeRepresentation,
            "columns": ["molecule_id", "repr_type", "value"],
            "pk_field": "molecule_id",
            "write_mode": "upsert",
            "conflict_keys": ["molecule_id", "repr_type"],
            "validate_model": False,
        },
    ),
)


@job(
    task=calculate_alerts_batch,
    name="amdock_calculate_molecule_descriptor_alerts_job",
    params_model=DescriptorJobParams,
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
    result_handler_factory=ALERTS_GRAPH_OUTPUT,
)
def calculate_molecule_alerts_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    """PAINS on demand: a library import leaves them out."""
    parsed = DescriptorJobParams(**{**params, "alerts": True, "compute_fingerprints": False})
    config_map = dict(config or {})
    project_db = config_map.get("project_db")
    if project_db is None:
        raise ValueError("calculate_molecule_alerts_job requires project_db in config.")
    yield from _iter_descriptor_batches(project_db, parsed, places=far_from_disk(config_map))


IDENTITY_REPR = {"inchikey": ReprType.INCHI_KEY, "canonical_smiles": ReprType.SMILES_CANONICAL}


@job(
    task=calculate_identity_batch,
    name="amdock_calculate_molecule_identity_job",
    params_model=DescriptorJobParams,
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
    result_handler_factory=IDENTITY_GRAPH_OUTPUT,
)
def calculate_molecule_identity_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    """One identity key (InChIKey or canonical SMILES) on demand: an import computes it only if asked."""
    parsed = DescriptorJobParams(**{**params, "compute_fingerprints": False})
    if parsed.identity is None:
        raise ValueError("calculate_molecule_identity_job requires identity ('inchikey' or 'canonical_smiles').")
    project_db = dict(config or {}).get("project_db")
    if project_db is None:
        raise ValueError("calculate_molecule_identity_job requires project_db in config.")
    yield from _iter_descriptor_batches(project_db, parsed, places=far_from_disk(dict(config or {})))


class TrainJobParams(BaseModel):
    """`data_path`: the labeled, split molecules (`build.train` writes it); `specs`: one per model."""
    data_path: str
    feature_kind: str
    feature_names: list[str] = Field(default_factory=list)
    fp_radius: int = 2
    fp_nbits: int = 2048
    specs: list[dict[str, Any]]


TRAIN_GRAPH_OUTPUT = strata_graph_handler(
    nodes=(
        {"name": "qsar_models", "model": QSARModelRecord, "validate_model": False},
        {
            "name": "qsar_model_members",
            "model": QSARModelMemberRecord,
            "columns": ("model_id", "molecule_id", "role", "fold", "observed", "predicted", "probability",
                        "oof_predicted", "oof_probability"),
            "pk_field": "model_id",
            "validate_model": False,
        },
    ),
    relations=(
        {"source_node": "qsar_model_members", "source_ref_field": "model_ref",
         "target_node": "qsar_models", "fk_field": "model_id"},
    ),
)


def _train_label(payload: dict) -> str:
    return f"{payload['spec']['algorithm']} · {payload['spec']['endpoint']}"


@job(
    task=train_model_task,
    name="amdock_qsar_train_job",
    params_model=TrainJobParams,
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
    result_handler_factory=TRAIN_GRAPH_OUTPUT,
    task_label=_train_label,
    relative_paths=True,
)
def train_models_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    """One task per model. Runs after the descriptor job it depends on, so the features are read
    here, once, and handed to every model by file; a molecule still without them is left out."""
    import numpy as np

    from ms_flow.strata import Table

    from amdockvs.qsar.features import design_matrix, fingerprint_bytes
    from amdockvs.qsar.job_data import read_inputs, stage_design

    parsed = TrainJobParams(**params)
    project_db = dict(config or {}).get("project_db")
    if project_db is None:
        raise ValueError("train_models_job requires project_db in config.")
    split_path = Path(parsed.data_path)
    design_path = split_path.with_name(split_path.stem + "_design.arrows")
    legacy_design = split_path.with_name(split_path.stem + "_design.npz")
    if split_path.suffix == ".npz" and legacy_design.is_file():
        design_path = legacy_design  # keep the already-journaled work item on resume
    else:
        sidecar = Table.file(design_path).sidecar
        if not (design_path.is_file() and sidecar.is_file()):
            split = read_inputs(split_path)
            kept, rows, names = design_matrix(
                project_db, split["ids"].tolist(), kind=parsed.feature_kind, names=parsed.feature_names,
                fp_radius=parsed.fp_radius, fp_nbits=parsed.fp_nbits,
            )
            if len(kept) < 2:
                raise ValueError(f"Only {len(kept)} of {split['ids'].size} labeled molecules have "
                                 f"{parsed.feature_kind} features; a model needs at least two.")
            at = {int(mid): i for i, mid in enumerate(split["ids"].tolist())}
            index = np.asarray([at[mid] for mid in kept], dtype=int)
            train_ids = [mid for mid, i in zip(kept, index) if not split["is_test"][i]]
            ad_radius, ad_nbits = (parsed.fp_radius, parsed.fp_nbits) if parsed.feature_kind == "ecfp4" else (2, 2048)
            ad_fps = fingerprint_bytes(project_db, train_ids, radius=ad_radius, nbits=ad_nbits)
            stage_design(design_path, split=split, index=index, rows=rows,
                         names=names if parsed.feature_kind == "rdkit2d" else [],
                         ad_fps=ad_fps, ad_radius=ad_radius, ad_nbits=ad_nbits)
    source = {"data_path": worker_file(design_path)}
    if design_path.suffix == ".arrows":
        source["data_index"] = worker_file(Table.file(design_path).sidecar)
    for spec in parsed.specs:
        yield {**source, "spec": spec}



class PredictRowsJobParams(DescriptorJobParams):
    model_id: int
    model_path: str


PREDICT_ROWS_OUTPUT = strata_graph_handler(
    nodes=(
        {
            "name": "qsar_predictions",
            "model": QSARPredictionRecord,
            "columns": ["molecule_id", "model_id", *PREDICTION_COLUMNS],
            "write_mode": "upsert",
            "conflict_keys": ["molecule_id", "model_id"],
            "validate_model": False,
        },
    ),
)


@job(
    task=predict_rows_task,
    name="amdock_qsar_predict_rows_job",
    params_model=PredictRowsJobParams,
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
    result_handler_factory=PREDICT_ROWS_OUTPUT,
)
def predict_rows_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    """A model over the molecules of the database, a batch per task; scoring again replaces."""
    parsed = PredictRowsJobParams(**params)
    config_map = dict(config or {})
    project_db = config_map.get("project_db")
    if project_db is None:
        raise ValueError("predict_rows_job requires project_db in config.")
    model_path = worker_file(parsed.model_path)
    for batch in _iter_descriptor_batches(project_db, parsed, places=far_from_disk(config_map)):
        yield {"items": batch["items"], "model_id": parsed.model_id, "model_path": model_path}
