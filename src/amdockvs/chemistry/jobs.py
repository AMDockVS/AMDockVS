from __future__ import annotations

from itertools import batched
from typing import Any, Iterable, Iterator, Mapping

from pydantic import BaseModel, Field

from amdockvs.core.jobs import job
from amdockvs.chemistry.tasks import ligand_chemistry_task, receptor_chemistry_task, receptor_prediction_task

from amdockvs.core.configuration import DEFAULT_OUTPUT_FLUSH_EVERY
from amdockvs.core.constants import AMDOCKVS_OFFLOADABLE_EXECUTORS
from amdockvs.chemistry.repository import (
    iter_ligand_rows,
    iter_receptor_rows,
    scope_spec,
    sequences_by_molecule_ids,
)
from amdockvs.chemistry.descriptors import BASIC_DESCRIPTOR_FIELDS
from amdockvs.chemistry.pipeline import STRUCTURAL_LIGAND_STEPS, describe_chemistry, normalize_steps
from amdockvs.chemistry.structures import with_structures
from amdockvs.core.payloads import far_from_disk
from amdockvs.chemistry.tools.esmfold import FAST_MODEL
from amdockvs.models import MoleculeModel, MoleculeRecord
from amdockvs.project.strata_query import strata_pages
from amdockvs.project.strata_sinks import strata_graph_handler


CHEMISTRY_GRAPH_HANDLER = strata_graph_handler(
    nodes=(
        {
            "name": "molecules",
            "model": MoleculeRecord,
            "columns": [
                "id",
                "extra_data",
                "has_3d",
                "has_hs",
                "is_minimized",
                "conformer_count",
                "current_payload_id",
                *BASIC_DESCRIPTOR_FIELDS,
                "n_atoms",
            ],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
        },
        {"name": "molecule_models", "model": MoleculeModel},
        {
            "name": "molecule_failures",
            "model": MoleculeRecord,
            "columns": ["id", "excluded", "exclusion_reason"],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
        },
    ),
)
CHEMISTRY_GRAPH_OUTPUT = CHEMISTRY_GRAPH_HANDLER


class LigandChemistryJobParams(BaseModel):
    # A bare name, or a step list `[["standardize", {}], ["protonate", {"ph": 7.4}]]`. The
    # service normalizes both, so a one-step call stays `operation="protonate"`.
    operation: str | list[Any]
    batch_size: int = Field(default=128, ge=1)
    ligand_set_id: int | None = Field(default=None, ge=1)
    ligand_filters: dict[str, Any] = Field(default_factory=dict)
    params: dict[str, Any] = Field(default_factory=dict)


def describe_receptor_chemistry(params) -> list[str]:
    """What a receptor chemistry chunk runs, for the job monitor (see `service.transform_receptor_rows`)."""
    given = params.model_dump() if hasattr(params, "model_dump") else dict(params or {})
    p, operation = dict(given.get("params") or {}), str(given.get("operation") or "").strip().lower()
    if operation == "fix":
        line = "fix: fix_receptor_pdb_file (PDBFixer)"
    elif operation == "protonate" and str(p.get("method") or "reduce").lower() == "pdb2pqr":
        line = f"protonate: protonate_receptor_pdb2pqr_file (pdb2pqr, {p.get('forcefield', 'AMBER')}, pH {p.get('ph', 7.0)})"
    elif operation == "protonate":
        line = "protonate: protonate_receptor_reduce_file (reduce)"
    else:
        line = f"minimize: minimize_receptor_openmm_file (OpenMM, {', '.join(p.get('forcefields') or ('amber14-all.xml',))})"
    return ["read the receptor's structure", line, "store the new structure"]


class ReceptorChemistryJobParams(BaseModel):
    operation: str
    batch_size: int = Field(default=32, ge=1)
    receptor_set_id: int | None = Field(default=None, ge=1)
    receptor_filters: dict[str, Any] = Field(default_factory=dict)
    params: dict[str, Any] = Field(default_factory=dict)


def _chemistry_batches(
    *,
    project_db,
    params,
    rows: Iterator[dict[str, Any]],
    gpu: bool = False,
    places: bool = False,
) -> Iterator[dict[str, Any]]:
    """One batch of rows = one chunk. `batched` comes from itertools: no hand-rolled accumulator
    and no duplicated final-flush block, which is where the two copies of this came from. Each row
    brings the bytes of the structure it works on, so the task opens no project file."""
    original = str(params.params.get("structure_source") or "current") == "original"
    for batch in batched(with_structures(project_db, rows, original=original, places=places), max(1, int(params.batch_size))):
        batch_rows = list(batch)
        yield {
            "operation": params.operation,
            "params": dict(params.params or {}),
            "rows": batch_rows,
            **({"_gpu_required": 1} if gpu else {}),
        }


def invalidate_ligand_preparations(project_db, rows: Iterable[Mapping[str, Any]]) -> int:
    """Drop the docking preparations of the ligands in one chemistry batch, as it is handed out.

    A preparation is one geometry turned into a program's input, and no row says which geometry:
    Build pointing a ligand at a new conformer therefore left its old preparation standing, and
    docking still reported itself ready -- it would have docked the structure the ligand no
    longer has. The preparation goes, so preparing again is asked for before docking runs.

    Every ligand step rewrites the structure the ligand docks from: `standardize` and
    `protonate` its atoms, `generate_3d` and `minimize` its coordinates, `conformers` the
    ensemble whose first member becomes current. So a batch is invalidated whole, not the rows
    that actually changed -- which ligands a chunk rewrote is known in the workers, not here.
    Invalidating a ligand the run then fails on costs one preparation; keeping a stale one costs
    a docking of the wrong structure. Earlier conformers and descriptors stay; the docking
    results stay too, unless the run changes the structure itself (`discard_structural_dockings`).

    It runs here, on the way out, and not when the job ends, because the scope is a query over
    the very fields the run rewrites: `is_minimized=False` holds a ligand before it is minimized
    and not after, so asking again at the end asks about a library the run has changed and finds
    none of what it just rewrote. These are the ids actually handed to a chunk, read before any
    of them is touched.
    """
    from amdockvs.project.deletion import clear_ligand_preparations

    return clear_ligand_preparations(
        project_db, [int(row.get("id") or 0) for row in rows if int(row.get("id") or 0) > 0]
    )


def discard_structural_dockings(project_db, params: LigandChemistryJobParams, rows) -> int:
    """Drop the docking results of a batch the run is about to rewrite structurally.

    Only for `STRUCTURAL_LIGAND_STEPS`: protonating or standardising a ligand makes it another
    molecule, and a pose of the old one is not a result of the new one. A minimisation or
    another conformer moves the same molecule's atoms and keeps its results. Like the
    preparations, the batch is discarded whole and on the way out — which ligands a chunk
    actually rewrote is known in the workers, not here.
    """
    from amdockvs.project.deletion import discard_docking_results

    if not any(name in STRUCTURAL_LIGAND_STEPS for name, _ in normalize_steps(params.operation)):
        return 0
    return discard_docking_results(
        project_db, [int(row.get("id") or 0) for row in rows if int(row.get("id") or 0) > 0])


def _iter_ligand_chemistry_batches(
    *,
    project_db,
    params: LigandChemistryJobParams,
    places: bool = False,
) -> Iterator[dict[str, Any]]:
    for batch in _ligand_chemistry_batches(project_db=project_db, params=params, places=places):
        invalidate_ligand_preparations(project_db, batch["rows"])
        discard_structural_dockings(project_db, params, batch["rows"])
        yield batch


def _ligand_chemistry_batches(
    *,
    project_db,
    params: LigandChemistryJobParams,
    places: bool = False,
) -> Iterator[dict[str, Any]]:
    return _chemistry_batches(
        project_db=project_db,
        params=params,
        rows=iter_ligand_rows(
            project_db,
            ligand_set_id=params.ligand_set_id,
            filters=params.ligand_filters,
            batch_size=params.batch_size,
        ),
        gpu=any(name == "protonate" for name, _ in normalize_steps(params.operation))
        and bool(params.params.get("gpu")),
        places=places,
    )


def _iter_receptor_chemistry_batches(
    *,
    project_db,
    params: ReceptorChemistryJobParams,
    places: bool = False,
) -> Iterator[dict[str, Any]]:
    return _chemistry_batches(
        project_db=project_db,
        params=params,
        rows=iter_receptor_rows(
            project_db,
            receptor_set_id=params.receptor_set_id,
            filters=params.receptor_filters,
            batch_size=params.batch_size,
        ),
        places=places,
    )


@job(
    task=ligand_chemistry_task,
    name="amdock_ligand_chemistry_job",
    steps=lambda params: ["read the molecules", *describe_chemistry(params), "store them"],
    params_model=LigandChemistryJobParams,
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
    result_handler_factory=CHEMISTRY_GRAPH_HANDLER,
    output_flush_every=DEFAULT_OUTPUT_FLUSH_EVERY,
    store_results=False,
)
def ligand_chemistry_job(params: dict, config: dict | None = None) -> Iterator[dict[str, Any]]:
    parsed = LigandChemistryJobParams(**params)
    config_map = dict(config or {})
    project_db = config_map.get("project_db")
    if project_db is None:
        raise ValueError("ligand_chemistry_job requires project_db in config.")
    yield from _iter_ligand_chemistry_batches(project_db=project_db, params=parsed, places=far_from_disk(config_map))


@job(
    task=receptor_chemistry_task,
    name="amdock_receptor_chemistry_job",
    steps=describe_receptor_chemistry,
    params_model=ReceptorChemistryJobParams,
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
    result_handler_factory=CHEMISTRY_GRAPH_HANDLER,
    output_flush_every=DEFAULT_OUTPUT_FLUSH_EVERY,
    store_results=False,
)
def receptor_chemistry_job(params: dict, config: dict | None = None) -> Iterator[dict[str, Any]]:
    parsed = ReceptorChemistryJobParams(**params)
    config_map = dict(config or {})
    project_db = config_map.get("project_db")
    if project_db is None:
        raise ValueError("receptor_chemistry_job requires project_db in config.")
    yield from _iter_receptor_chemistry_batches(
        project_db=project_db,
        params=parsed,
        places=far_from_disk(config_map),
    )


class ReceptorPredictionJobParams(BaseModel):
    model: str = FAST_MODEL
    force: bool = False
    receptor_set_id: int | None = Field(default=None, ge=1)
    receptor_filters: dict[str, Any] = Field(default_factory=dict)


# Like CHEMISTRY_GRAPH_HANDLER, plus stored_payload_id: a sequence-only protein's first model is its
# canonical structure, so the prediction fills both. extra_data is left untouched.
PREDICTION_GRAPH_HANDLER = strata_graph_handler(
    nodes=(
        {
            "name": "molecules",
            "model": MoleculeRecord,
            "columns": [
                "id", "stored_payload_id", "current_payload_id",
                "has_3d", "has_hs", "is_minimized", "conformer_count",
            ],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
        },
        {"name": "molecule_models", "model": MoleculeModel},
    ),
)
PREDICTION_GRAPH_OUTPUT = PREDICTION_GRAPH_HANDLER

_PREDICTION_FIELDS = (
    "id", "source_index", "stored_payload_id", "current_payload_id", "has_3d",
)


def prediction_scope_spec(params: ReceptorPredictionJobParams):
    return scope_spec(
        role_flag="is_receptor",
        molecule_set_id=params.receptor_set_id,
        filters=params.receptor_filters,
        fields=_PREDICTION_FIELDS,
        require_structure=False,
    )


@job(
    task=receptor_prediction_task,
    name="amdock_receptor_prediction_job",
    params_model=ReceptorPredictionJobParams,
    executor="thread",
    supported_executors=("thread",),
    result_handler_factory=PREDICTION_GRAPH_HANDLER,
    output_flush_every=1,  # every chunk is paid for: persist it as soon as it lands
    store_results=False,
)
def receptor_prediction_job(params: dict, config: dict | None = None) -> Iterator[dict[str, Any]]:
    parsed = ReceptorPredictionJobParams(**params)
    config_map = dict(config or {})
    project_db = config_map.get("project_db")
    if project_db is None:
        raise ValueError("receptor_prediction_job requires project_db in config.")
    for page in batched(strata_pages(project_db, prediction_scope_spec(parsed), page_size=32), 32):
        rows = [dict(row) for row in page if parsed.force or not bool(row.get("has_3d"))]
        ids = [int(row["id"]) for row in rows]
        sequences = sequences_by_molecule_ids(project_db, ids)
        # A forced re-prediction of a structure without a stored sequence reads it from the structure.
        structures = {
            row["id"]: row for row in with_structures(project_db, [r for r in rows if not sequences.get(int(r["id"]))])
        }
        for row in rows:
            receptor_id = int(row["id"])
            known = structures.get(receptor_id, {})
            yield {
                "row": row,
                "sequence": sequences.get(receptor_id, ""),
                "structure": known.get("structure"),
                "structure_kind": known.get("structure_kind"),
                "model": parsed.model,
            }


__all__ = [
    "LigandChemistryJobParams",
    "ReceptorChemistryJobParams",
    "ReceptorPredictionJobParams",
    "invalidate_ligand_preparations",
    "prediction_scope_spec",
    "receptor_prediction_job",
    "receptor_prediction_task",
    "ligand_chemistry_job",
    "ligand_chemistry_task",
    "receptor_chemistry_job",
    "receptor_chemistry_task",
]
