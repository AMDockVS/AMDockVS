"""Stage fingerprints for clustering and publish the worker's Strata snapshot."""
from __future__ import annotations

import shutil
import uuid
from itertools import batched
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Iterator

from pydantic import BaseModel, Field

from ms_flow.query import QuerySpec
from amdockvs.core.jobs import job
from amdockvs.diversity.tasks import cluster_molecules_task

from amdockvs.core.configuration import DEFAULT_LIGAND_BATCH_SIZE
from amdockvs.core.worker_io import worker_file, worker_output_dir
from amdockvs.core.constants import (
    AMDOCKVS_OFFLOADABLE_EXECUTORS,
    TABLE_ACTIVITIES,
    TABLE_MOLECULES,
)
from amdockvs.models.descriptors import FingerprintType
from amdockvs.docking.repository import molecule_set_spec
from amdockvs.core.paths import set_default_project_root
from amdockvs.project.strata_query import strata_count, strata_pages, strata_rows


def _fp_type_for_radius(radius: int) -> str:
    return FingerprintType.ECFP6 if int(radius) >= 3 else FingerprintType.ECFP4


class SelectionClusterJobParams(BaseModel):
    method: str = Field(default="bitbirch")
    threshold: float = Field(default=0.65, ge=0.0, le=1.0)
    per_cluster: int = Field(default=1, ge=1)
    # An activity endpoint: the scope becomes the ligands that have a value for it.
    with_activity: str = Field(default="")
    molecule_set_id: int | None = Field(default=None, ge=1)
    molecule_filters: dict[str, Any] = Field(default_factory=dict)
    fp_radius: int = Field(default=2, ge=1)
    fp_nbits: int = Field(default=2048, ge=64)
    cluster_run_id: str = Field(default="")
    num_processes: int = Field(default=1, ge=1)  # >1 → bblean multiround (parallel); matches cpu_required
    # Resolved on the submit side, where a runtime (and so the project's settings layer) exists;
    # a worker only ever sees the number it was handed.
    batch_size: int = Field(default=DEFAULT_LIGAND_BATCH_SIZE, ge=1)


def _run_dir(project_db, run_id: str) -> Path:
    return Path(project_db.db_path).expanduser().resolve().parent / "clustering_runs" / run_id


def _scope_spec(params: SelectionClusterJobParams) -> QuerySpec:
    """The scope to cluster, resolved entirely in SQL. Active ligands by default.

    Set membership is a subquery, not a Python `set` holding every id in the set: that set
    grew with the library and also forced row-by-row filtering outside the db.
    """
    filters = {"is_ligand": True, "excluded": False, **dict(params.molecule_filters or {})}
    filters.pop("_limit", None)
    in_specs: list[QuerySpec] = []
    if params.molecule_set_id is not None:
        in_specs.append(molecule_set_spec(int(params.molecule_set_id)))
    if params.with_activity:
        in_specs.append(QuerySpec(
            table=TABLE_ACTIVITIES, fields=("molecule_id",), filters={"activity_type": str(params.with_activity)}
        ))
    if in_specs:
        filters["id__in_subquery"] = in_specs
    return QuerySpec(
        table=TABLE_MOLECULES,
        fields=("id", "has_stored", "has_current"),
        filters=filters,
        order=("id",),
    )


def scope_molecule_rows(project_db, params: SelectionClusterJobParams) -> Iterator[dict[str, Any]]:
    return strata_pages(project_db, _scope_spec(params), page_size=int(params.batch_size))


def scope_molecule_count(project_db, params: SelectionClusterJobParams) -> int:
    return strata_count(project_db, _scope_spec(params))


def activity_values(project_db, endpoint: str) -> dict[int, float]:
    """The latest value of an activity endpoint per ligand. Measured ligands only, so it is
    small next to the library."""
    rows = strata_rows(
        project_db, TABLE_ACTIVITIES, fields=("id", "molecule_id", "value"),
        filters={"activity_type": str(endpoint)}, order=("id",),
    )
    return {int(row["molecule_id"]): float(row["value"]) for row in rows}  # later rows win


def stored_fingerprints_for_ids(project_db, molecule_ids: list[int], *, radius: int, nbits: int) -> dict[int, bytes]:
    """Stored fingerprints of a bounded id list (read by id from their container: no full scan).
    Used by the interactive preview so it stays cheap even when the library has millions of rows."""
    from amdockvs.chemistry.fingerprints import packed_fingerprint
    from amdockvs.project.strata_store import FingerprintStore

    t = FingerprintStore(project_db).table(molecule_ids=[int(i) for i in molecule_ids],
                                           fp_type=_fp_type_for_radius(radius), nbits=int(nbits), radius=int(radius))
    return {int(mid): fp for mid, data in zip(t["molecule_id"].to_pylist(), t["fp_binary"].to_pylist())
            if (fp := packed_fingerprint(data, nbits)) is not None}


def fingerprints_for_rows(project_db, rows: list[dict[str, Any]], *, radius: int, nbits: int) -> list[tuple[int, bytes]]:
    """`(id, packed fingerprint)` of `rows` in order: the stored fingerprint, else one computed from the
    structure (read in one pass for the batch). A row without a usable one is left out."""
    from amdockvs.chemistry.fingerprints import morgan_fingerprint, pack_fingerprint
    from amdockvs.chemistry.structures import mol_from_bytes, with_structures

    stored = stored_fingerprints_for_ids(project_db, [int(r["id"]) for r in rows], radius=radius, nbits=nbits)
    computed: dict[int, bytes] = {}
    for row in with_structures(project_db, [r for r in rows if int(r["id"]) not in stored]):
        mol = mol_from_bytes(row.get("structure"), row.get("structure_kind"))
        if mol is not None:
            computed[int(row["id"])] = pack_fingerprint(morgan_fingerprint(mol, radius=radius, n_bits=nbits))
    out = []
    for row in rows:
        fp = stored.get(int(row["id"])) or computed.get(int(row["id"]))
        if fp is not None:
            out.append((int(row["id"]), fp))
    return out


def _stage_fingerprints(project_db, params: SelectionClusterJobParams, *, path: Path) -> int:
    import pyarrow as pa
    import pyarrow.compute as pc
    from ms_flow.strata import Table

    staged = Table.file(path)
    if path.is_file() and staged.sidecar.is_file():
        # Resume from the same ordered inputs already sent to the worker.
        return int(pc.sum(staged.index["n_records"]).as_py() or 0)

    schema = pa.schema([("id", pa.int64()), ("fingerprint", pa.binary((params.fp_nbits + 7) // 8))])

    def batches():
        for batch in batched(scope_molecule_rows(project_db, params), int(params.batch_size)):
            pairs = fingerprints_for_rows(project_db, list(batch), radius=params.fp_radius, nbits=params.fp_nbits)
            if pairs:
                ids, fingerprints = zip(*pairs)
                yield pa.record_batch([pa.array(ids, schema[0].type), pa.array(fingerprints, schema[1].type)],
                                      schema=schema)

    return Table.write_batches(path, schema, batches())


def _assignments(params, project):
    """The sink of the job: publishes Strata clustering containers (`snapshots.publish`)."""

    def write(results) -> None:
        from amdockvs.diversity.snapshots import publish

        for result in results:
            if result and result["graph_parts"]:
                publish(project, result["run_id"], result["graph_parts"])

    return SimpleNamespace(tables=("ms_containers",), write=write)


def _drop_fingerprints(params: dict, config: dict) -> None:
    """Remove the staged fingerprint inputs and any output parts left by the run."""
    run_id, project_db = str(dict(params).get("cluster_run_id") or ""), config.get("project_db")
    if run_id and getattr(project_db, "db_path", None):
        shutil.rmtree(_run_dir(project_db, run_id), ignore_errors=True)


@job(
    task=cluster_molecules_task,
    name="amdock_cluster_molecules_job",
    params_model=SelectionClusterJobParams,
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
    output_spec=_assignments,
    finalize=_drop_fingerprints,
    store_results=False,
)
def cluster_molecules_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    parsed = SelectionClusterJobParams(**params)
    config_map = dict(config or {})
    project_db = config_map.get("project_db")
    if project_db is None:
        raise ValueError("cluster_molecules_job requires project_db in config.")
    db_path = getattr(project_db, "db_path", None)
    project_root = ""
    if db_path:
        root = Path(db_path).expanduser().resolve().parent
        set_default_project_root(root)
        project_root = str(root)

    run_id = parsed.cluster_run_id or uuid.uuid4().hex
    run_dir = Path(project_root or ".") / "clustering_runs" / run_id
    from ms_flow.strata import Table

    path = run_dir / "fingerprints.arrows"
    count = _stage_fingerprints(project_db, parsed, path=path)
    if not count:
        return
    yield {
        "fingerprints": worker_file(path),
        "fingerprints_index": worker_file(Table.file(path).sidecar),
        "count": count,
        "nbits": int(parsed.fp_nbits),
        "method": parsed.method,
        "threshold": parsed.threshold,
        "per_cluster": parsed.per_cluster,
        "num_processes": parsed.num_processes,
        "cluster_run_id": run_id,
        "output_dir": worker_output_dir(run_dir),
        "fp_type": _fp_type_for_radius(parsed.fp_radius),
    }


__all__ = [
    "SelectionClusterJobParams",
    "activity_values",
    "cluster_molecules_job",
    "cluster_molecules_task",
]
