from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterator, Mapping

from pydantic import BaseModel, Field

from ms_flow.sinks import graph_sink
from ms_flow.specs import InputSource
from amdockvs.core.jobs import job
from amdockvs.io.tasks import write_ligand_span_task, materialize_import_rows, materialize_multithreaded_sdf_rows

from amdockvs.core.configuration import (
    DEFAULT_LIGAND_BATCH_SIZE,
    DEFAULT_OUTPUT_FLUSH_EVERY,
    DEFAULT_SHARD_MAX_BYTES,
)
from amdockvs.core.constants import (
    AMDOCKVS_LOCAL_EXECUTORS,
    AMDOCKVS_PROCESS_EXECUTORS,
    RESOURCE_IMPORT_STATS,
    RESOURCE_SHARDS,
    TABLE_MOLECULES,
)
from ms_flow.core.data.shard import MAX_RECORDS as MAX_SHARD_RECORDS

from amdockvs.io.loaders import (
    IMPORT_CHUNK_BYTES,
    estimate_record_chunks,
    stream_import_payload_batches,
)
from amdockvs.io.parsers import count_import_records
from amdockvs.io.payloads import ImportPrefilterPolicy, MultithreadedSDFImportPayload
from amdockvs.io.shards import _ID_LIMIT, STRATA_BLOCK, fan_out, shard_import_writer
from amdockvs.core.worker_io import worker_output_dir
from amdockvs.models import (
    BindingSite,
    ComplexRecord,
    LigandActivity,
    LigandPrep,
    MoleculeModel,
    MoleculeRecord,
    MoleculeRepresentation,
    ReceptorPrep,
)
from amdockvs.models.molecules import DEFERRED_INDEXES, ensure_molecule_indexes


IMPORT_GRAPH_OUTPUT = graph_sink(
    nodes=(
        {"name": "molecules", "model": MoleculeRecord, "validate_model": False},
        {
            "name": "molecule_models",
            "model": MoleculeModel,
            "validate_model": False,
        },
        {"name": "complexes", "model": ComplexRecord, "validate_model": False},
        {"name": "ligand_activities", "model": LigandActivity, "validate_model": False},
        {"name": "binding_sites", "model": BindingSite, "validate_model": False},
        # A PDBQT import arrives already prepared: the file *is* the ad4 artifact.
        {"name": "receptor_preps", "model": ReceptorPrep, "validate_model": False},
        {
            "name": "ligand_preps",
            "model": LigandPrep,
            "columns": ("molecule_id", "family", "payload_id"),
            "pk_field": "molecule_id",
            "validate_model": False,
        },
        # Explicit columns: model-derived ones drop the pk, and this table's pk is (molecule_id, repr_type).
        {
            "name": "molecule_representations",
            "model": MoleculeRepresentation,
            "columns": ("molecule_id", "repr_type", "value"),
            "pk_field": "molecule_id",
            "validate_model": False,
        },
    ),
    relations=(
        {
            "source_node": "molecule_representations",
            "source_ref_field": "molecule_ref",
            "target_node": "molecules",
            "fk_field": "molecule_id",
        },
        {
            "source_node": "molecule_models",
            "source_ref_field": "molecule_ref",
            "target_node": "molecules",
            "fk_field": "molecule_id",
        },
        {
            "source_node": "binding_sites",
            "source_ref_field": "molecule_ref",
            "target_node": "molecules",
            "fk_field": "molecule_id",
        },
        {
            "source_node": "receptor_preps",
            "source_ref_field": "molecule_ref",
            "target_node": "molecules",
            "fk_field": "receptor_molecule_id",
        },
        {
            "source_node": "ligand_preps",
            "source_ref_field": "molecule_ref",
            "target_node": "molecules",
            "fk_field": "molecule_id",
        },
        {
            "source_node": "complexes",
            "source_ref_field": "binding_site_ref",
            "target_node": "binding_sites",
            "fk_field": "binding_site_id",
        },
        {
            "source_node": "complexes",
            "source_ref_field": "receptor_ref",
            "target_node": "molecules",
            "fk_field": "receptor_molecule_id",
        },
        {
            "source_node": "complexes",
            "source_ref_field": "ligand_ref",
            "target_node": "molecules",
            "fk_field": "ligand_molecule_id",
        },
        {
            "source_node": "complexes",
            "source_ref_field": "activity_ref",
            "target_node": "ligand_activities",
            "fk_field": "activity_id",
        },
        {
            "source_node": "ligand_activities",
            "source_ref_field": "molecule_ref",
            "target_node": "molecules",
            "fk_field": "molecule_id",
        },
    ),
)


class LoadFileParams(BaseModel):
    file_path: Path | None = None
    file_paths: list[Path] = Field(default_factory=list)
    storage_dir: Path | None = None
    storage_resource: str | None = None
    batch_size: int = Field(default=DEFAULT_LIGAND_BATCH_SIZE, ge=1)
    primary_role: str = ""
    primary_context: str = "general"
    molecule_kind: str = "unknown"
    prefilter: ImportPrefilterPolicy | None = None
    extra_data_patch: dict[str, Any] = Field(default_factory=dict)
    binding_site_specs: list[dict[str, Any]] = Field(default_factory=list)
    extra_data_patch_by_file: dict[str, dict[str, Any]] = Field(default_factory=dict)
    binding_site_specs_by_file: dict[str, list[dict[str, Any]]] = Field(default_factory=dict)
    # resolved path → `import_batches.id`, written by `io.batches.register_batches` at submit.
    import_batch_ids: dict[str, int] = Field(default_factory=dict)
    # Downloads the user did not keep: deleted once the job has completed (kept for a resume).
    temporary_files: list[Path] = Field(default_factory=list)


def drop_temporary_files(params: dict, config: dict) -> None:
    from amdockvs.io.downloads import delete_files, temporary_root

    files, context = dict(params).get("temporary_files"), config.get("project_context")
    if files and context is not None and config.get("terminal_status") == "completed":
        delete_files(files, temporary_root(context.path))


def finish_import(params: dict, config: dict) -> None:
    """Count what each batch wrote, then drop the downloads (the count reads them)."""
    from amdockvs.io.batches import finish_batches

    try:
        if config.get("project_db") is not None:
            finish_batches(config["project_db"], dict(params).get("import_batch_ids") or {},
                           completed=config.get("terminal_status") == "completed")
    finally:
        drop_temporary_files(params, config)


def finish_row_import(params: dict, config: dict) -> None:
    """Whatever the job ended as: the indexes a bulk import dropped come back here."""
    try:
        finish_import(params, config)
    finally:
        if config.get("project_db") is not None:
            ensure_molecule_indexes(config["project_db"])


def defer_molecule_indexes(file_paths, config: Mapping[str, Any] | None) -> None:
    """Drop the deferred indexes when the import at least doubles `molecules`: building them
    once at the end beats keeping them live. A small import into a big table keeps them."""
    db = (config or {}).get("project_db")
    if db is not None:
        incoming = sum(count_import_records(path, approx=True) for path in file_paths)
        db.defer_indexes(TABLE_MOLECULES, DEFERRED_INDEXES, incoming)


def import_label(payload: dict) -> str:
    """What an import chunk goes by in the monitor: `lib.smi 2000-2999`."""
    first = int(payload.get("span_first_index") or 0)
    count = int(payload.get("span_count") or 0) or len(payload.get("records") or payload.get("entries") or ())
    name = Path(str(payload.get("file_path") or "")).name
    return f"{name} {first}-{first + count - 1}" if count else name  # a whole-file chunk is the file


class LoadMultithreadedSDFParams(BaseModel):
    file_paths: list[Path] = Field(min_length=1)
    storage_dir: Path | None = None
    storage_resource: str | None = None
    num_threads: int = Field(default=4, ge=1)
    primary_role: str = "ligand"
    primary_context: str = "general"
    molecule_kind: str = "small_molecule"
    prefilter: ImportPrefilterPolicy | None = None
    import_batch_ids: dict[str, int] = Field(default_factory=dict)


def _resolve_storage_dir(*, kind: str, params: Mapping[str, Any], config: Mapping[str, Any] | None) -> Path:
    if raw_storage_dir := params.get("storage_dir"):
        return Path(raw_storage_dir).expanduser().resolve()

    config_map = dict(config or {})
    resources = dict(config_map.get("project_resources") or {})
    resource_key = str(params.get("storage_resource") or "").strip().lower()
    if not resource_key:
        resource_key = RESOURCE_IMPORT_STATS
    resource = dict(resources.get(resource_key) or {})
    if path_text := str(resource.get("path") or "").strip():
        return Path(path_text).expanduser().resolve()
    raise ValueError(
        f"Missing project resource '{resource_key}' for import job. "
        "Submit the job through AMDock runtime with an active project."
    )


@dataclass(frozen=True)
class FileInput(InputSource):
    kind: str = ""
    # Defaults are the row import's: bytes govern, ramp-up on. A shard import flips both.
    chunk_bytes: int = IMPORT_CHUNK_BYTES
    ramp: bool = True

    def iter_items(self, params: dict[str, Any], config: dict[str, Any]) -> Iterator[dict[str, Any]]:
        raise NotImplementedError("FileInput uses iter_chunks() directly.")

    def iter_chunks(
        self,
        params: Mapping[str, Any] | None = None,
        config: Mapping[str, Any] | None = None,
    ) -> Iterator[dict[str, Any]]:
        parsed = LoadFileParams.model_validate(dict(params or {}))
        params_map = parsed.model_dump(mode="python")
        storage_dir = _resolve_storage_dir(kind=self.kind, params=params_map, config=config)
        file_paths = list(parsed.file_paths or [])
        if parsed.file_path is not None:
            file_paths.append(parsed.file_path)
        if not file_paths:
            raise ValueError("Missing required parameter: file_path or file_paths")
        defer_molecule_indexes(file_paths, config)
        patch_by_file = {
            str(Path(path).expanduser().resolve()): dict(value or {})
            for path, value in dict(parsed.extra_data_patch_by_file or {}).items()
        }
        binding_by_file = {
            str(Path(path).expanduser().resolve()): [dict(item) for item in list(value or [])]
            for path, value in dict(parsed.binding_site_specs_by_file or {}).items()
        }
        for file_path in file_paths:
            resolved_file = Path(file_path).expanduser().resolve()
            for chunk in stream_import_payload_batches(
                kind=self.kind,
                file_path=resolved_file,
                storage_dir=storage_dir,
                batch_size=int(parsed.batch_size or self.batch_size),
                primary_role=parsed.primary_role,
                primary_context=parsed.primary_context,
                molecule_kind=parsed.molecule_kind,
                prefilter=parsed.prefilter,
                extra_data_patch=patch_by_file.get(str(resolved_file), parsed.extra_data_patch),
                binding_site_specs=binding_by_file.get(str(resolved_file), parsed.binding_site_specs),
                import_batch_id=parsed.import_batch_ids.get(str(resolved_file)),
                chunk_bytes=self.chunk_bytes,
                ramp=self.ramp,
            ):
                chunk["storage_dir"] = worker_output_dir(storage_dir)
                yield chunk


def iter_import_chunks(
    kind: str,
    params: dict[str, Any],
    config: dict[str, Any] | None = None,
    *,
    chunk_bytes: int = IMPORT_CHUNK_BYTES,
    ramp: bool = True,
) -> Iterator[dict]:
    yield from FileInput(
        kind=kind, batch_size=DEFAULT_LIGAND_BATCH_SIZE, chunk_bytes=chunk_bytes, ramp=ramp
    ).iter_chunks(params=params, config=config or {})


# The byte cap of a shard-import chunk: a guard, not the knob. Records govern the chunk
# (`SHARD_IMPORT_SPAN_RECORDS`); this only closes one early when the records are huge.
SHARD_MAX_BYTES = int(os.environ.get("AMDOCK_SHARD_MAX_BYTES") or DEFAULT_SHARD_MAX_BYTES)

# Source records a shard-import worker filters and writes per chunk (its part): a multiple of the
# shard size, so an unfiltered import without fan-out gives shards of exactly 256. ponytail: a
# constant; time-based autobatch (as the docking has) if one size stops fitting every format.
SHARD_IMPORT_SPAN_RECORDS = 1024


@job(
    task=materialize_import_rows,
    name="amdock_load_molecules_file_job",
    finalize=finish_row_import,
    params_model=LoadFileParams,
    executor="compute",
    supported_executors=AMDOCKVS_LOCAL_EXECUTORS,
    # feed_mode="durable_feed",
    output_spec=IMPORT_GRAPH_OUTPUT,
    task_label=import_label,
    output_flush_every=DEFAULT_OUTPUT_FLUSH_EVERY,
    store_results=False,
)
def load_molecules_file_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    yield from iter_import_chunks("molecule", params=params, config=config)


@job(
    task=materialize_import_rows,
    name="amdock_load_ligands_file_job",
    finalize=finish_row_import,
    params_model=LoadFileParams,
    executor="compute",
    supported_executors=AMDOCKVS_LOCAL_EXECUTORS,
    # feed_mode="durable_feed",
    output_spec=IMPORT_GRAPH_OUTPUT,
    task_label=import_label,
    output_flush_every=DEFAULT_OUTPUT_FLUSH_EVERY,
    store_results=False,
)
def load_ligands_file_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    params_map = {
        **dict(params or {}),
        "primary_role": str(dict(params or {}).get("primary_role") or "ligand"),
        "primary_context": str(dict(params or {}).get("primary_context") or "general"),
        "molecule_kind": str(dict(params or {}).get("molecule_kind") or "small_molecule"),
        "storage_resource": str(dict(params or {}).get("storage_resource") or RESOURCE_IMPORT_STATS),
    }
    yield from iter_import_chunks("ligand", params=params_map, config=config)


@job(
    task=materialize_import_rows,
    name="amdock_load_receptors_file_job",
    finalize=finish_row_import,
    params_model=LoadFileParams,
    executor="compute",
    supported_executors=AMDOCKVS_LOCAL_EXECUTORS,
    # feed_mode="durable_feed",
    output_spec=IMPORT_GRAPH_OUTPUT,
    task_label=import_label,
    output_flush_every=DEFAULT_OUTPUT_FLUSH_EVERY,
    store_results=False,
)
def load_receptors_file_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    params_map = {
        **dict(params or {}),
        "primary_role": str(dict(params or {}).get("primary_role") or "receptor"),
        "primary_context": str(dict(params or {}).get("primary_context") or "general"),
        "molecule_kind": str(dict(params or {}).get("molecule_kind") or "protein"),
        "storage_resource": str(dict(params or {}).get("storage_resource") or RESOURCE_IMPORT_STATS),
    }
    yield from iter_import_chunks("receptor", params=params_map, config=config)


@job(
    task=materialize_multithreaded_sdf_rows,
    name="amdock_load_ligands_multithreaded_sdf_job",
    finalize=finish_row_import,
    params_model=LoadMultithreadedSDFParams,
    executor="compute",
    supported_executors=AMDOCKVS_PROCESS_EXECUTORS,
    cpu_required=4,
    # feed_mode="durable_feed",
    output_spec=IMPORT_GRAPH_OUTPUT,
    task_label=import_label,
    output_flush_every=DEFAULT_OUTPUT_FLUSH_EVERY,
    store_results=False,
)
def load_ligands_multithreaded_sdf_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    parsed = LoadMultithreadedSDFParams.model_validate(dict(params or {}))
    params_map = parsed.model_dump(mode="python")
    storage_dir = _resolve_storage_dir(kind="ligand", params=params_map, config=config or {})
    defer_molecule_indexes(parsed.file_paths, config)
    for file_path in parsed.file_paths:
        resolved_file = Path(file_path).expanduser().resolve()
        if resolved_file.suffix.lower() != ".sdf":
            raise ValueError("load_ligands_multithreaded_sdf_job only supports .sdf files.")
        payload = MultithreadedSDFImportPayload(
            kind="ligand",
            file_path=resolved_file,
            storage_dir=storage_dir,
            num_threads=parsed.num_threads,
            import_batch_id=parsed.import_batch_ids.get(str(resolved_file)),
            primary_role=str(parsed.primary_role or "ligand"),
            primary_context=str(parsed.primary_context or "general"),
            molecule_kind=str(parsed.molecule_kind or "small_molecule"),
            prefilter=parsed.prefilter,
        ).model_dump(mode="json")
        payload["storage_dir"] = worker_output_dir(storage_dir)
        yield payload


class ShardLigandsParams(LoadFileParams):
    """The import params, with the batch size read as *source records per shard*."""

    batch_size: int = Field(ge=1, le=MAX_SHARD_RECORDS)
    generation_id: int | None = None  # the generation the shards go into
    run: str = ""  # fixed at submit: the parts of a resumed job are the ones it committed
    strata_capacities: dict[int, int] | None = None


def shard_ligand_chunks(params: dict, config: dict | None = None) -> Iterator[dict]:
    """The spans of the import, each with the part its worker writes: where, and under which id
    (submission + source + span, so a resume skips what committed)."""
    from uuid import uuid4

    params = dict(params or {})
    estimates = params.get("strata_capacities")
    if estimates is not None:
        from ms_flow.strata import reserve

        estimates = {int(scope): int(size) for scope, size in estimates.items()}
        db = (config or {})["project_db"]
        policy = params.get("prefilter")
        width = fan_out(ImportPrefilterPolicy.model_validate(policy) if policy else None)
        reserved = {}
    shard_dir = dict(dict(config or {}).get("project_resources") or {})[RESOURCE_SHARDS]["path"]
    run = str(params.get("run") or uuid4().hex[:12])
    params_map = {
        **params,
        "primary_role": "ligand",
        "molecule_kind": str(params.get("molecule_kind") or "small_molecule"),
        "batch_size": SHARD_IMPORT_SPAN_RECORDS,  # the chunk is a parse work-unit; the shard size is the part's
    }
    for chunk in iter_import_chunks("ligand", params=params_map, config=config, chunk_bytes=SHARD_MAX_BYTES,
                                    ramp=False):
        chunk["part"] = {"dir": worker_output_dir(shard_dir), "generation_id": params.get("generation_id"),
                         "shard_records": int(params["batch_size"]),
                         "id": f"{run}:{chunk.get('import_batch_id')}:{chunk.get('span_first_index')}"}
        if estimates is not None:
            scope = int(chunk["import_batch_id"])
            needed = (chunk["span_first_index"] + chunk["span_count"]) * width
            stop = reserved.get(scope, 0)
            if not stop or needed > stop:
                reserved[scope] = reserve(db, scope, max(needed, estimates.get(scope, 0), 1),
                                         block_size=STRATA_BLOCK if stop else 1, limit=_ID_LIMIT)
            if not chunk["span_count"]:
                chunk["part"]["strata_capacity"] = reserved[scope]
        yield chunk


@job(
    task=write_ligand_span_task,
    name="amdock_shard_ligands_job",
    finalize=finish_import,
    params_model=ShardLigandsParams,
    executor="compute",
    supported_executors=AMDOCKVS_LOCAL_EXECUTORS,
    task_label=import_label,
    # No output_spec: workers write the parts, `ShardImportWriter` commits them.
    result_handler_factory=shard_import_writer,
    output_flush_every=DEFAULT_OUTPUT_FLUSH_EVERY,
    store_results=False,
)
def shard_ligands_job(params: dict, config: dict | None = None) -> Iterator[dict]:
    """`htpvs` import: the library is split, not materialized. `molecules` is never touched."""
    yield from shard_ligand_chunks(params, config)


def estimate_import_chunks(file_path: str | Path, *, batch_size: int, ramp: bool = True) -> int:
    # approx=True: this only feeds the progress bar's declared total, and it runs on the GUI
    # thread at submit time — an exact scan of a big library froze the UI for seconds.
    expected_records = count_import_records(file_path, approx=True)
    return estimate_record_chunks(expected_records, batch_size, ramp=ramp)
