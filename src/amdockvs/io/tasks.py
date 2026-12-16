"""What a worker runs to import: parse a batch of a file into rows, or filter a span of it into a shard.

No SQL and no job declaration here: a worker loads this module and nothing of `jobs`, `api` or `models`.
"""
from __future__ import annotations


from amdockvs.core.constants import AMDOCKVS_LOCAL_EXECUTORS, AMDOCKVS_PROCESS_EXECUTORS
from amdockvs.core.jobs import task
from amdockvs.io.shards import write_ligand_span
from amdockvs.io.transformers import (
    build_import_graph_payload,
    materialize_import_batch,
    materialize_multithreaded_sdf_file,
    offload_source_properties,
)


@task(
    name="amdock_materialize_import_batch",
    executor="compute",
    supported_executors=AMDOCKVS_LOCAL_EXECUTORS,
)
def materialize_import_rows(payload: dict, progress_cb=None):
    """Parse a raw import batch and materialize a graph payload for project storage."""
    rows = materialize_import_batch(payload, progress_cb=progress_cb)
    offload_source_properties(rows)
    return build_import_graph_payload(rows)


@task(
    name="amdock_materialize_multithreaded_sdf_file",
    executor="compute",
    supported_executors=AMDOCKVS_PROCESS_EXECUTORS,
    cpu_required=4,
)
def materialize_multithreaded_sdf_rows(payload: dict, progress_cb=None):
    """Parse a full SDF file with RDKit MultithreadedSDMolSupplier and materialize a graph payload."""
    rows = materialize_multithreaded_sdf_file(payload, progress_cb=progress_cb)
    offload_source_properties(rows)
    return build_import_graph_payload(rows)


@task(
    name="amdock_write_ligand_span",
    executor="compute",
    supported_executors=AMDOCKVS_LOCAL_EXECUTORS,
)
def write_ligand_span_task(payload: dict, progress_cb=None) -> list[dict]:
    """Filter one span of a source library and write it as a part; the parent commits it."""
    return write_ligand_span(payload)
