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


def export_ligands_task(payload: dict, progress) -> int:
    """Export ligands of a project into a library; the tally goes where the GUI reads it."""
    from amdockvs.io.import_stats import write_import_stats
    from amdockvs.project.libraries import export_ligands

    tally = {}
    count = export_ligands(payload["project_db"], payload["library"], molecule_ids=payload["molecule_ids"],
                           parts=payload["parts"], marks=payload.get("marks", "active"), progress=progress, tally=tally)
    write_import_stats(payload["stats_dir"], tally, kind="export")
    return count


def import_project_receptors_task(payload: dict, progress) -> int:
    """Import receptors of another project or of a library, with their sites, preparations and complexes."""
    from ms_flow.api import ProjectStore

    from amdockvs.io.import_stats import write_import_stats
    from amdockvs.project.interchange import import_project_receptors

    target = ProjectStore.open_at(payload["destination"], storage_mode="strata")
    try:
        tally = {}
        count = import_project_receptors(target, payload["source_path"], molecule_ids=payload["molecule_ids"],
                                         progress=progress, tally=tally)
        write_import_stats(payload["stats_dir"], tally)
        return count
    finally:
        target.dispose()


def import_project_ligands_task(payload: dict, progress) -> int:
    """Import the ligands of another AMDockVS project, or filter one staged chunk of them."""
    if "stage_path" in payload:
        from amdockvs.project.project_import_filters import filter_chunk

        filter_chunk(payload, progress)
        return 0
    from ms_flow.api import ProjectStore

    from amdockvs.io.import_stats import write_import_stats
    from amdockvs.project.interchange import import_project_ligands

    target = ProjectStore.open_at(payload["destination"], storage_mode="strata")
    try:
        tally = {}
        count = import_project_ligands(target, payload["source_path"], operation=payload["operation"],
                                       progress=progress, tally=tally, **payload["options"])
        write_import_stats(payload["stats_dir"], tally)
        return count
    finally:
        target.dispose()
