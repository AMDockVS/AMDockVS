"""What a worker runs to cluster: the packed fingerprints of a run into labels, rankings and its graph.

No SQL and no job declaration here: a worker loads this module and nothing of `jobs`, `api` or `models`.
"""
from __future__ import annotations

from pathlib import Path

from amdockvs.core.constants import AMDOCKVS_OFFLOADABLE_EXECUTORS
from amdockvs.core.jobs import task
from amdockvs.diversity.clustering import (
    PackedFingerprints,
    cluster_labels,
    cluster_multiround_labels,
    member_rankings,
    pick_representatives,
)


def _fingerprint_inputs(payload, count, nbits):
    import numpy as np
    from tempfile import TemporaryFile

    if "fingerprints" not in payload:  # older job journals point to NumPy files
        return (np.load(payload["ids_path"], mmap_mode="r")[:count],
                np.load(payload["fp_path"], mmap_mode="r")[:count])

    from ms_flow.strata import Table

    source = Table.file(payload["fingerprints"], sidecar=payload["fingerprints_index"])
    width = (nbits + 7) // 8
    scratch = Path(payload["output_dir"])
    scratch.mkdir(parents=True, exist_ok=True)
    with TemporaryFile(dir=scratch) as ids_file, TemporaryFile(dir=scratch) as fingerprints_file:
        ids = np.memmap(ids_file, mode="w+", dtype=np.int64, shape=(count,))
        packed = np.memmap(fingerprints_file, mode="w+", dtype=np.uint8, shape=(count, width))
        at = 0
        for batch in source.batches(["id", "fingerprint"]):
            end = at + batch.num_rows
            block = batch.column(1)
            ids[at:end] = batch.column(0).to_numpy()
            packed[at:end] = np.frombuffer(
                block.buffers()[1], dtype=np.uint8, count=batch.num_rows * width, offset=block.offset * width,
            ).reshape(-1, width)
            at = end
        if at != count:
            raise ValueError(f"Expected {count} fingerprints, received {at}.")
    return ids, packed


@task(
    name="amdock_cluster_molecules_batch",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def cluster_molecules_task(payload: dict) -> dict | list:
    """Cluster molecule fingerprints and emit clustering_results rows."""
    count = int(payload.get("count") or 0)
    if not count:
        return []
    nbits = int(payload.get("nbits") or 0)
    molecule_ids, packed = _fingerprint_inputs(payload, count, nbits)
    x_matrix = PackedFingerprints(packed, nbits)
    per_cluster = int(payload.get("per_cluster") or 1)
    # 0 is a valid threshold (one cluster), not "unset": only a missing key takes the default.
    threshold = float(payload["threshold"] if payload.get("threshold") is not None else 0.65)
    num_processes = int(payload.get("num_processes") or 1)
    method = str(payload.get("method") or "bitbirch")
    if num_processes > 1 and method != "bitbirch_gpu":
        # Large scope: parallel BitBIRCH (bblean multiround) across the CPUs mf reserved for us.
        # bitbirch_gpu batches on the GPU on its own, so the CPU fan-out does not apply to it.
        labels = cluster_multiround_labels(x_matrix, threshold=threshold, num_processes=num_processes)
    else:
        labels = cluster_labels(x_matrix, method=method, threshold=threshold)
    # Ranked once, here, while the fingerprints are at hand: picking representatives is a later,
    # separate step (DiversityAPI.pick_representatives) that only reads these two columns.
    similarity, centrality = member_rankings(x_matrix, labels)
    rep_indices = pick_representatives(labels, similarity, per_cluster=per_cluster)
    centroids = set(rep_indices)
    # Compute the 2-D PCA graph NOW (we already hold the fingerprints + labels) and persist it to the
    # run's Arrow table, so viewing the saved result never recomputes anything — the plot + cluster
    # sizes are read straight back. Best-effort: a sidecar failure must not lose the clustering rows.
    parts = _write_graph_sidecar(
        output_dir=str(payload.get("output_dir") or ""),
        run_id=str(payload.get("cluster_run_id") or ""),
        x_matrix=x_matrix, molecule_ids=molecule_ids, labels=labels, centroids=centroids,
        similarity=similarity, centrality=centrality,
        method=method, fp_type=str(payload.get("fp_type") or ""),
    )
    # Fingerprints are derivable: they are deleted at the end so no run leaves 256 B/mol behind.
    for key in ("fp_path", "ids_path"):
        if key in payload:
            Path(payload[key]).unlink(missing_ok=True)
    from ms_flow.strata import Table

    return {"run_id": str(payload.get("cluster_run_id") or ""),
            "graph_parts": [str(part) for part in parts],
            "sidecars": [str(Table.file(part).sidecar) for part in parts]}


def _write_graph_sidecar(
    *, output_dir: str, run_id: str, x_matrix, molecule_ids: list[int], labels, centroids: set,
    similarity=None, centrality=None, method: str = "", fp_type: str = "",
) -> list[Path]:
    """Write the run's chemical-universe graph (x, y, molecule_id, cluster_id, is_centroid) and each
    member's rankings (similarity, centrality: what representatives are picked from later) to
    Arrow parts. The PCA basis is fitted on a sub-sample and
    every point projected onto it (cheap). Computed here, once, so the GUI never recomputes it."""
    if not output_dir or not run_id:
        return []
    try:
        import random

        import numpy as np
        import pyarrow as pa
        from amdockvs.diversity.clustering import fit_project_2d, project_2d_onto
        from amdockvs.diversity.snapshots import stage

        n = len(molecule_ids)
        # sample straight off range(): materialising n boxed ints just to draw 2000 of them was
        # pure waste on a million-molecule library.
        fit_idx = list(range(n)) if n <= 2000 else random.Random(0).sample(range(n), 2000)
        _coords, _evr, basis = fit_project_2d(x_matrix[fit_idx])
        proj = project_2d_onto(x_matrix, basis)
        is_centroid = np.zeros(n, dtype=bool)
        if centroids:
            is_centroid[np.fromiter(centroids, dtype=np.int64, count=len(centroids))] = True
        table = pa.table({
            "x": np.asarray(proj[:, 0], dtype=np.float64),
            "y": np.asarray(proj[:, 1], dtype=np.float64),
            "molecule_id": np.asarray(molecule_ids, dtype=np.int64),
            "cluster_id": np.asarray(labels, dtype=np.int64),
            "is_centroid": is_centroid,
            "similarity": np.zeros(n, dtype=np.float32) if similarity is None else similarity,
            "centrality": pa.nulls(n, pa.float32()) if centrality is None else pa.array(centrality, from_pandas=True),
        })
        # The axes' explained variance travels in the file's own metadata, so registering the run
        # can label the saved plot with what this projection actually captured.
        return stage(output_dir, table, evr=[float(value) for value in _evr[:2]], method=method, fp_type=fp_type)
    except Exception:  # noqa: BLE001 — the graph is a nicety; never fail the clustering over it
        return []
