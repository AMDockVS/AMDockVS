"""Docking on a cluster: the whole screening is one job of its queue.

Ligand rows (`dock_rows_campaign`): the chunks `docking_job` would run here, each ligand not its
bytes but where they are (`with_input_references`), the payload containers they live in sent
whole to the host (ms_flow sends a file once, and a host that has it is not sent it again); what
comes back is what that job writes, to the same tables.

With a `top_n` the poses stay there and only the scores come back; the campaign then ranks what
it docked and brings home the poses of its best `top_n` ligands alone (`docking.tasks.top_poses`),
which a screening of millions needs: a score is a row, a pose is a file.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from itertools import batched
from tempfile import TemporaryDirectory
from typing import Iterable, Iterator

from ms_flow.campaign import From, Stage, campaign
from ms_flow.runner import plain, unplain
from ms_flow.strata import Table

from amdockvs.core.jobs import configs, handler_output
from amdockvs.core.vocab import TargetState
from amdockvs.docking.jobs import MAX_CONSECUTIVE_DOCKING_FAILURES, DockingJobParams, DockingJobSpec, _supersede
from amdockvs.docking.repository import project_db_path
from amdockvs.docking.results.repository import find_docking_run
from amdockvs.docking.tasks import dock_rows, dock_rows_scores, fetch_poses, top_poses
from amdockvs.screening.campaign import reopen_run


def _elements(chunks: Iterable[dict], cpu: int) -> Iterator[dict]:
    """The chunks of `docking_job` as the elements of `dock_rows`: what the pairs of a chunk share
    (its receptor, its box) said once. Each ligand's place names its container as a `File`, what
    travels (`core.payloads.placed`)."""
    for chunk in chunks:
        pairs = [dict(pair) for pair in chunk["pairs"]]
        common = {key: value for key, value in pairs[0].items()
                  if key != "ligand" and all(key in pair and pair[key] == value for pair in pairs[1:])}
        yield {**chunk, "_cpu_required": cpu, "common": common,
               "pairs": [{key: value for key, value in pair.items() if key not in common} for pair in pairs]}


def pack_rows(chunks: Iterable[dict], folder: Path, cpu: int) -> Path:
    """The chunks of `docking_job` (made with `ligand_refs`) as the elements of `dock_rows`, in a
    manifest under `folder` (returned) named by its sha256: the same pairs, the same name, so a
    campaign submitted again is found. Read by the campaign each time it is submitted; removed when
    it completes, kept for Resume when it is stopped."""
    import pyarrow as pa

    folder.mkdir(parents=True, exist_ok=True)
    schema = pa.schema([("payload", pa.large_binary())])
    digest = hashlib.sha256()

    def batches():
        for block in batched(_elements(chunks, cpu), 256):
            payloads = [json.dumps(plain(item, "a docking chunk"), sort_keys=True).encode() for item in block]
            for payload in payloads:
                digest.update(payload)
                digest.update(b"\n")
            yield pa.record_batch([pa.array(payloads, type=schema[0].type)], schema=schema)

    with TemporaryDirectory(dir=folder) as scratch:
        staged = Path(scratch) / "elements.arrows"
        count = Table.write_batches(staged, schema, batches())
        if not count:
            raise RuntimeError("Nothing to dock: every pair in scope already has a result.")
        manifest = folder / f"{digest.hexdigest()[:16]}.arrows"
        if not (manifest.is_file() and Table.file(manifest).sidecar.is_file()):
            Table.file(staged).move(manifest)
        return manifest


def read_elements(path: Path) -> Iterator[dict]:
    if path.suffix == ".json":
        yield from unplain(json.loads(path.read_text(encoding="utf-8"))["elements"])
        return
    for batch in Table.file(path).batches(["payload"]):
        for payload in batch.column(0).to_pylist():
            yield unplain(json.loads(payload))


def transport_folder(project_db) -> Path:
    return project_db_path(project_db).parent / "cache" / "transport"


def clear_transport(project_db) -> int:
    """Every manifest campaigns of rows left for a queue, by hand (Project > Clear queue files): the
    ones canceled or failed lose their Resume. Returns the bytes freed."""
    folder = transport_folder(project_db)
    files = [path for path in folder.glob("*") if path.is_file()] if folder.is_dir() else []
    freed = sum(path.stat().st_size for path in files)
    for path in files:
        path.unlink(missing_ok=True)
    return freed


class DockRowsCampaignParams(DockingJobParams):
    """`DockingJobParams`, the manifest its chunks became when it was submitted (`pack_rows`), and
    how many of its ligands bring their poses home (`top_n`, 0 = all of them)."""

    elements: str
    top_n: int = 0


def _rows_ended(params: DockRowsCampaignParams, project, snapshot) -> None:
    """As `docking_job` ends (`_supersede`). Interrupted (this side closed), it goes on there."""
    if snapshot.status == "interrupted":
        return
    status = ("completed" if snapshot.status.startswith("completed")
              else TargetState.CANCELED if snapshot.status == "canceled" else TargetState.FAILED)
    _supersede(params.model_dump(mode="python"),
               {"project_db": configs[project]["project_db"], "terminal_status": status})
    # Canceled or failed, Resume submits it again from the same manifest: it stays until it completes.
    # One never resumed leaves its files in cache/transport until they are cleared (`clear_transport`).
    if status == "completed":
        Table.file(params.elements).unlink()


@campaign(name="amdock_dock_rows_campaign", params_model=DockRowsCampaignParams,
          output=handler_output(DockingJobSpec), finalize=_rows_ended)
def dock_rows_campaign(params: DockRowsCampaignParams, project) -> list[Stage]:
    path = Path(params.elements)
    if not path.is_file() or (path.suffix == ".arrows" and not Table.file(path).sidecar.is_file()):
        raise RuntimeError("Its ligands were packed for the queue and those files are gone (cleared, or "
                           "it ended before they were kept for Resume). Dock it again: what is docked is skipped.")
    project_db = configs[project]["project_db"]
    reopen_run(project_db, docking_run_id=find_docking_run(
        project_db, run_id=params.run_id, engine=params.engine, run_kind="screening",
        protocol_hash=str(params.protocol_metadata.hash or "")))
    elements = read_elements(path)
    limit = MAX_CONSECUTIVE_DOCKING_FAILURES
    if not params.top_n:
        return [Stage("vs", dock_rows, elements, max_consecutive_failures=limit)]
    # The poses of the best ligands come in a second stage, from the files the first one left there.
    return [Stage("vs", dock_rows_scores, elements, max_consecutive_failures=limit),
            Stage("top", fetch_poses, From("vs", top_poses, (int(params.top_n),)))]


__all__ = ["clear_transport", "DockRowsCampaignParams", "dock_rows_campaign", "pack_rows", "transport_folder"]
