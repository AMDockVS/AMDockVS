"""What a worker runs to dock a chunk of pairs.

No SQL and no job declaration here: a worker loads this module and nothing of `jobs`, `api` or `models`.
The ligand arrives as bytes and its poses leave as payloads: the programs read and write files,
and those live in scratch space only while the chunk runs.
"""
from __future__ import annotations

from contextlib import ExitStack, suppress
from pathlib import Path

from ms_flow.engine import chain, report, task
from ms_flow.payloads import PayloadGroup, PayloadPart, scratch_file

from amdockvs.core.constants import SERIES_POSES
from amdockvs.core.payloads import CODEC, read_placed
from amdockvs.core.paths import get_default_project_root
from amdockvs.core.rows import interaction_rows
from amdockvs.docking.results.tasks import detect_interactions
from amdockvs.docking.engines.registry import run_docking_chunk
from amdockvs.docking.rescoring import rescore_rows, sdf_records as _sdf_records


def _poses_as_payloads(rows: list[dict], keep: bool = False) -> list[dict]:
    """Each row's pose, its original record in the engine's SDF, as a part of one payload group
    per file (the poses of a pair are one needle, each with its own id); the pose files are deleted.

    With `keep` nothing is read and nothing is deleted: the row only says where its pose was left
    (`_pose`), for a run that brings home the poses of its best ligands alone (`top_poses`).
    """
    root = get_default_project_root()
    groups: dict[str, tuple[list[str], PayloadGroup]] = {}
    for row in rows:
        pose = str(row.pop("pose_path", "") or "")
        row["pose_payload_id"] = None
        if not pose:
            continue
        path = Path(pose) if Path(pose).is_absolute() or root is None else root / pose
        index = int((row.get("extra") or {}).get("pose_index", int(row.get("pose_rank") or 1) - 1))
        if keep:
            row["_pose"] = {"file": str(path), "index": index}
            continue
        if str(path) not in groups:
            records = _sdf_records(path.read_text(encoding="utf-8", errors="replace")) if path.is_file() else []
            groups[str(path)] = records, PayloadGroup(kind="sdf", series=SERIES_POSES, codec=CODEC)
        records, group = groups[str(path)]
        if 0 <= index < len(records):
            row["pose_payload_id"] = group.add(records[index].encode())
    for path in groups:
        _unlink(Path(path))
        _unlink(Path(path).with_suffix(".pdbqt"))  # Vina's own output, the SDF's source
    return rows


def _unlink(path: Path) -> None:
    with suppress(FileNotFoundError):
        path.unlink()


def dock_pairs(payload: dict, progress_cb=None):
    rigid = Path(str(payload.get("output_dir") or ".")) / "_rigid"  # meeko.dockable_ligand's copies
    with ExitStack() as scratch:
        pairs = []
        # A ligand that is a place is read from its container, sent whole where this runs.
        for pair in read_placed(payload.get("pairs") or (), "ligand"):
            pair = dict(pair)
            ligand = pair.pop("ligand", None)
            if ligand is not None:
                path = scratch.enter_context(scratch_file(ligand, ".pdbqt"))
                scratch.callback(_unlink, rigid / f"{path.stem}.rigid.pdbqt")
                pair["ligand_path"] = str(path)
            pairs.append(pair)
        rows = run_docking_chunk({**payload, "pairs": pairs}, progress_cb)
        # Rescoring applied with the docking: the pose files are still here, and only the
        # rescored value is kept — the search score it replaces is recorded nowhere.
        # ponytail: the first function of the list; a chain of them has no caller yet.
        rescoring = [str(item.get("program") or "")
                     for item in (payload.get("protocol_metadata") or {}).get("rescoring") or ()]
        if rescoring and rescoring[0]:
            rows = rescore_rows(rows, function=rescoring[0], pairs=pairs,
                                config=payload.get("engine_config"))
        rows = _poses_as_payloads(rows, keep=bool(payload.get("keep_poses")))
        if pairs and not any(row.get("score") is not None for row in rows):
            reason = next((row["error"] for row in rows if row.get("error")), "The engine returned no scores.")
            raise RuntimeError(f"Docking yielded no scored poses for {len(pairs)} pair(s). {reason}")
    # The receptor the pose was docked into, for what is computed from the pose later.
    receptors = {pair.get("receptor_id"): pair.get("receptor_payload_id") for pair in pairs}
    # And what it was docked against (`docking_input_key`), which skip_existing compares.
    keys = {(pair.get("receptor_id"), pair.get("ligand_id")): pair.get("input_key") or "" for pair in pairs}
    for row in rows:
        row["docking_run_id"] = payload.get("docking_run_id")
        row["receptor_payload_id"] = receptors.get(row.get("receptor_molecule_id"))
        row["input_key"] = keys.get((row.get("receptor_molecule_id"), row.get("ligand_molecule_id")), "")
    threshold = payload.get("hit_threshold")
    if threshold is None:
        return rows
    # The predicate half of the gate: stateless, so it runs where the poses are produced and
    # the non-hits never travel back. ponytail: the pair has no row, so a re-run with
    # skip_existing will dock it again — the campaign is capped anyway; add a "screened"
    # marker table if resuming a capped run matters.
    return [row for row in rows if row.get("score") is not None and float(row["score"]) <= float(threshold)]


# The steps of a docking chunk, each named after the table its rows go to (`DockingJobSpec.output_spec`).
# ponytail: `thread=True` is what the chain declares; the job decides per submit (`_waits_for_program`).
@task(thread=True)
def docking_results(payload: dict):
    return dock_pairs(payload, lambda percent: report(float(percent) / 100.0))


@task(thread=True)
def interaction_results(payload: dict, previous: dict):
    """The interactions of the poses just docked, when the chunk asks for them: the pose payload
    the docking row stores, in the receptor file the pair docked into."""
    if not payload.get("interactions"):
        return []
    files = {pair.get("receptor_payload_id"): Path(str(pair.get("receptor_path"))) for pair in payload.get("pairs") or ()}
    poses = [row for row in previous.get("docking_results") or ()
             if isinstance(row.get("pose_payload_id"), PayloadPart) and row.get("receptor_payload_id") in files]
    receptors = {key: (files[key].read_bytes(), files[key].suffix.lstrip(".") or "pdbqt")
                 for key in {row["receptor_payload_id"] for row in poses}}
    # ponytail: `.data` is the raw record: a group is only compressed when pickled, after the chain.
    found = detect_interactions([(row["pose_payload_id"].data, *receptors[row["receptor_payload_id"]])
                                 for row in poses])
    rows = []
    for row, interactions in zip(poses, found):
        if interactions is not None:  # the same part object: the sink stores it once, one id for both rows
            rows.extend(interaction_rows(row["receptor_payload_id"], row["pose_payload_id"], interactions))
    return rows


dock_with_interactions = chain(docking_results, interaction_results)


def dock_together(payloads: list[dict], run) -> list:
    """The chunks of one task (`autobatch`) docked as one: a program started once, each receptor's
    maps built once. Every chunk of a job says the same but its pairs (and report name, the first one's is kept). What `run` gives back goes
    to the chunk each row came from: a pose by its receptor and ligand, an interaction by its pose.
    """
    owner = {(pair.get("receptor_id"), pair.get("ligand_id")): place
             for place, payload in enumerate(payloads) for pair in payload.get("pairs") or ()}
    result = run({**payloads[0], "pairs": [pair for payload in payloads for pair in payload.get("pairs") or ()]})
    graph = isinstance(result, dict)
    parts = [{} if graph else [] for _ in payloads]
    poses = {}
    for node, rows in (result.items() if graph else [(None, result)]):
        for row in rows or ():
            key = (row.get("receptor_molecule_id"), row.get("ligand_molecule_id"))
            # ponytail: a row of neither kind goes with the first chunk, so it is still written.
            place = owner[key] if key in owner else poses.get(id(row.get("pose_payload_id")), 0)
            if key in owner and row.get("pose_payload_id") is not None:
                poses[id(row["pose_payload_id"])] = place
            (parts[place].setdefault(node, []) if graph else parts[place]).append(row)
    return parts


def _chunk_of(element: dict) -> dict:
    """A chunk of `docking_job` as a campaign's element has it: what its pairs share said once
    (`common`), each ligand where its pair says it is, in the payload containers sent there whole
    (read by `dock_pairs`)."""
    chunk = {key: value for key, value in element.items() if key != "common"}
    return {**chunk, "pairs": [{**element["common"], **pair} for pair in element["pairs"]]}


@task(thread=True)
def dock_rows(element: dict) -> dict:
    """An element of a docking campaign (`amdockvs.docking.campaign.dock_rows_campaign`): docked,
    with its poses, as it would be docked here."""
    return dock_with_interactions(_chunk_of(element))


# What a pose locator says of its row, so the stage that reads it names the row it belongs to.
_POSE_KEYS = ("docking_run_id", "receptor_molecule_id", "ligand_molecule_id", "pose_rank")


@task(thread=True)
def dock_rows_scores(element: dict) -> dict:
    """An element of a campaign that brings home only its best poses: docked as `dock_rows` docks
    it, and its poses left where the programs wrote them, each row saying where its own is.

    ponytail: a locator travels with every score (one small row each); what a big campaign cannot
    afford is the pose bytes, and those stay there until `top_poses` asks for some of them.
    """
    rows = dock_pairs({**_chunk_of(element), "keep_poses": True},
                      lambda percent: report(float(percent) / 100.0))
    poses = []
    for row in rows:
        pose = row.pop("_pose", None)
        if pose is not None:
            poses.append({**pose, "score": row.get("score"), **{key: row.get(key) for key in _POSE_KEYS}})
    return {"docking_results": rows, "poses": poses}


def top_poses(results, top_n: int, batch: int = 500):
    """The elements of a campaign's last stage: the poses of the `top_n` best ligands of its
    docking stage, each ligand ranked by its best score (as `docking.repository.top_ligands_spec`
    ranks them here). The poses of every other ligand stay on the host.

    Runs there, over what the docking stage left: it keeps the best `top_n` ligands seen so far,
    so a campaign of millions costs the memory of its Top-N, not of its library.
    """
    import heapq

    top = max(1, int(top_n))
    worst: list[tuple[float, int]] = []  # (-best score, ligand): the worst of the kept ones on top
    best: dict[int, float] = {}
    kept: dict[int, list[dict]] = {}
    for result in results:
        for pose in (result or {}).get("poses") or ():
            ligand, score = pose.get("ligand_molecule_id"), pose.get("score")
            if ligand is None or score is None:
                continue
            ligand, score = int(ligand), float(score)
            if ligand in kept:  # another target of the same ligand: it ranks by its best score
                kept[ligand].append(pose)
                if score < best[ligand]:
                    best[ligand] = score
                    worst = [(-best[other], other) for _, other in worst]
                    heapq.heapify(worst)
                continue
            if len(worst) >= top:
                if -worst[0][0] <= score:
                    continue
                gone = heapq.heappop(worst)[1]
                del best[gone], kept[gone]
            heapq.heappush(worst, (-score, ligand))
            best[ligand], kept[ligand] = score, [pose]
    chosen = [pose for ligand in sorted(best, key=best.__getitem__) for pose in kept[ligand]]
    for start in range(0, len(chosen), max(1, int(batch))):
        yield {"poses": chosen[start:start + max(1, int(batch))]}


@task()
def fetch_poses(payload: dict) -> dict:
    """The poses a campaign was asked for, read where its docking stage left them: the record of
    each as a payload for the row already brought home (`docking_poses`)."""
    files: dict[str, tuple[list[str], PayloadGroup]] = {}
    rows = []
    for pose in payload.get("poses") or ():
        path = Path(str(pose.get("file") or ""))
        if str(path) not in files:
            text = path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""
            files[str(path)] = _sdf_records(text), PayloadGroup(kind="sdf", series=SERIES_POSES, codec=CODEC)
        records, group = files[str(path)]
        index = int(pose.get("index") or 0)
        if 0 <= index < len(records):
            rows.append({**{key: pose.get(key) for key in _POSE_KEYS},
                         "pose_payload_id": group.add(records[index].encode())})
    return {"docking_poses": rows}
