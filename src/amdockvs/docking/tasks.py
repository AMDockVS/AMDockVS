"""What a worker runs to dock a chunk of pairs.

No SQL and no job declaration here: a worker loads this module and nothing of `jobs`, `api` or `models`.
The ligand arrives as bytes and its poses leave as payloads: the programs read and write files,
and those live in scratch space only while the chunk runs.
"""
from __future__ import annotations

from contextlib import ExitStack, suppress
from pathlib import Path

from ms_flow.core.data.shard import PartWriter, PayloadKind, Serializer, Shard
from ms_flow.engine import chain, report, task
from ms_flow.payloads import PayloadGroup, PayloadPart, scratch_file

from amdockvs.core.constants import SERIES_POSES
from amdockvs.core.paths import get_default_project_root
from amdockvs.core.rows import interaction_rows
from amdockvs.docking.results.tasks import detect_interactions
from amdockvs.docking.engines.registry import run_docking_chunk
from amdockvs.docking.rescoring import rescore_rows, sdf_records as _sdf_records


def _poses_as_payloads(rows: list[dict]) -> list[dict]:
    """Each row's pose, its original record in the engine's SDF, as a part of one payload group
    per file (the poses of a pair are one needle, each with its own id); the pose files are deleted."""
    root = get_default_project_root()
    groups: dict[str, tuple[list[str], PayloadGroup]] = {}
    for row in rows:
        pose = str(row.pop("pose_path", "") or "")
        row["pose_payload_id"] = None
        if not pose:
            continue
        path = Path(pose) if Path(pose).is_absolute() or root is None else root / pose
        if str(path) not in groups:
            records = _sdf_records(path.read_text(encoding="utf-8", errors="replace")) if path.is_file() else []
            groups[str(path)] = records, PayloadGroup(kind="sdf", series=SERIES_POSES)
        records, group = groups[str(path)]
        index = int((row.get("extra") or {}).get("pose_index", int(row.get("pose_rank") or 1) - 1))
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
        for pair in payload.get("pairs") or ():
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
        rows = _poses_as_payloads(rows)
    # The receptor the pose was docked into, for what is computed from the pose later.
    receptors = {pair.get("receptor_id"): pair.get("receptor_payload_id") for pair in pairs}
    # And what it was docked against (`docking_input_key`), which skip_existing compares.
    keys = {(pair.get("receptor_id"), pair.get("ligand_id")): pair.get("input_key") or "" for pair in pairs}
    # And which ligand structure was docked, so a Build makes its results stale.
    ligands = {pair.get("ligand_id"): pair.get("ligand_payload_id") for pair in pairs}
    for row in rows:
        row["docking_run_id"] = payload.get("docking_run_id")
        row["receptor_payload_id"] = receptors.get(row.get("receptor_molecule_id"))
        row["ligand_payload_id"] = ligands.get(row.get("ligand_molecule_id"))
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
    # ponytail: `.data` is the raw record: a group is only compressed when pickled, after the chain.
    poses = [row for row in previous.get("docking_results") or ()
             if isinstance(row.get("pose_payload_id"), PayloadPart) and row.get("receptor_payload_id") in files]
    receptors = {key: (files[key].read_bytes(), files[key].suffix.lstrip(".") or "pdbqt")
                 for key in {row["receptor_payload_id"] for row in poses}}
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


@task()
def pack_transport(payload: dict, progress_cb=None) -> dict:
    """One transport shard of a run over rows (`amdockvs.docking.campaign.PackRowsJobSpec`): its
    ligands, in the order planned, written under `folder` and named by the sha256 of the file, so
    the same ligands make the same file. {"index", "path", "sha"}; nothing for an empty chunk."""
    import hashlib
    from uuid import uuid4

    from ms_flow.core.data import container

    from amdockvs.io.shards import SHARD_SUFFIX

    records = payload.get("records") or []
    if not records:
        return {}
    folder = Path(payload["folder"])
    folder.mkdir(parents=True, exist_ok=True)
    with PartWriter(folder / f".packing-{uuid4().hex}{SHARD_SUFFIX}", kind=PayloadKind.GENERIC_BYTES,
                    serializer=Serializer.RAW) as writer:
        for ligand_id, data in records:
            writer.add(int(ligand_id), bytes(data))
    digest = hashlib.sha256()
    with open(writer.path, "rb") as file:
        for block in iter(lambda: file.read(1 << 20), b""):
            digest.update(block)
    sha = digest.hexdigest()
    path = folder / f"{sha[:16]}{SHARD_SUFFIX}"  # a name; the manifest's `digests` keep the whole sha
    container.move(writer.path, path)  # its index goes with it
    return {"index": int(payload["index"]), "path": str(path), "sha": sha}


def dock_rows(element: dict) -> dict:
    """A chunk of `docking_job` on a cluster's queue (`amdockvs.docking.campaign.dock_rows_campaign`):
    what its pairs share said once (`common`), and their ligands read from the transport shard
    they travelled in (`ligands`: one or more, as a chunk may begin in one and end in another)."""
    ligands = {}
    for path in element["ligands"]:
        with Shard.open(path) as shard:
            ligands.update((record.id, bytes(record.view())) for record in shard)
    pairs = [{**element["common"], **pair} for pair in element["pairs"]]
    chunk = {key: value for key, value in element.items() if key not in ("ligands", "common")}
    return dock_with_interactions({**chunk, "pairs": [
        pair if "invalid_reason" in pair else {**pair, "ligand": ligands[pair["ligand_id"]]} for pair in pairs]})
