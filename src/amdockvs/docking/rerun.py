"""One current screening configuration per program; redocking keeps its comparisons."""
from __future__ import annotations

from ms_flow.core.data import catalog, states
from sqlmodel import select

from amdockvs.docking.protocols import DockingProtocolMetadata
from amdockvs.docking.results.dataset import DONE_KIND, docked_pairs, result_roles
from amdockvs.docking.results.repository import _decode_metadata, supersede_results
from amdockvs.models import DockingRun
from amdockvs.project.deletion import delete_results_by_ids, delete_results_where
from amdockvs.project.strata_store import DockingResultStore, ScreeningTargetStore, StrataMoleculeStore


class DockingProtocolConflictError(RuntimeError):
    code = "docking_protocol_conflict"

    def __init__(self, *, requested: dict, previous: list[dict]) -> None:
        self.requested_protocol = requested
        self.previous_protocols = previous
        labels = "; ".join(sorted({str(row["protocol_label"]) for row in previous}))
        super().__init__(
            f"Docking results already exist with another configuration: {labels}. "
            f"Requested: {requested.get('label') or requested['program']}. "
            "Run again with replace_existing=True to delete this program's previous docking "
            "results throughout the project and start over. Redocking results are preserved."
        )


def resolved_protocol(program, config: dict, metadata: dict | None) -> dict:
    payload = dict(metadata or {})
    payload.update(program=program.key, config=dict(config), hash="")
    payload.setdefault("label", program.label)
    return DockingProtocolMetadata.from_mapping(payload).as_metrics_payload()


def _program_runs(project_db, program, *, with_results: bool = True) -> list[DockingRun]:
    with project_db.get_session() as session:
        runs = list(session.exec(
            select(DockingRun).where(
                DockingRun.engine == program.docking_engine,
                DockingRun.run_kind == "screening",
            )
        ).all())
    runs = [run for run in runs if (_decode_metadata(run.protocol).get("program") or program.key) == program.key]
    if not with_results or not runs:
        return runs
    run_ids = [int(r.id) for r in runs if r.id is not None]
    result_run_ids = {int(r["docking_run_id"]) for r in DockingResultStore(project_db).list(docking_run_ids=run_ids)}
    target_run_ids = {
        int(t["docking_run_id"])
        for t in ScreeningTargetStore(project_db).list(docking_run_ids=run_ids)
        if str(t.get("state_keys") or "")
    }
    active_ids = result_run_ids | target_run_ids
    return [run for run in runs if run.id is not None and int(run.id) in active_ids]


def stored_protocol_hash(project_db, *, program, protocol_hash: str, runs: list[DockingRun] | None = None) -> str:
    """The hash a run of this configuration docks and skips under: `protocol_hash`, or the hash
    its results are stored under when an older project hashed the same configuration with fewer
    fields, so an unchanged saved configuration still resumes. Never raises a conflict: the run
    preview asks it too, and must count what the run will skip."""
    runs = _program_runs(project_db, program) if runs is None else runs
    if runs and len({run.protocol_hash for run in runs}) == 1:
        saved = _decode_metadata(runs[0].protocol)
        if saved.get("config") and resolved_protocol(
            program, program.validate_config(saved["config"]), saved,
        )["hash"] == protocol_hash:
            return str(runs[0].protocol_hash)
    return str(protocol_hash)


def check_protocol_conflict(project_db, *, program, protocol: dict, replace_existing: bool) -> bool:
    runs = _program_runs(project_db, program)
    protocol["hash"] = stored_protocol_hash(project_db, program=program, protocol_hash=protocol["hash"], runs=runs)
    previous = [run.model_dump(mode="python") for run in runs if run.protocol_hash != protocol["hash"]]
    if previous and not replace_existing:
        raise DockingProtocolConflictError(requested=protocol, previous=previous)
    return bool(previous)


def clear_previous_docking(project_db, *, program) -> None:
    """Delete screening results only after the caller explicitly confirms replacement."""
    run_ids = [int(run.id) for run in _program_runs(project_db, program, with_results=False) if run.id is not None]
    if not run_ids:
        return
    from amdockvs.screening.campaign import target_keys

    keys = target_keys(project_db, run_ids)
    run_set = set(run_ids)
    delete_results_where(project_db, lambda r: int(r["docking_run_id"]) in run_set)
    ScreeningTargetStore(project_db).delete_for_runs(run_ids)
    # The key's files and what it had done go together: nothing of it is left to resume from.
    for key in sorted(keys):
        for role in result_roles(key):
            catalog.remove(project_db, role)
        states.forget(project_db, DONE_KIND, key)


def supersede_shard_runs(project_db, *, docking_run_id: int | None, keys: set[str] | None = None) -> int:
    """A forced campaign completed: what it docked again replaces what older runs held for those
    shards, instead of sitting beside it."""
    if not docking_run_id:
        return 0
    with project_db.get_session() as session:
        current = session.get(DockingRun, int(docking_run_id))
    if current is None:
        return 0
    targets = ScreeningTargetStore(project_db).list()
    receptor_of = {
        key: int(t["receptor_entity_id"])
        for t in targets
        for key in str(t.get("state_keys") or "").split(",")
        if key
    }
    wanted = set(keys) if keys is not None else set(receptor_of)
    stale: set[tuple[int, int, int]] = set()  # (older run, receptor, shard)
    for key in sorted(wanted & set(receptor_of)):
        pairs = docked_pairs(project_db, [key])
        mine = {shard for run, shard in pairs if run == int(current.id)}
        stale |= {(run, receptor_of[key], shard) for run, shard in pairs
                  if run != int(current.id) and shard in mine}
    return _retire(project_db, current, stale)


def _retire(project_db, current: DockingRun, stale: set[tuple[int, int, int]]) -> int:
    """The materialized results and plan rows of what `stale` ((older run, receptor, shard))
    retires; the rows themselves stay, hidden by the newer ones."""
    if not stale:
        supersede_results(project_db, run_id=str(current.run_id))
        return 0
    # A retired shard is a span of record ids inside its import batch.
    spans: dict[tuple[int, int], list] = {
        (run, receptor): []
        for run, receptor, _shard in stale
    }
    for run, receptor, shard in sorted(stale):
        found = catalog.get_shard(project_db, int(shard))
        if found is not None:
            spans[(run, receptor)].append(
                (found.get("scope"), int(found["base_id"]), int(found["base_id"]) + int(found["slot_count"])))
    targets = ScreeningTargetStore(project_db).list()
    remaining = {
        (run, receptor)
        for key, receptor in (
            (key, int(t["receptor_entity_id"]))
            for t in targets
            for key in str(t.get("state_keys") or "").split(",")
            if key
        )
        for run, shard in docked_pairs(project_db, [key])
        if run != int(current.id) and (run, int(receptor), shard) not in stale
    }
    emptied = sorted({(run, receptor) for run, receptor in spans if (run, receptor) not in remaining})
    if emptied:
        ScreeningTargetStore(project_db).delete(emptied)
        emptied_set = set(emptied)
        delete_results_where(
            project_db,
            lambda r: (int(r["docking_run_id"]), int(r["receptor_molecule_id"])) in emptied_set,
        )
    orphaned = _results_of_retired_shards(project_db, spans)
    if orphaned:
        delete_results_by_ids(project_db, orphaned)
    supersede_results(project_db, run_id=str(current.run_id))
    return len(stale)


def _results_of_retired_shards(project_db, spans: dict[tuple[int, int], list]) -> list[int]:
    """The materialized results whose evidence just went: rows of an older run whose ligand is a
    record of a shard this run docked again, against that same receptor."""
    pairs = {key for key, members in spans.items() if members}
    if not pairs:
        return []
    run_ids = sorted({run for run, _ in pairs})
    res_rows = [
        r for r in DockingResultStore(project_db).list(docking_run_ids=run_ids)
        if (int(r["docking_run_id"]), int(r["receptor_molecule_id"])) in pairs
    ]
    if not res_rows:
        return []
    lig_ids = sorted({int(r["ligand_molecule_id"]) for r in res_rows})
    mols = StrataMoleculeStore(project_db).get_many(lig_ids)
    out: list[int] = []
    for r in res_rows:
        mol = mols.get(int(r["ligand_molecule_id"]))
        if mol is None:
            continue
        batch = mol.import_batch_id
        source_index = int(mol.source_index or 0)
        key = (int(r["docking_run_id"]), int(r["receptor_molecule_id"]))
        if any(scope == batch and low <= source_index < high for scope, low, high in spans.get(key, ())):
            out.append(int(r["id"]))
    return out
