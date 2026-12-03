"""What a running campaign looks like from outside: its receptors, and how far each one is.

`docking_results` cannot answer this. In ranked mode it is empty until the run ends, and even
in streaming mode a receptor that has not produced a hit yet has no row anywhere — so the
Results view shows nothing while thousands of dockings are in flight. The plan is written when
the run is submitted and the counters move once per returned chunk, both in the parent.
"""

from __future__ import annotations

from typing import Any, Iterable, Mapping



from sqlmodel import select

from amdockvs.models import DockingRun
from amdockvs.core.vocab import TargetState
from amdockvs.project.strata_store import ScreeningTargetStore


def plan_targets(
    project_db,
    *,
    docking_run_id: int,
    receptors: Iterable[Mapping[str, Any]],
    ligands_total: int,
    engine: str = "",
) -> int:
    """One row per scheduled receptor. Idempotent: re-planning a run updates its plan."""
    rows: dict[int, dict[str, Any]] = {}
    for receptor in receptors:
        receptor_id = int(receptor.get("receptor_id") or 0)
        merged = rows.setdefault(receptor_id, {})
        for key in ("receptor_name", "ligands_total"):
            if receptor.get(key) is not None:
                merged[key] = receptor[key]
        if receptor.get("ligands_done") is not None:
            merged["ligands_done"] = int(merged.get("ligands_done") or 0) + int(receptor["ligands_done"])
        if receptor.get("state_key"):
            merged.setdefault("state_keys", set()).add(str(receptor["state_key"]))
    if not rows:
        return 0
    store = ScreeningTargetStore(project_db)
    existing_map = {
        int(r["receptor_entity_id"]): r
        for r in store.list(docking_run_id=int(docking_run_id))
    }
    upserts = []
    for receptor_id, receptor in rows.items():
        prev = existing_map.get(receptor_id, {})
        prev_keys = set(filter(None, str(prev.get("state_keys") or "").split(",")))
        merged_keys = sorted(receptor.get("state_keys", set()) | prev_keys)
        upserts.append({
            "docking_run_id": int(docking_run_id),
            "receptor_entity_id": receptor_id,
            "receptor_name": str(receptor.get("receptor_name") or prev.get("receptor_name") or ""),
            "engine": str(engine or prev.get("engine") or ""),
            "ligands_total": int(receptor.get("ligands_total") or ligands_total),
            "ligands_done": int(receptor["ligands_done"]) if receptor.get("ligands_done") is not None else int(prev.get("ligands_done") or 0),
            "hits": int(prev.get("hits") or 0),
            "imported": int(prev.get("imported") or 0),
            "state_keys": ",".join(merged_keys),
            "state": TargetState.SCHEDULED,
        })
    store.upsert(upserts)
    return len(rows)


def advance_target(project_db, *, docking_run_id: int, receptor_id: int, scored: int = 0, hits: int = 0,
                   imported: int = 0) -> None:
    """One chunk came back for this receptor. Additive, so a crash-resume cannot double-count
    what it never wrote. `imported` alone is the top-N landing as rows at the end: no state change."""
    store = ScreeningTargetStore(project_db)
    found = store.list(docking_run_id=int(docking_run_id), receptor_entity_id=int(receptor_id))
    if not found:
        return
    row = dict(found[0])
    row["ligands_done"] = int(row.get("ligands_done") or 0) + max(0, int(scored))
    row["hits"] = int(row.get("hits") or 0) + max(0, int(hits))
    row["imported"] = int(row.get("imported") or 0) + max(0, int(imported))
    if scored or hits:
        row["state"] = TargetState.RUNNING
    store.upsert([row])


def finish_run(project_db, *, docking_run_id: int | None) -> None:
    """The campaign closed: every receptor of this run is done, however far it got."""
    if docking_run_id is None:
        return
    store = ScreeningTargetStore(project_db)
    rows = [{**r, "state": TargetState.DONE} for r in store.list(docking_run_id=int(docking_run_id))]
    if rows:
        store.upsert(rows)


def reopen_run(project_db, *, docking_run_id: int | None) -> None:
    """A stopped run submitted again (Resume): its receptors that stopped are scheduled again."""
    if docking_run_id is None:
        return
    store = ScreeningTargetStore(project_db)
    rows = [
        {**r, "state": TargetState.SCHEDULED}
        for r in store.list(docking_run_id=int(docking_run_id), states=(TargetState.CANCELED, TargetState.FAILED))
    ]
    if rows:
        store.upsert(rows)


def stop_run(project_db, *, docking_run_id: int | None, state: str) -> None:
    """Expose a terminal job failure/cancellation in the campaign rows."""
    if state not in (TargetState.CANCELED, TargetState.FAILED):
        raise ValueError(f"Unsupported stopped campaign state: {state}")
    if docking_run_id is None:
        return
    store = ScreeningTargetStore(project_db)
    rows = [
        {**r, "state": state}
        for r in store.list(docking_run_id=int(docking_run_id))
        if r.get("state") not in (TargetState.DONE, TargetState.FAILED, TargetState.CANCELED)
    ]
    if rows:
        store.upsert(rows)


def list_targets(project_db, *, run_id: str | None = None, active_only: bool = False) -> list[dict[str, Any]]:
    """The campaign as rows for a table: receptor, ligands done of total, hits."""
    with project_db.get_session() as session:
        run_stmt = select(DockingRun.id, DockingRun.run_id)
        if run_id:
            run_stmt = run_stmt.where(DockingRun.run_id == str(run_id))
        run_map = {int(rid): str(submit) for rid, submit in session.exec(run_stmt).all() if rid is not None}
    if not run_map:
        return []
    rows = ScreeningTargetStore(project_db).list(
        docking_run_ids=list(run_map.keys()),
        states=(TargetState.SCHEDULED, TargetState.RUNNING) if active_only else None,
    )
    rows.sort(key=lambda r: (int(r["docking_run_id"]), int(r["receptor_entity_id"])))
    return [
        {
            "id": None,
            "run_id": run_map.get(int(row["docking_run_id"]), ""),
            "docking_run_id": int(row["docking_run_id"]),
            "receptor_molecule_id": int(row["receptor_entity_id"]),
            "receptor_name": str(row.get("receptor_name") or ""),
            "engine": str(row.get("engine") or ""),
            "ligands_total": int(row.get("ligands_total") or 0),
            "ligands_done": int(row.get("ligands_done") or 0),
            "pending": max(0, int(row.get("ligands_total") or 0) - int(row.get("ligands_done") or 0)),
            "hits": int(row.get("hits") or 0),
            "imported": int(row.get("imported") or 0),
            "state": str(row.get("state") or ""),
            "state_keys": str(row.get("state_keys") or ""),
        }
        for row in rows
    ]


__all__ = [
    "advance_target",
    "finish_run",
    "list_targets",
    "plan_targets",
    "stop_run",
]
