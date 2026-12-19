"""Reading docking results back out of the project database.

Everything here is a query over `docking_results` and `interaction_results`: hit lists,
stats, off-target grids, pivots. The write side lives in the jobs; this module only reads
(plus the two deletions the UI needs).
"""
from __future__ import annotations

import json
from collections import defaultdict
from typing import Any, Iterable, Mapping

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
from ms_flow.query import QuerySpec
from ms_flow.query import db_rows
from ms_flow.strata import IdSet
from ms_flow.table import Expr, all_of, coalesce, col, concat, if_else, lookup, sort_indices

from amdockvs.core.constants import (
    TABLE_CODES,
    TABLE_COMPLEXES,
    TABLE_DOCKING_RESULTS,
    TABLE_DOCKING_RUNS,
    TABLE_MOLECULES,
    TABLE_INTERACTION_RESULTS,
    TABLE_SCREENING_TARGETS,
)
from amdockvs.models import DockingRun
from amdockvs.models.codes import code_id
from amdockvs.docking.repository import _runs_spec, project_db_path
from amdockvs.docking.results.metrics import SCORE_METRICS
from amdockvs.project.deletion import delete_results_by_ids
from amdockvs.project.strata_query import (
    arrow_table,
    derived,
    plan_columns,
    plan_count,
    plan_frame,
    plan_rows,
    strata_ids,
)
from amdockvs.project.strata_store import DOCKING_RESULT_SCHEMA, DockingResultStore
from amdockvs.project.summaries import DockingHitSummary, DockingResultsStatsSummary, ReceptorDockingSummary


def docking_run_id(project_db, *, run_id: str, engine: str, run_kind: str, protocol: dict[str, Any]) -> int:
    """The `docking_runs` row a job's results point to, created the first time it is asked for."""
    values = {"run_id": str(run_id or ""), "engine": str(engine).strip().lower(),
              "run_kind": str(run_kind or "screening"), "protocol_hash": str(protocol.get("hash") or "")}
    with project_db.publish():
        project_db.insert_rows(DockingRun, [{
            **values, "protocol": dict(protocol),
            "protocol_label": str(protocol.get("label") or protocol.get("program") or values["engine"]),
        }], ignore_conflicts=True)
        return int(project_db.first(DockingRun, filters=values).id)


def find_docking_run(project_db, *, run_id: str, engine: str, run_kind: str, protocol_hash: str) -> int | None:
    """The `docking_runs` row a job created, or None when it never got to create one."""
    values = {"run_id": str(run_id or ""), "engine": str(engine).strip().lower(),
              "run_kind": str(run_kind or "screening"), "protocol_hash": str(protocol_hash or "")}
    found = project_db.first(DockingRun, filters=values)
    return found.id if found is not None else None


def _matching_runs(project_db, *, run_id=None, engine=None, run_kind=None, protocol_hash=None) -> list[int]:
    filters = {}
    if run_id is not None:
        filters["run_id"] = str(run_id)
    if engine:
        filters["engine"] = str(engine).strip().lower()
    if run_kind:
        filters["run_kind"] = str(run_kind)
    if protocol_hash:
        filters["protocol_hash"] = str(protocol_hash)
    return [int(row["id"]) for row in project_db.select_rows(DockingRun, fields=("id",), filters=filters)]


# --- "already computed" guard ------------------------------------------------
# A job's batch builder filters its inputs against the outputs that already exist, so
# re-running only computes what's missing.

def existing_result_pairs(
    project_db,
    *,
    engine: str,
    run_kind: str | None = None,
    protocol_hash: str | None = None,
) -> set[tuple[int, int, str]]:
    """`(receptor, ligand, input_key)` of the results there are: the key says what each was
    docked against, for the caller to compare with what it would dock now."""
    run_ids = _matching_runs(project_db, engine=engine, run_kind=run_kind,
                             protocol_hash=str(protocol_hash or "").strip())
    if not run_ids:
        return set()
    rows = DockingResultStore(project_db).list(docking_run_ids=run_ids)
    return {
        (int(r["receptor_molecule_id"]), int(r["ligand_molecule_id"]), str(r.get("input_key") or ""))
        for r in rows
        if r.get("score") is not None
    }


def _results(project_db, *columns: str) -> pa.Table:
    table = arrow_table(project_db, TABLE_DOCKING_RESULTS, columns)
    return table if table.num_columns else DOCKING_RESULT_SCHEMA.empty_table()


def _run(name: str) -> Expr:
    """A column of the row's docking run (``amd_docking_runs``)."""
    return lookup(col("docking_run_id"), TABLE_DOCKING_RUNS, "id", name)


def _code(expr: Expr) -> Expr:
    """A coded column read back as its name ('' for none)."""
    return coalesce(lookup(expr, TABLE_CODES, "id", "name"), "")


def _name(column: str) -> Expr:
    return coalesce(lookup(col(column), TABLE_MOLECULES, "id", "name"), "")


def _pair(table: pa.Table):
    """One integer per (receptor, ligand): what counts as a docked pair."""
    return pc.add(pc.multiply(pc.cast(table["receptor_molecule_id"], pa.int64()), 1 << 32),
                  pc.cast(table["ligand_molecule_id"], pa.int64()))


def has_docking_results(project_db) -> bool:
    """Check for a result row or a completed screening fragment without counting the library."""
    if plan_count(project_db, TABLE_DOCKING_RESULTS):
        return True
    # Campaign outputs can also be registered as fragments.
    return bool(db_rows(project_db, "ms_containers", fields=("id",),
                        filters={"role__startswith": "table:dock-"}, limit=1))


def count_docking_results(project_db, *, run_id: str = "", score_lte: float | None = None) -> int:
    """How many result rows a run has already written (optionally, only the ones under a score).

    This is what a capped run asks between chunks: the answer lives in the database because
    the rows are written there by the sink, in another process than the feed.
    """
    clauses = []
    if str(run_id).strip():
        clauses.append(_run("run_id") == str(run_id).strip())
    if score_lte is not None:
        clauses.append(col("score") <= float(score_lte))
    return plan_count(project_db, TABLE_DOCKING_RESULTS, all_of(clauses) if clauses else None)


def list_docking_result_rows(
    project_db,
    *,
    result_ids: Iterable[int] = (),
    run_id: str = "",
    receptor_id: int | None = None,
    score_lte: float | None = None,
    pose_rank: int | None = None,
) -> list[dict[str, Any]]:
    """Poses with a structure and a score, for the interaction and diagram jobs."""
    run_ids: list[int] | None = None
    if str(run_id).strip():
        run_ids = _matching_runs(project_db, run_id=str(run_id).strip())
        if not run_ids:
            return []
    rows = DockingResultStore(project_db).list(
        docking_run_ids=run_ids,
        receptor_molecule_id=None if receptor_id is None else int(receptor_id),
        pose_rank=None if pose_rank is None else int(pose_rank),
    )
    ids_set = {int(value) for value in result_ids if int(value) > 0}
    matched = []
    for r in rows:
        if r.get("score") is None or r.get("pose_payload_id") is None:
            continue
        if ids_set and int(r.get("id") or 0) not in ids_set:
            continue
        if score_lte is not None and float(r["score"]) > float(score_lte):
            continue
        matched.append(DockingResultStore.to_record(r).model_dump(mode="python"))
    matched.sort(key=lambda d: int(d.get("id") or 0))
    return matched


def supersede_results(project_db, *, run_id: str) -> int:
    """Forced re-run: drop the older rows of the pairs this run has results for, so a re-dock
    replaces instead of duplicating. A pair the run did not get to keeps what it had: nothing is
    deleted before its replacement is stored. What was computed from a dropped row (its
    interactions) goes with it: the new row has them only if they are computed again."""
    run = str(run_id).strip()
    if not run:
        return 0
    rows = plan_columns(project_db, _results(
        project_db, "id", "docking_run_id", "receptor_molecule_id", "ligand_molecule_id", "error"), {
        "run": _run("run_id"),
        # the same pair docked by the same program (engine, kind, protocol)
        "group": concat(col("receptor_molecule_id"), ":", col("ligand_molecule_id"), ":", _run("engine"),
                        ":", _run("run_kind"), ":", _run("protocol_hash")),
    })
    if not rows.num_rows:
        return 0
    new = pc.unique(rows.filter(pc.and_(pc.equal(rows["run"], run), _kept_rows(rows)))["group"])
    older = rows.filter(pc.and_(pc.not_equal(rows["run"], run), pc.is_in(rows["group"], value_set=new)))
    if not older.num_rows:
        return 0
    return delete_results_by_ids(project_db, older["id"].to_pylist())


def drop_redocked_pairs(project_db, *, docking_run_id: int, receptor_ids: Iterable[int], ligand_scope: QuerySpec,
                        engine: str, protocol_hash: str) -> int:
    """A forced re-dock starts clean: the results its pairs have from other runs of the program go
    when it starts, so they never mix with the new ones. The run's own rows stay: resumed, it
    does not wipe what it already docked."""
    receptors = [int(value) for value in receptor_ids]
    if not protocol_hash or not receptors:
        return 0
    spec = QuerySpec(table=TABLE_DOCKING_RESULTS, fields=("id",), filters={
        "receptor_molecule_id__in": receptors,
        "ligand_molecule_id__in_subquery": ligand_scope,
        "docking_run_id__in_subquery": _runs_spec(engine, "screening", protocol_hash),
        "docking_run_id__ne": int(docking_run_id),
    })
    ids = strata_ids(project_db, spec)
    if not ids:
        return 0
    return delete_results_by_ids(project_db, ids)


# --- Docking results ---------------------------------------------------------------
# Plans over Arrow: the run, the molecule names and the complex are lookups, the
# aggregates group_by over the results table.

def _decode_metadata(raw_metadata: str | None) -> dict[str, Any]:
    if isinstance(raw_metadata, dict):
        return dict(raw_metadata)
    if not raw_metadata:
        return {}
    try:
        parsed = json.loads(raw_metadata)
    except json.JSONDecodeError:
        return {"raw_metadata_json": raw_metadata}
    return parsed if isinstance(parsed, dict) else {"value": parsed}


def complexes_by_pair_table(project_db) -> pa.Table:
    """The complexes keyed ``receptor:ligand``: what a result's reference structures come from."""
    table = arrow_table(project_db, TABLE_COMPLEXES)
    if not table.num_rows:
        return pa.table({"key": pa.array([], pa.string()), "id": pa.array([], pa.int64()),
                         "reference_ligand_payload_id": pa.array([], pa.int64()),
                         "reference_receptor_payload_id": pa.array([], pa.int64())})
    key = pc.binary_join_element_wise(pc.cast(table["receptor_molecule_id"], pa.string()),
                                      pc.cast(table["ligand_molecule_id"], pa.string()), ":")
    return table.select(["id", "reference_ligand_payload_id", "reference_receptor_payload_id"]).append_column("key", key)


def _complex(name: str) -> Expr:
    key = concat(col("receptor_molecule_id"), ":", col("ligand_molecule_id"))
    return lookup(key, derived(complexes_by_pair_table), "key", name)


# What a hit shows beyond the result row's own columns.
_HIT_COLUMNS = {
    "complex_id": coalesce(col("complex_id"), _complex("id")),
    "run_kind": _code(_run("run_kind")),
    "engine": _code(_run("engine")),
    "protocol_label": _run("protocol_label"),
    "protocol_hash": _run("protocol_hash"),
    "created_at": _run("created_at"),
    "ligand_name": _name("ligand_molecule_id"),
    "receptor_name": _name("receptor_molecule_id"),
    "reference_ligand_payload_id": _complex("reference_ligand_payload_id"),
    "reference_receptor_payload_id": _complex("reference_receptor_payload_id"),
}
# Nulls last, then best score, as the hit lists read.
_BEST_FIRST = ((col("score").is_null(), "ascending"), (col("score"), "ascending"))


def _kept_rows(table: pa.Table) -> pa.ChunkedArray:
    """`kept_results` over a table already read."""
    return pc.equal(pc.fill_null(table["error"], ""), "")


def kept_results() -> Expr:
    """A result the engine kept. A pose with no score is one of them: a program may score nothing
    (its poses are rescored later), and says a pair failed with an error, not with a null score."""
    return coalesce(col("error"), "") == ""


def _hit_where(
    *,
    receptor_id: int | None = None,
    ligand_id: int | None = None,
    only_completed: bool = False,
    score_lte: float | None = None,
    metric_key: str | None = None,
    metric_lte: float | None = None,
    metric_gte: float | None = None,
    metric_filters: list[tuple[str, str, float]] | None = None,
    run_kind: str | None = None,
    protocol_hash: str | None = None,
    exclude_run_kind: str | None = None,
) -> Expr:
    clauses = [_run("id").is_valid()]  # a result whose run is gone is not a hit
    if only_completed:
        clauses.append(kept_results())
    if receptor_id is not None:
        clauses.append(col("receptor_molecule_id") == int(receptor_id))
    if ligand_id is not None:
        clauses.append(col("ligand_molecule_id") == int(ligand_id))
    if run_kind:
        clauses.append(_run("run_kind") == code_id("run_kind", run_kind))
    if exclude_run_kind:
        clauses.append(_run("run_kind") != code_id("run_kind", exclude_run_kind))
    if protocol_hash is not None:
        clauses.append(_run("protocol_hash") == str(protocol_hash))
    if score_lte is not None:
        clauses.append(col("score") <= float(score_lte))
    metric = _metric_expr(metric_key)
    if metric is not None:
        if metric_lte is not None:
            clauses.append(metric <= float(metric_lte))
        if metric_gte is not None:
            clauses.append(metric >= float(metric_gte))
    # Additive conditions from the results view's filter chips: they AND together, and two of
    # them on the same field ("gte" + "lte") are how a range gets expressed.
    for field, op, value in list(metric_filters or []):
        expr = _filter_expr(field)
        if expr is not None and op in ("gte", "lte"):
            clauses.append(expr >= float(value) if op == "gte" else expr <= float(value))
    return all_of(clauses)


# A filterable metric -> its column; LLE keeps its older name in the UI.
_RESULT_METRIC_COLUMNS = {key: key for key in SCORE_METRICS} | {"lipophilic_efficiency": "lle"}


def _filter_expr(field: str | None) -> Expr | None:
    """A filterable result field: the score column, or one of the metric columns."""
    key = str(field or "").strip()
    return col("score") if key == "score" else _metric_expr(key)


def _metric_expr(metric_key: str | None) -> Expr | None:
    column = _RESULT_METRIC_COLUMNS.get(str(metric_key or "").strip())
    return None if column is None else col(column)


def _float_or_none(value: Any) -> float | None:
    if value is None:
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def get_docking_results_stats(project_db) -> DockingResultsStatsSummary:
    results = _results(project_db, "receptor_molecule_id", "ligand_molecule_id", "score", "error")
    # A "result" is a docked receptor-ligand PAIR, not a pose row (N poses per pair).
    # A failed pair is stored as a single row carrying its error (see run_vina_docking_rows).
    pairs = _pair(results)
    total = pc.count_distinct(pairs).as_py()
    completed = pc.count_distinct(pairs.filter(_kept_rows(results))).as_py()
    bounds = pc.min_max(results["score"])
    return DockingResultsStatsSummary(
        total_results=total,
        completed_results=completed,
        failed_results=total - completed,
        pending_results=0,
        unique_ligands=pc.count_distinct(results["ligand_molecule_id"]).as_py(),
        unique_receptors=pc.count_distinct(results["receptor_molecule_id"]).as_py(),
        best_score=_float_or_none(bounds["min"].as_py()),
        avg_score=_float_or_none(pc.mean(results["score"]).as_py()),
        worst_score=_float_or_none(bounds["max"].as_py()),
    )


def _hits(project_db, *, where: Expr, order, offset: int = 0, limit: int | None = None) -> list[DockingHitSummary]:
    rows = plan_rows(project_db, TABLE_DOCKING_RESULTS, where=where, order=order, columns=_HIT_COLUMNS,
                     offset=max(0, int(offset)), limit=limit)
    return [_hit_summary(project_db, row) for row in rows]


def list_results(project_db, *, limit: int = 5000, offset: int = 0) -> list[DockingHitSummary]:
    # One summary per docked receptor-ligand PAIR: the selected pose (pose_rank=1 = best
    # score). Failed pairs never reach the table (they go to the run report), so every row
    # here is a completed result. Bounded: a screening has as many rows here as pairs docked.
    return _hits(project_db, where=_hit_where(only_completed=True) & (col("pose_rank") == 1), order=(
        (col("receptor_molecule_id"), "ascending"), (col("ligand_molecule_id"), "ascending"),
        (_run("protocol_label"), "ascending"), (col("pose_rank"), "ascending"),
    ), offset=offset, limit=max(1, int(limit)))


def _hit_summary(project_db, row: dict[str, Any]) -> DockingHitSummary:
    return DockingHitSummary(
        result_id=int(row.get("id") or 0),
        complex_id=None if row.get("complex_id") is None else int(row.get("complex_id")),
        run_kind=str(row.get("run_kind") or "screening"),
        ligand_id=int(row.get("ligand_molecule_id") or 0),
        ligand_name=str(row.get("ligand_name") or ""),
        receptor_id=int(row.get("receptor_molecule_id") or 0),
        receptor_name=str(row.get("receptor_name") or ""),
        engine=str(row.get("engine") or ""),
        protocol_label=str(row.get("protocol_label") or ""),
        protocol_hash=str(row.get("protocol_hash") or ""),
        score=_float_or_none(row.get("score")),
        rmsd_vs_reference=_float_or_none(row.get("rmsd_vs_reference")),
        ligand_efficiency=_float_or_none(row.get("ligand_efficiency")),
        predicted_ki_m=None if row.get("predicted_pki") is None else 10.0 ** -float(row["predicted_pki"]),
        predicted_pki=_float_or_none(row.get("predicted_pki")),
        lipophilic_efficiency=_float_or_none(row.get("lle")),
        fit_quality=_float_or_none(row.get("fit_quality")),
        bei=_float_or_none(row.get("bei")),
        sei=_float_or_none(row.get("sei")),
        status="failed" if row.get("error") else "completed",
        error=str(row.get("error") or ""),
        pose_payload_id=row.get("pose_payload_id"),
        receptor_payload_id=row.get("receptor_payload_id"),
        reference_ligand_payload_id=row.get("reference_ligand_payload_id"),
        reference_receptor_payload_id=row.get("reference_receptor_payload_id"),
        metadata=_decode_metadata(row.get("extra_json")),
        pose_rank=int(row.get("pose_rank") or 1),
        created_at=row.get("created_at"),
    ).of_project(project_db)


def list_top_hits(
    project_db,
    *,
    limit: int = 25,
    offset: int = 0,
    **filters: Any,
) -> list[DockingHitSummary]:
    """Hits by best score; ``filters``: :func:`_hit_where`'s (``only_completed`` on by default)."""
    filters.setdefault("only_completed", True)
    return _hits(project_db, where=_hit_where(**filters), order=(*_BEST_FIRST, (col("id"), "descending")),
                 offset=offset, limit=max(1, int(limit)))


def get_hit(project_db, *, result_id: int) -> DockingHitSummary | None:
    """Hydrate one selected pose for the detail panel and molecular viewer."""
    hits = _hits(project_db, where=_hit_where() & (col("id") == int(result_id)), order=(), limit=1)
    return hits[0] if hits else None


def list_ligand_result_summaries(
    project_db,
    *,
    limit: int = 200,
    offset: int = 0,
    **filters: Any,
) -> list[tuple[DockingHitSummary, int]]:
    """One row per ligand — its best pose plus how many poses it has — paginated.
    ``filters``: :func:`_hit_where`'s."""
    frame, _lookups = plan_frame(project_db, TABLE_DOCKING_RESULTS, _hit_where(**filters),
                                 need=("id", "ligand_molecule_id", "score"))
    if not frame.num_rows:
        return []
    frame = frame.take(sort_indices(frame, ((col("ligand_molecule_id"), "ascending"), *_BEST_FIRST,
                                            (col("id"), "ascending"))))
    ligands = frame["ligand_molecule_id"].to_numpy()
    starts = np.flatnonzero(np.r_[True, ligands[1:] != ligands[:-1]])
    best = frame.take(pa.array(starts)).append_column("pose_count", pa.array(np.diff(np.r_[starts, len(ligands)])))
    start, limit = max(0, int(offset)), max(1, int(limit))
    best = best.take(sort_indices(best, (*_BEST_FIRST, (col("ligand_molecule_id"), "ascending")),
                                  n=start + limit)).slice(start)
    poses = dict(zip(best["id"].to_pylist(), best["pose_count"].to_pylist()))
    page = plan_columns(project_db, arrow_table(project_db, TABLE_DOCKING_RESULTS, ids=poses), _HIT_COLUMNS)
    rows = {row["id"]: row for row in page.to_pylist()}
    return [(_hit_summary(project_db, rows[i]), count) for i, count in poses.items() if i in rows]


def _run_ids(project_db, table: str, where: Expr | None) -> list:
    frame = plan_frame(project_db, table, where, need=("docking_run_id",))[0]
    return pc.unique(frame["docking_run_id"]).to_pylist() if frame.num_rows else []


def list_result_protocols(
    project_db,
    *,
    receptor_id: int | None = None,
    exclude_run_kind: str | None = "redocking",
) -> list[tuple[str, str]]:
    """Distinct (protocol_hash, label) present in results or plans — cheap combo source so the
    results view filters by protocol instead of scanning a client-side window."""
    # The runs that have a result or a plan (for that receptor): a campaign still running has
    # no rows yet, but its program must be pickable to watch how far it got.
    of = None if receptor_id is None else int(receptor_id)
    used = {*_run_ids(project_db, TABLE_DOCKING_RESULTS, None if of is None else col("receptor_molecule_id") == of),
            *_run_ids(project_db, TABLE_SCREENING_TARGETS, None if of is None else col("receptor_entity_id") == of)}
    if not used:
        return []
    where = col("id").isin(sorted(used))
    if exclude_run_kind:
        where = where & (col("run_kind") != code_id("run_kind", exclude_run_kind))
    by_hash: dict[str, str] = {}
    for row in plan_rows(project_db, TABLE_DOCKING_RUNS, where=where, columns={"engine": _code(col("engine"))}):
        by_hash.setdefault(str(row.get("protocol_hash") or ""),
                           str(row.get("protocol_label") or row.get("engine") or "default"))
    return sorted(by_hash.items(), key=lambda item: item[1].lower())


def list_offtarget_rows(
    project_db,
    *,
    receptor_ids: list[int] | None = None,
    ligand_ids: list[int] | None = None,
    protocol_hash: str | None = None,
    limit: int = 50000,
) -> list[dict[str, Any]]:
    """Flat per-pose rows for the ligand-centric off-target matrix: one dict per
    (ligand, receptor, pose) with score, ligand efficiency and the payload ids of pose, receptor, ligand.
    With `protocol_hash`, only the screening poses of that protocol (what the matrix compares)."""
    clauses = []
    if protocol_hash is not None:
        clauses += [_run("run_kind") != code_id("run_kind", "redocking"), _run("protocol_hash") == str(protocol_hash)]
    if receptor_ids:
        clauses.append(col("receptor_molecule_id").isin([int(i) for i in receptor_ids]))
    if ligand_ids:
        clauses.append(col("ligand_molecule_id").isin([int(i) for i in ligand_ids]))
    rows = plan_rows(project_db, TABLE_DOCKING_RESULTS, where=all_of(clauses) if clauses else None, order=(
        (col("ligand_molecule_id"), "ascending"), (col("receptor_molecule_id"), "ascending"),
        (col("pose_rank"), "ascending"),
    ), limit=max(1, int(limit)), columns={"ligand_name": _name("ligand_molecule_id"),
                                          "receptor_name": _name("receptor_molecule_id")})
    return [
        {
            "ligand_id": int(row.get("ligand_molecule_id") or 0),
            "ligand_name": str(row.get("ligand_name") or ""),
            "receptor_id": int(row.get("receptor_molecule_id") or 0),
            "receptor_name": str(row.get("receptor_name") or ""),
            "pose_rank": int(row.get("pose_rank") or 1),
            "score": _float_or_none(row.get("score")),
            "ligand_efficiency": _float_or_none(row.get("ligand_efficiency")),
            "pose_payload_id": row.get("pose_payload_id"),
            "receptor_payload_id": row.get("receptor_payload_id"),
        }
        for row in rows
    ]


def max_pose_rank(project_db, *, receptor_ids: list[int]) -> int:
    """The deepest pose any of these receptors has: the off-target pose selector's range."""
    frame = plan_frame(project_db, TABLE_DOCKING_RESULTS,
                       col("receptor_molecule_id").isin([int(i) for i in receptor_ids]), need=("pose_rank",))[0]
    return int((pc.max(frame["pose_rank"]).as_py() if frame.num_rows else None) or 1)


def _pose_payloads(project_db, result_ids) -> list:
    frame = arrow_table(project_db, TABLE_DOCKING_RESULTS, ids=result_ids)
    return frame["pose_payload_id"].drop_null().to_pylist() if frame.num_rows else []


def list_interactions(project_db, *, result_id: int) -> list[dict[str, Any]]:
    poses = _pose_payloads(project_db, [int(result_id)])
    if not poses:
        return []
    rows = plan_rows(project_db, TABLE_INTERACTION_RESULTS, where=col("pose_payload_id") == poses[0], order=(
        (col("interaction_type"), "ascending"), (col("residue_index"), "ascending"), (col("distance"), "ascending")))
    return [
        {
            "interaction_type": str(row.get("interaction_type") or ""),
            "residue": str(row.get("residue") or ""),
            "residue_index": int(row.get("residue_index") or 0),
            "distance": _float_or_none(row.get("distance")),
            "geometry": _decode_metadata(row.get("geometry_json")),
        }
        for row in rows
    ]


def _counts(frame: pa.Table, label: pa.Array, limit: int | None = None) -> list[dict[str, Any]]:
    """Per label: how many poses have it and how many interactions, most poses first."""
    grouped = pa.table({"label": label, "pose": frame["pose_payload_id"]}).group_by("label").aggregate(
        [("pose", "count_distinct"), ("pose", "count")])
    grouped = grouped.sort_by([("pose_count_distinct", "descending"), ("pose_count", "descending"),
                               ("label", "ascending")])
    return [{"label": str(label or ""), "hit_count": int(hits), "interaction_count": int(count)}
            for label, hits, count in zip(*(grouped[n].to_pylist() for n in
                                            ("label", "pose_count_distinct", "pose_count")))][:limit]


def interaction_stats(project_db, *, result_ids: list[int] | None = None) -> dict[str, list[dict[str, Any]]]:
    ids = [int(value) for value in (result_ids or []) if int(value) > 0]
    where = coalesce(col("interaction_type"), "") != "none"
    if ids:
        where = where & col("pose_payload_id").isin(_pose_payloads(project_db, ids))
    frame = plan_frame(project_db, TABLE_INTERACTION_RESULTS, where)[0]
    if not frame.num_rows:
        return {"by_type": [], "by_residue": []}
    residue, index = coalesce(col("residue"), ""), coalesce(col("residue_index"), 0)
    label = if_else((residue != "") & (index > 0), concat(residue, col("residue_index")),
                    if_else(residue != "", residue, col("residue_index").as_string()))
    return {"by_type": _counts(frame, frame["interaction_type"]),
            "by_residue": _counts(frame, label.evaluate(frame), limit=25)}


def pivot_availability(project_db) -> dict[str, bool]:
    """What the Docking Results pivots have data for. A pivot is gated on being
    *populated*, never on whether a run happened: molecules and runs keep arriving, so
    "you have not redocked yet" has to stop being true the moment you have."""
    results = _results(project_db, "docking_run_id", "receptor_molecule_id", "ligand_molecule_id")
    kinds = plan_columns(project_db, results, {"kind": _run("run_kind")})
    kind = kinds["kind"] if results.num_rows else pa.array([], pa.int64())
    redocking = code_id("run_kind", "redocking")
    return {
        # A campaign's receptors are on screen from the moment they are scheduled, so the
        # pivot has something to show long before the first result row exists.
        "hits": bool(pc.any(pc.not_equal(kind, redocking)).as_py())
                or arrow_table(project_db, TABLE_SCREENING_TARGETS).num_rows > 0,
        "redocking": bool(pc.any(pc.equal(kind, redocking)).as_py()),
        # some ligand docked on more than one receptor
        "offtarget": pc.count_distinct(_pair(results)).as_py() > pc.count_distinct(results["ligand_molecule_id"]).as_py(),
    }


def count_docked_pairs(
    project_db,
    *,
    engine: str = "",
    receptor_ids: list[int] | None = None,
    protocol_hash: str | None = None,
    run_kind: str | None = "screening",
    input_keys: Mapping[int, Iterable[str]] | None = None,
    ligand_query: QuerySpec | None = None,
) -> int:
    """How many receptor-ligand pairs already have a result. A COUNT, not the pair set:
    the run's skip-existing guard materializes the pairs because it has to compare them
    one by one; a preview only needs the number. `input_keys` (receptor -> keys) counts only
    the results docked against those inputs, as the run's skip does."""
    run_ids = _matching_runs(project_db, engine=engine, run_kind=run_kind, protocol_hash=protocol_hash)
    if not run_ids or receptor_ids == [] or input_keys == {}:
        return 0
    clauses = [col("docking_run_id").isin(run_ids), kept_results()]
    if receptor_ids is not None:
        # An explicit selection that resolves to nothing means "no receptors", not "all of them".
        clauses.append(col("receptor_molecule_id").isin([int(v) for v in receptor_ids if int(v) > 0]))
    if input_keys is not None:
        clauses.append(concat(col("receptor_molecule_id"), "\t", col("input_key")).isin(
            [f"{int(receptor)}\t{key}" for receptor, keys in input_keys.items() for key in keys]))
    if ligand_query is not None:
        from amdockvs.molecules import scope_ids

        if ligand_query.limit is None:
            try:
                ligands = scope_ids.spec_ids(project_db, ligand_query)
            except scope_ids.Unsupported:
                ligands = IdSet.from_ids(strata_ids(project_db, ligand_query))
        else:
            ligands = IdSet.from_ids(strata_ids(project_db, ligand_query))
        if not ligands:
            return 0
        clauses.append(col("ligand_molecule_id").in_ids(ligands))
    seen = defaultdict(IdSet)
    columns = ("receptor_molecule_id", "ligand_molecule_id")
    for batch in DockingResultStore(project_db).rows.scan(columns, where=all_of(clauses)):
        if not batch.num_rows:
            continue
        receptors = batch[columns[0]].to_numpy()
        ligands = batch[columns[1]].to_numpy()
        order = np.argsort(receptors)
        sorted_receptors = receptors[order]
        boundaries = np.flatnonzero(sorted_receptors[1:] != sorted_receptors[:-1]) + 1
        for positions in np.split(order, boundaries):
            receptor = int(receptors[positions[0]])
            seen[receptor] |= IdSet.from_ids(ligands[positions])
    return sum(map(len, seen.values()))


def list_receptor_result_summaries(project_db) -> list[ReceptorDockingSummary]:
    results = _results(project_db, "receptor_molecule_id", "ligand_molecule_id", "score", "error")
    if not results.num_rows:
        return []
    # Count docked LIGANDS, not pose rows (each pair stores several poses). A failed pair is
    # stored as one row carrying its error.
    grouped = results.group_by("receptor_molecule_id").aggregate(
        [("ligand_molecule_id", "count_distinct"), ("score", "min"), ("score", "mean")])
    kept = results.filter(_kept_rows(results)).group_by("receptor_molecule_id").aggregate(
        [("ligand_molecule_id", "count_distinct")])
    completed = dict(zip(kept["receptor_molecule_id"].to_pylist(),
                         kept["ligand_molecule_id_count_distinct"].to_pylist()))
    grouped = grouped.take(sort_indices(grouped, (
        (col("score_min").is_null(), "ascending"), (col("score_min"), "ascending"),
        (col("ligand_molecule_id_count_distinct"), "descending"), (col("receptor_molecule_id"), "ascending"))))
    grouped = plan_columns(project_db, grouped, {"name": _name("receptor_molecule_id")})
    # The screening's ligand universe: how many ligands were docked against ANY receptor.
    # Compared against this receptor's own count it shows what's missing.
    expected = pc.count_distinct(results["ligand_molecule_id"]).as_py()
    summaries = []
    for row in grouped.to_pylist():
        total, done = row["ligand_molecule_id_count_distinct"], completed.get(row["receptor_molecule_id"], 0)
        summaries.append(ReceptorDockingSummary(
            receptor_id=int(row["receptor_molecule_id"]),
            receptor_name=str(row["name"] or ""),
            total_results=int(total),
            completed_results=int(done),
            failed_results=int(total - done),
            expected_ligands=int(expected),
            best_score=_float_or_none(row["score_min"]),
            avg_score=_float_or_none(row["score_mean"]),
        ))
    return summaries


__all__ = [
    "count_docked_pairs",
    "docking_run_id",
    "find_docking_run",
    "supersede_results",
    "docked_ligands_spec",
    "existing_result_pairs",
    "kept_results",
    "get_docking_results_stats",
    "get_hit",
    "interaction_stats",
    "molecule_scope_spec",
    "molecule_set_spec",
    "prepared_molecules_spec",
    "get_receptor_metadata_json",
    "get_molecule_rows_by_ids",
    "list_entity_rows",
    "list_complex_rows",
    "list_docking_result_rows",
    "list_interactions",
    "list_ligand_result_summaries",
    "list_offtarget_rows",
    "list_receptor_ids_in_set",
    "list_receptor_result_summaries",
    "list_result_protocols",
    "list_results",
    "list_top_hits",
    "persist_receptor_grid",
    "pivot_availability",
    "project_db_path",
    "resolve_docking_output_dir",
    "update_receptor_metadata_json",
]
