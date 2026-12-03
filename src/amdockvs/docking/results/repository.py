"""Reading docking results back out of the project database.

Everything here is a query over `docking_results` and `interaction_results`: hit lists,
stats, off-target grids, pivots. The write side lives in the jobs; this module only reads
(plus the two deletions the UI needs).
"""
from __future__ import annotations

import json
from typing import Any, Iterable, Mapping

from ms_flow.query import QuerySpec
from sqlalchemy.dialects.sqlite import insert
from sqlmodel import select

from amdockvs.core.constants import (
    TABLE_COMPLEXES,
    TABLE_DOCKING_RESULTS,
    TABLE_DOCKING_RUNS,
    TABLE_MOLECULES,
    TABLE_INTERACTION_RESULTS,
    TABLE_SCREENING_TARGETS,
)
from amdockvs.models import DockingRun
from amdockvs.models.codes import code_id, code_name_sql
from amdockvs.docking.repository import _runs_spec, project_db_path
from amdockvs.docking.results.metrics import SCORE_METRICS
from amdockvs.project.deletion import delete_results_by_ids
from amdockvs.project.strata_query import strata_ids, strata_query_rows, strata_query_scalar
from amdockvs.project.strata_store import DockingResultStore
from amdockvs.project.summaries import DockingHitSummary, DockingResultsStatsSummary, ReceptorDockingSummary


def docking_run_id(project_db, *, run_id: str, engine: str, run_kind: str, protocol: dict[str, Any]) -> int:
    """The `docking_runs` row a job's results point to, created the first time it is asked for."""
    values = {"run_id": str(run_id or ""), "engine": str(engine).strip().lower(),
              "run_kind": str(run_kind or "screening"), "protocol_hash": str(protocol.get("hash") or "")}
    with project_db.get_session() as session:
        session.exec(insert(DockingRun).values(
            **values, protocol=dict(protocol),
            protocol_label=str(protocol.get("label") or protocol.get("program") or values["engine"]),
        ).on_conflict_do_nothing())
        found = session.exec(select(DockingRun.id).filter_by(**values)).one()
        session.commit()
        return int(found)


def find_docking_run(project_db, *, run_id: str, engine: str, run_kind: str, protocol_hash: str) -> int | None:
    """The `docking_runs` row a job created, or None when it never got to create one."""
    values = {"run_id": str(run_id or ""), "engine": str(engine).strip().lower(),
              "run_kind": str(run_kind or "screening"), "protocol_hash": str(protocol_hash or "")}
    with project_db.get_session() as session:
        return session.exec(select(DockingRun.id).filter_by(**values)).first()


def runs_where(*, run_id: str | None = None, engine: str | None = None,
               run_kind: str | None = None, protocol_hash: str | None = None):
    """The ids of the docking runs that match, as a subquery for `docking_run_id IN (...)`."""
    statement = select(DockingRun.id)
    if run_id is not None:
        statement = statement.where(DockingRun.run_id == str(run_id))
    if engine:
        statement = statement.where(DockingRun.engine == str(engine).strip().lower())
    if run_kind:
        statement = statement.where(DockingRun.run_kind == str(run_kind))
    if protocol_hash:
        statement = statement.where(DockingRun.protocol_hash == str(protocol_hash))
    return statement


# --- "already computed" guard ------------------------------------------------
# A job's batch builder filters its inputs against the outputs that already exist, so
# re-running only computes what's missing.

def existing_result_pairs(
    project_db,
    *,
    engine: str,
    run_kind: str | None = None,
    protocol_hash: str | None = None,
) -> set[tuple[int, int, str, int]]:
    """`(receptor, ligand, input_key, ligand_payload_id)` of the results there are: the key says
    what each was docked against, the payload which ligand structure was docked, for the caller
    to compare with what it would dock now (0 when the result predates the column)."""
    with project_db.get_session() as session:
        run_ids = [
            int(r)
            for r in session.exec(
                runs_where(engine=engine, run_kind=run_kind, protocol_hash=str(protocol_hash or "").strip())
            ).all()
        ]
    if not run_ids:
        return set()
    rows = DockingResultStore(project_db).list(docking_run_ids=run_ids)
    return {
        (int(r["receptor_molecule_id"]), int(r["ligand_molecule_id"]), str(r.get("input_key") or ""),
         int(r.get("ligand_payload_id") or 0))
        for r in rows
    }


def has_docking_results(project_db) -> bool:
    """Check for a result row or a completed screening fragment without counting the library."""
    if strata_query_scalar(project_db, f"SELECT 1 FROM {TABLE_DOCKING_RESULTS} LIMIT 1") is not None:
        return True
    with project_db.get_session() as session:
        from ms_flow.core.database.project_models import CatalogFile

        # A campaign's rows live in its keys' files, not in the table.
        return session.exec(
            select(CatalogFile.id).where(CatalogFile.role.like("table:dock-%")).limit(1)
        ).first() is not None


def count_docking_results(project_db, *, run_id: str = "", score_lte: float | None = None) -> int:
    """How many result rows a run has already written (optionally, only the ones under a score).

    This is what a capped run asks between chunks: the answer lives in the database because
    the rows are written there by the sink, in another process than the feed.
    """
    clauses: list[str] = []
    params: list[Any] = []
    if str(run_id).strip():
        clauses.append(f"docking_run_id IN (SELECT id FROM {TABLE_DOCKING_RUNS} WHERE run_id = ?)")
        params.append(str(run_id).strip())
    if score_lte is not None:
        clauses.append("score <= ?")
        params.append(float(score_lte))
    where = f" WHERE {' AND '.join(clauses)}" if clauses else ""
    return int(
        strata_query_scalar(
            project_db,
            f"SELECT COUNT(*) FROM {TABLE_DOCKING_RESULTS}{where}",
            params,
            default=0,
        )
        or 0
    )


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
        with project_db.get_session() as session:
            run_ids = [int(r) for r in session.exec(runs_where(run_id=str(run_id).strip())).all()]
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
    rows = strata_query_rows(
        project_db,
        (
            f"SELECT r.id FROM {TABLE_DOCKING_RESULTS} r "
            f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = r.docking_run_id "
            "WHERE dr.run_id != ? AND EXISTS ("
            f"  SELECT 1 FROM {TABLE_DOCKING_RESULTS} n "
            f"  JOIN {TABLE_DOCKING_RUNS} ndr ON ndr.id = n.docking_run_id "
            "  WHERE ndr.run_id = ? "
            "    AND n.receptor_molecule_id = r.receptor_molecule_id "
            "    AND n.ligand_molecule_id = r.ligand_molecule_id "
            "    AND ndr.engine = dr.engine "
            "    AND ndr.run_kind = dr.run_kind "
            "    AND ndr.protocol_hash = dr.protocol_hash"
            ")"
        ),
        (run, run),
    )
    older_ids = [int(row["id"]) for row in rows if row.get("id") is not None]
    if not older_ids:
        return 0
    return delete_results_by_ids(project_db, older_ids)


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
# They used to live in a global `queries.py`: touching docking forced touching a module shared
# with molecules. They carry JOIN and aggregation, which QuerySpec does not express, so they use
# the raw `query=` escape hatch of db_rows.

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


def _hit_select_sql(*, score_expr: str = "r.score", extra: str = "") -> str:
    """The SELECT/FROM shared by every hit query. `score_expr` is `MIN(r.score)` when the query
    groups by ligand: SQLite then picks the rest of the bare columns from that same (best) row."""
    return (
        "SELECT "
        f"{extra}"
        "r.id AS result_id, "
        "COALESCE(r.complex_id, c.id) AS complex_id, "
        f"{code_name_sql('dr.run_kind')} AS run_kind, "
        "r.ligand_molecule_id AS ligand_id, "
        "COALESCE(l.name, '') AS ligand_name, "
        "r.receptor_molecule_id AS receptor_id, "
        "COALESCE(rec.name, '') AS receptor_name, "
        f"{code_name_sql('dr.engine')} AS engine, "
        "dr.protocol_label AS protocol_label, "
        "dr.protocol_hash AS protocol_hash, "
        f"{score_expr} AS score, "
        "r.rmsd_vs_reference AS rmsd_vs_reference, "
        "r.ligand_efficiency, r.predicted_pki, r.lle, r.fit_quality, r.bei, r.sei, "
        "CASE WHEN r.score IS NULL THEN 'failed' ELSE 'completed' END AS status, "
        "COALESCE(r.error, '') AS error, "
        "r.pose_payload_id AS pose_payload_id, "
        "COALESCE(l.current_payload_id, l.stored_payload_id) AS ligand_payload_id, "
        "COALESCE(r.receptor_payload_id, rec.current_payload_id, rec.stored_payload_id) AS receptor_payload_id, "
        "COALESCE(c.reference_ligand_payload_id, l.stored_payload_id) AS reference_ligand_payload_id, "
        "COALESCE(c.reference_receptor_payload_id, rec.current_payload_id, rec.stored_payload_id) AS reference_receptor_payload_id, "
        "r.pose_rank AS pose_rank, "
        "r.extra AS metadata_json, "
        "dr.created_at AS created_at "
        f"FROM {TABLE_DOCKING_RESULTS} r "
        f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = r.docking_run_id "
        f"LEFT JOIN {TABLE_MOLECULES} l ON l.id = r.ligand_molecule_id "
        f"LEFT JOIN {TABLE_MOLECULES} rec ON rec.id = r.receptor_molecule_id "
        f"LEFT JOIN {TABLE_COMPLEXES} c ON c.receptor_molecule_id = r.receptor_molecule_id "
        f"AND c.ligand_molecule_id = r.ligand_molecule_id "
    )


def _hit_filter_clauses(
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
) -> list[str]:
    clauses: list[str] = []
    if only_completed:
        clauses.append("r.score IS NOT NULL")
    if receptor_id is not None:
        clauses.append(f"r.receptor_molecule_id = {int(receptor_id)}")
    if ligand_id is not None:
        clauses.append(f"r.ligand_molecule_id = {int(ligand_id)}")
    if run_kind:
        clauses.append(f"dr.run_kind = {code_id('run_kind', run_kind)}")
    if exclude_run_kind:
        clauses.append(f"dr.run_kind != {code_id('run_kind', exclude_run_kind)}")
    if protocol_hash is not None:
        normalized_hash = str(protocol_hash).replace("'", "''")
        clauses.append(f"dr.protocol_hash = '{normalized_hash}'")
    if score_lte is not None:
        clauses.append(f"r.score <= {float(score_lte)}")
    metric_expr = _metric_expr(metric_key)
    if metric_expr is not None:
        if metric_lte is not None:
            clauses.append(f"{metric_expr} <= {float(metric_lte)}")
        if metric_gte is not None:
            clauses.append(f"{metric_expr} >= {float(metric_gte)}")
    # Additive conditions from the results view's filter chips: they AND together, and two of
    # them on the same field ("gte" + "lte") are how a range gets expressed.
    for field, op, value in list(metric_filters or []):
        expr = _filter_expr(field)
        sql_op = _FILTER_OPS.get(str(op))
        if expr is not None and sql_op is not None:
            clauses.append(f"{expr} {sql_op} {float(value)}")
    return clauses


# A filterable metric -> its column; LLE keeps its older name in the UI.
_RESULT_METRIC_COLUMNS = {key: key for key in SCORE_METRICS} | {"lipophilic_efficiency": "lle"}


_FILTER_OPS = {"gte": ">=", "lte": "<="}


def _filter_expr(field: str | None) -> str | None:
    """SQL for a filterable result field: the score column, or one of the metric columns."""
    key = str(field or "").strip()
    return "r.score" if key == "score" else _metric_expr(key)


def _metric_expr(metric_key: str | None) -> str | None:
    column = _RESULT_METRIC_COLUMNS.get(str(metric_key or "").strip())
    return None if column is None else f"r.{column}"


def _float_or_none(value: Any) -> float | None:
    if value is None:
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def get_docking_results_stats(project_db) -> DockingResultsStatsSummary:
    rows = strata_query_rows(
        project_db,
        (
            "SELECT "
            # A "result" is a docked receptor-ligand PAIR, not a pose row (N poses per pair).
            # A failed pair is stored as a single row with score IS NULL (see run_vina_docking_rows).
            "COUNT(DISTINCT CAST(receptor_molecule_id AS VARCHAR) || '-' || CAST(ligand_molecule_id AS VARCHAR)) AS total_results, "
            "COUNT(DISTINCT CASE WHEN score IS NOT NULL THEN CAST(receptor_molecule_id AS VARCHAR) || '-' || CAST(ligand_molecule_id AS VARCHAR) END) AS completed_results, "
            "(COUNT(DISTINCT CAST(receptor_molecule_id AS VARCHAR) || '-' || CAST(ligand_molecule_id AS VARCHAR)) "
            "- COUNT(DISTINCT CASE WHEN score IS NOT NULL THEN CAST(receptor_molecule_id AS VARCHAR) || '-' || CAST(ligand_molecule_id AS VARCHAR) END)) AS failed_results, "
            "0 AS pending_results, "
            "COUNT(DISTINCT ligand_molecule_id) AS unique_ligands, "
            "COUNT(DISTINCT receptor_molecule_id) AS unique_receptors, "
            "MIN(score) AS best_score, "
            "AVG(score) AS avg_score, "
            "MAX(score) AS worst_score "
            f"FROM {TABLE_DOCKING_RESULTS}"
        ),
    )
    row = rows[0] if rows else {}
    return DockingResultsStatsSummary(
        total_results=int(row.get("total_results") or 0),
        completed_results=int(row.get("completed_results") or 0),
        failed_results=int(row.get("failed_results") or 0),
        pending_results=int(row.get("pending_results") or 0),
        unique_ligands=int(row.get("unique_ligands") or 0),
        unique_receptors=int(row.get("unique_receptors") or 0),
        best_score=None if row.get("best_score") is None else float(row.get("best_score")),
        avg_score=None if row.get("avg_score") is None else float(row.get("avg_score")),
        worst_score=None if row.get("worst_score") is None else float(row.get("worst_score")),
    )

def list_results(project_db, *, limit: int = 5000, offset: int = 0) -> list[DockingHitSummary]:
    # One summary per docked receptor-ligand PAIR: the selected pose (pose_rank=1 = best
    # score). Failed pairs never reach the table (they go to the run report), so every row
    # here is a completed result. Bounded: a screening has as many rows here as pairs docked.
    rows = strata_query_rows(
        project_db,
        (
            _hit_select_sql()
            +
            "WHERE r.pose_rank = 1 "
            "ORDER BY r.receptor_molecule_id ASC, r.ligand_molecule_id ASC, protocol_label ASC, r.pose_rank ASC "
            f"LIMIT {max(1, int(limit))} OFFSET {max(0, int(offset))}"
        ),
    )
    return [_hit_summary(project_db, row) for row in rows]

def _hit_summary(project_db, row: dict[str, Any]) -> DockingHitSummary:
    return DockingHitSummary(
        result_id=int(row.get("result_id") or 0),
        complex_id=None if row.get("complex_id") is None else int(row.get("complex_id")),
        run_kind=str(row.get("run_kind") or "screening"),
        ligand_id=int(row.get("ligand_id") or 0),
        ligand_name=str(row.get("ligand_name") or ""),
        receptor_id=int(row.get("receptor_id") or 0),
        receptor_name=str(row.get("receptor_name") or ""),
        engine=str(row.get("engine") or ""),
        protocol_label=str(row.get("protocol_label") or ""),
        protocol_hash=str(row.get("protocol_hash") or ""),
        score=float(row.get("score") or 0.0),
        rmsd_vs_reference=_float_or_none(row.get("rmsd_vs_reference")),
        ligand_efficiency=_float_or_none(row.get("ligand_efficiency")),
        predicted_ki_m=None if row.get("predicted_pki") is None else 10.0 ** -float(row["predicted_pki"]),
        predicted_pki=_float_or_none(row.get("predicted_pki")),
        lipophilic_efficiency=_float_or_none(row.get("lle")),
        fit_quality=_float_or_none(row.get("fit_quality")),
        bei=_float_or_none(row.get("bei")),
        sei=_float_or_none(row.get("sei")),
        status=str(row.get("status") or ""),
        error=str(row.get("error") or ""),
        pose_payload_id=row.get("pose_payload_id"),
        ligand_payload_id=row.get("ligand_payload_id"),
        receptor_payload_id=row.get("receptor_payload_id"),
        reference_ligand_payload_id=row.get("reference_ligand_payload_id"),
        reference_receptor_payload_id=row.get("reference_receptor_payload_id"),
        metadata=_decode_metadata(row.get("metadata_json")),
        pose_rank=int(row.get("pose_rank") or 1),
        created_at=row.get("created_at"),
    ).of_project(project_db)

def list_top_hits(
    project_db,
    *,
    limit: int = 25,
    receptor_id: int | None = None,
    ligand_id: int | None = None,
    only_completed: bool = True,
    score_lte: float | None = None,
    metric_key: str | None = None,
    metric_lte: float | None = None,
    metric_gte: float | None = None,
    metric_filters: list[tuple[str, str, float]] | None = None,
    run_kind: str | None = None,
    protocol_hash: str | None = None,
    exclude_run_kind: str | None = None,
    offset: int = 0,
) -> list[DockingHitSummary]:
    clauses = _hit_filter_clauses(
        receptor_id=receptor_id,
        ligand_id=ligand_id,
        only_completed=only_completed,
        score_lte=score_lte,
        metric_key=metric_key,
        metric_lte=metric_lte,
        metric_gte=metric_gte,
        metric_filters=metric_filters,
        run_kind=run_kind,
        protocol_hash=protocol_hash,
        exclude_run_kind=exclude_run_kind,
    )
    where_clause = f"WHERE {' AND '.join(clauses)}" if clauses else ""
    rows = strata_query_rows(
        project_db,
        (
            _hit_select_sql()
            + f"{where_clause} "
            "ORDER BY (r.score IS NULL) ASC, r.score ASC, r.id DESC "
            f"LIMIT {max(1, int(limit))} OFFSET {max(0, int(offset))}"
        ),
    )
    return [_hit_summary(project_db, row) for row in rows]


def get_hit(project_db, *, result_id: int) -> DockingHitSummary | None:
    """Hydrate one selected pose for the detail panel and molecular viewer."""
    rows = strata_query_rows(
        project_db,
        (
            _hit_select_sql()
            + f"WHERE r.id = {int(result_id)} LIMIT 1"
        ),
    )
    return _hit_summary(project_db, rows[0]) if rows else None

def list_ligand_result_summaries(
    project_db,
    *,
    limit: int = 200,
    offset: int = 0,
    receptor_id: int | None = None,
    only_completed: bool = False,
    score_lte: float | None = None,
    metric_key: str | None = None,
    metric_lte: float | None = None,
    metric_gte: float | None = None,
    metric_filters: list[tuple[str, str, float]] | None = None,
    protocol_hash: str | None = None,
    exclude_run_kind: str | None = None,
) -> list[tuple[DockingHitSummary, int]]:
    """One row per ligand — its best pose plus how many poses it has — paginated."""
    clauses = _hit_filter_clauses(
        receptor_id=receptor_id,
        only_completed=only_completed,
        score_lte=score_lte,
        metric_key=metric_key,
        metric_lte=metric_lte,
        metric_gte=metric_gte,
        metric_filters=metric_filters,
        protocol_hash=protocol_hash,
        exclude_run_kind=exclude_run_kind,
    )
    where_clause = f"WHERE {' AND '.join(clauses)}" if clauses else ""
    window_extra = (
        "COUNT(*) OVER (PARTITION BY r.ligand_molecule_id) AS pose_count, "
        "ROW_NUMBER() OVER ("
        "PARTITION BY r.ligand_molecule_id "
        "ORDER BY (r.score IS NULL) ASC, r.score ASC, r.id ASC"
        ") AS _rn, "
    )
    rows = strata_query_rows(
        project_db,
        (
            "SELECT * FROM ("
            + _hit_select_sql(score_expr="r.score", extra=window_extra)
            + f"{where_clause}"
            ") _ranked "
            "WHERE _rn = 1 "
            "ORDER BY (score IS NULL) ASC, score ASC, ligand_id ASC "
            f"LIMIT {max(1, int(limit))} OFFSET {max(0, int(offset))}"
        ),
    )
    return [(_hit_summary(project_db, row), int(row.get("pose_count") or 0)) for row in rows]

def list_result_protocols(
    project_db,
    *,
    receptor_id: int | None = None,
    exclude_run_kind: str | None = "redocking",
) -> list[tuple[str, str]]:
    """Distinct (protocol_hash, label) present in results or plans — cheap combo source so the
    results view filters by protocol in SQL instead of scanning a client-side window."""
    # The runs that have a result or a plan (for that receptor): a campaign still running has
    # no rows yet, but its program must be pickable to watch how far it got.
    of_receptor = "" if receptor_id is None else f"AND r.receptor_molecule_id = {int(receptor_id)} "
    clauses = [
        f"(EXISTS (SELECT 1 FROM {TABLE_DOCKING_RESULTS} r WHERE r.docking_run_id = dr.id {of_receptor})"
        f" OR EXISTS (SELECT 1 FROM {TABLE_SCREENING_TARGETS} r WHERE r.docking_run_id = dr.id {of_receptor}))"
    ]
    if exclude_run_kind:
        clauses.append(f"dr.run_kind != {code_id('run_kind', exclude_run_kind)}")
    rows = strata_query_rows(
        project_db,
        (
            f"SELECT DISTINCT dr.protocol_hash, dr.protocol_label, {code_name_sql('dr.engine')} AS engine "
            f"FROM {TABLE_DOCKING_RUNS} dr WHERE {' AND '.join(clauses)}"
        ),
    )
    by_hash: dict[str, str] = {}
    for row in rows:
        phash = str(row.get("protocol_hash") or "")
        label = str(row.get("protocol_label") or row.get("engine") or "default")
        by_hash.setdefault(phash, label)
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
    clauses: list[str] = []
    if protocol_hash is not None:
        clauses.append(
            f"r.docking_run_id IN (SELECT id FROM {TABLE_DOCKING_RUNS} WHERE run_kind != {code_id('run_kind', 'redocking')} "
            f"AND protocol_hash = '{str(protocol_hash).replace(chr(39), chr(39) * 2)}')"
        )
    if receptor_ids:
        ids = ",".join(str(int(rid)) for rid in receptor_ids)
        clauses.append(f"r.receptor_molecule_id IN ({ids})")
    if ligand_ids:
        lids = ",".join(str(int(lid)) for lid in ligand_ids)
        clauses.append(f"r.ligand_molecule_id IN ({lids})")
    where_clause = f"WHERE {' AND '.join(clauses)}" if clauses else ""
    rows = strata_query_rows(
        project_db,
        (
            "SELECT "
            "r.ligand_molecule_id AS ligand_id, "
            "COALESCE(l.name, '') AS ligand_name, "
            "r.receptor_molecule_id AS receptor_id, "
            "COALESCE(rec.name, '') AS receptor_name, "
            "r.pose_rank AS pose_rank, "
            "r.score AS score, "
            "r.ligand_efficiency AS ligand_efficiency, "
            "r.pose_payload_id AS pose_payload_id, "
            "COALESCE(r.receptor_payload_id, rec.current_payload_id, rec.stored_payload_id) AS receptor_payload_id, "
            "COALESCE(l.current_payload_id, l.stored_payload_id) AS ligand_payload_id "
            f"FROM {TABLE_DOCKING_RESULTS} r "
            f"LEFT JOIN {TABLE_MOLECULES} l ON l.id = r.ligand_molecule_id "
            f"LEFT JOIN {TABLE_MOLECULES} rec ON rec.id = r.receptor_molecule_id "
            f"{where_clause} "
            "ORDER BY r.ligand_molecule_id ASC, r.receptor_molecule_id ASC, r.pose_rank ASC "
            f"LIMIT {max(1, int(limit))}"
        ),
    )
    return [
        {
            "ligand_id": int(row.get("ligand_id") or 0),
            "ligand_name": str(row.get("ligand_name") or ""),
            "receptor_id": int(row.get("receptor_id") or 0),
            "receptor_name": str(row.get("receptor_name") or ""),
            "pose_rank": int(row.get("pose_rank") or 1),
            "score": None if row.get("score") is None else float(row.get("score")),
            "ligand_efficiency": (
                None if row.get("ligand_efficiency") is None else float(row.get("ligand_efficiency"))
            ),
            "pose_payload_id": row.get("pose_payload_id"),
            "receptor_payload_id": row.get("receptor_payload_id"),
            "ligand_payload_id": row.get("ligand_payload_id"),
        }
        for row in rows
    ]

def max_pose_rank(project_db, *, receptor_ids: list[int]) -> int:
    """The deepest pose any of these receptors has: the off-target pose selector's range."""
    ids = ",".join(str(int(rid)) for rid in receptor_ids) or "-1"
    rows = strata_query_rows(
        project_db,
        f"SELECT MAX(pose_rank) AS n FROM {TABLE_DOCKING_RESULTS} WHERE receptor_molecule_id IN ({ids})",
    )
    return int((rows[0].get("n") if rows else None) or 1)

def list_interactions(project_db, *, result_id: int) -> list[dict[str, Any]]:
    rows = strata_query_rows(
        project_db,
        (
            "SELECT interaction_type, residue, residue_index, distance, geometry "
            f"FROM {TABLE_INTERACTION_RESULTS} "
            f"WHERE pose_payload_id = (SELECT pose_payload_id FROM {TABLE_DOCKING_RESULTS} WHERE id = {int(result_id)}) "
            "ORDER BY interaction_type ASC, residue_index ASC, distance ASC"
        ),
    )
    return [
        {
            "interaction_type": str(row.get("interaction_type") or ""),
            "residue": str(row.get("residue") or ""),
            "residue_index": int(row.get("residue_index") or 0),
            "distance": _float_or_none(row.get("distance")),
            "geometry": _decode_metadata(row.get("geometry")),
        }
        for row in rows
    ]

def interaction_stats(project_db, *, result_ids: list[int] | None = None) -> dict[str, list[dict[str, Any]]]:
    ids = sorted({int(value) for value in (result_ids or []) if int(value) > 0})
    id_clause = ""
    if ids:
        id_clause = (f"AND pose_payload_id IN (SELECT pose_payload_id FROM {TABLE_DOCKING_RESULTS} "
                     f"WHERE id IN ({','.join(str(value) for value in ids)})) ")
    type_rows = strata_query_rows(
        project_db,
        (
            "SELECT interaction_type AS label, "
            "COUNT(DISTINCT pose_payload_id) AS hit_count, "
            "COUNT(*) AS interaction_count "
            f"FROM {TABLE_INTERACTION_RESULTS} "
            "WHERE COALESCE(interaction_type, '') != 'none' "
            f"{id_clause}"
            "GROUP BY interaction_type "
            "ORDER BY hit_count DESC, interaction_count DESC, label ASC"
        ),
    )
    residue_rows = strata_query_rows(
        project_db,
        (
            "SELECT "
            "CASE "
            "WHEN COALESCE(residue, '') != '' AND COALESCE(residue_index, 0) > 0 THEN residue || CAST(residue_index AS VARCHAR) "
            "WHEN COALESCE(residue, '') != '' THEN residue "
            "ELSE CAST(residue_index AS VARCHAR) "
            "END AS label, "
            "COUNT(DISTINCT pose_payload_id) AS hit_count, "
            "COUNT(*) AS interaction_count "
            f"FROM {TABLE_INTERACTION_RESULTS} "
            "WHERE COALESCE(interaction_type, '') != 'none' "
            f"{id_clause}"
            "GROUP BY label "
            "ORDER BY hit_count DESC, interaction_count DESC, label ASC "
            "LIMIT 25"
        ),
    )
    return {
        "by_type": [
            {
                "label": str(row.get("label") or ""),
                "hit_count": int(row.get("hit_count") or 0),
                "interaction_count": int(row.get("interaction_count") or 0),
            }
            for row in type_rows
        ],
        "by_residue": [
            {
                "label": str(row.get("label") or ""),
                "hit_count": int(row.get("hit_count") or 0),
                "interaction_count": int(row.get("interaction_count") or 0),
            }
            for row in residue_rows
        ],
    }

def pivot_availability(project_db) -> dict[str, bool]:
    """What the Docking Results pivots have data for. A pivot is gated on being
    *populated*, never on whether a run happened: molecules and runs keep arriving, so
    "you have not redocked yet" has to stop being true the moment you have."""
    rows = strata_query_rows(
        project_db,
        (
            "SELECT "
            f"(EXISTS(SELECT 1 FROM {TABLE_DOCKING_RESULTS} h JOIN {TABLE_DOCKING_RUNS} dr "
            f"ON dr.id = h.docking_run_id WHERE dr.run_kind != {code_id('run_kind', 'redocking')} LIMIT 1) "
            # A campaign's receptors are on screen from the moment they are scheduled, so the
            # pivot has something to show long before the first result row exists.
            f"OR EXISTS(SELECT 1 FROM {TABLE_SCREENING_TARGETS} LIMIT 1)) AS hits, "
            f"EXISTS(SELECT 1 FROM {TABLE_DOCKING_RESULTS} rd JOIN {TABLE_DOCKING_RUNS} dr "
            f"ON dr.id = rd.docking_run_id WHERE dr.run_kind = {code_id('run_kind', 'redocking')} LIMIT 1) AS redocked, "
            f"CASE WHEN (SELECT COALESCE(MIN(receptor_molecule_id), -1) "
            f"FROM {TABLE_DOCKING_RESULTS}) = "
            f"(SELECT COALESCE(MAX(receptor_molecule_id), -1) "
            f"FROM {TABLE_DOCKING_RESULTS}) THEN FALSE ELSE "
            f"EXISTS(SELECT 1 FROM {TABLE_DOCKING_RESULTS} ot "
            "GROUP BY ot.ligand_molecule_id "
            "HAVING MIN(ot.receptor_molecule_id) != MAX(ot.receptor_molecule_id) "
            "LIMIT 1) END AS shared_ligands"
        ),
    )
    row = rows[0] if rows else {}
    return {
        "hits": bool(row.get("hits")),
        "redocking": bool(row.get("redocked")),
        "offtarget": bool(row.get("shared_ligands")),
    }

def count_docked_pairs(
    project_db,
    *,
    engine: str = "",
    receptor_ids: list[int] | None = None,
    protocol_hash: str | None = None,
    run_kind: str | None = "screening",
    input_keys: Mapping[int, Iterable[str]] | None = None,
) -> int:
    """How many receptor-ligand pairs already have a result. A COUNT, not the pair set:
    the run's skip-existing guard materializes the pairs because it has to compare them
    one by one; a preview only needs the number. `input_keys` (receptor -> keys) counts only
    the results docked against those inputs, as the run's skip does."""
    runs = ["1=1"]  # the docking runs that count
    if str(engine or "").strip():
        runs.append(f"engine = {code_id('engine', str(engine).strip().lower())}")
    if run_kind:
        runs.append(f"run_kind = {code_id('run_kind', run_kind)}")
    if protocol_hash:
        runs.append("protocol_hash = '{}'".format(str(protocol_hash).replace("'", "''")))
    clauses = [f"docking_run_id IN (SELECT id FROM {TABLE_DOCKING_RUNS} WHERE {' AND '.join(runs)})"]
    if receptor_ids is not None:
        ids = sorted({int(value) for value in receptor_ids if int(value) > 0})
        # An explicit selection that resolves to nothing means "no receptors", not "all of
        # them": IN (NULL) is never true, so the count is 0 instead of the whole project.
        clauses.append(f"receptor_molecule_id IN ({','.join(str(value) for value in ids) or 'NULL'})")
    if input_keys is not None:
        def quoted(key) -> str:
            return "'{}'".format(str(key).replace("'", "''"))

        current = [f"(receptor_molecule_id = {int(receptor)} AND input_key IN ({','.join(map(quoted, keys)) or 'NULL'}))"
                   for receptor, keys in input_keys.items()]
        clauses.append(f"({' OR '.join(current) or 'FALSE'})")
    rows = strata_query_rows(
        project_db,
        (
            "SELECT COUNT(*) AS pair_count FROM ("
            "SELECT DISTINCT receptor_molecule_id, ligand_molecule_id "
            f"FROM {TABLE_DOCKING_RESULTS} WHERE {' AND '.join(clauses)}) AS _pairs"
        ),
    )
    return int((rows[0] if rows else {}).get("pair_count") or 0)

def list_receptor_result_summaries(project_db) -> list[ReceptorDockingSummary]:
    rows = strata_query_rows(
        project_db,
        (
            "SELECT "
            "r.receptor_molecule_id AS receptor_id, "
            "COALESCE(rec.name, '') AS receptor_name, "
            # Count docked LIGANDS, not pose rows (each pair stores several poses).
            # Failed pairs are stored with score IS NULL.
            "COUNT(DISTINCT r.ligand_molecule_id) AS total_results, "
            "COUNT(DISTINCT CASE WHEN r.score IS NOT NULL THEN r.ligand_molecule_id END) AS completed_results, "
            "(COUNT(DISTINCT r.ligand_molecule_id) "
            "- COUNT(DISTINCT CASE WHEN r.score IS NOT NULL THEN r.ligand_molecule_id END)) AS failed_results, "
            "MIN(r.score) AS best_score, "
            "AVG(r.score) AS avg_score, "
            # The screening's ligand universe: how many ligands were docked against ANY
            # receptor. Compared against this receptor's own count it shows what's missing.
            f"(SELECT COUNT(DISTINCT ligand_molecule_id) FROM {TABLE_DOCKING_RESULTS}) AS expected_ligands "
            f"FROM {TABLE_DOCKING_RESULTS} r "
            f"LEFT JOIN {TABLE_MOLECULES} rec ON rec.id = r.receptor_molecule_id "
            "GROUP BY r.receptor_molecule_id, rec.name "
            "ORDER BY best_score ASC, total_results DESC, receptor_id ASC"
        ),
    )
    return [
        ReceptorDockingSummary(
            receptor_id=int(row.get("receptor_id") or 0),
            receptor_name=str(row.get("receptor_name") or ""),
            total_results=int(row.get("total_results") or 0),
            completed_results=int(row.get("completed_results") or 0),
            failed_results=int(row.get("failed_results") or 0),
            expected_ligands=int(row.get("expected_ligands") or 0),
            best_score=None if row.get("best_score") is None else float(row.get("best_score")),
            avg_score=None if row.get("avg_score") is None else float(row.get("avg_score")),
        )
        for row in rows
    ]


__all__ = [
    "count_docked_pairs",
    "docking_run_id",
    "find_docking_run",
    "runs_where",
    "supersede_results",
    "docked_ligands_spec",
    "existing_result_pairs",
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
