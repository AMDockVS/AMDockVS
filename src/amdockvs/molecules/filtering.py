"""DuckDB-over-Strata fast-path for small-molecule filtering.

All filter rules, evaluability checks, and MoleculeScope predicates compile to ``StrataScope``
fragments executed in DuckDB against ``amd_molecules AS main`` (and ``amd_molecule_set_members``
when scoped to a set). Mutations write back through ``StrataMoleculeStore.update``.
"""
from __future__ import annotations

from typing import Any, Sequence

from amdockvs.chemistry.filtering import (
    SmallMoleculeFilterCriteria,
    SmallMoleculeFilterField as F,
    SmallMoleculeFilterOperator as OP,
)
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project.strata_query import StrataScope, strata_query_rows, strata_query_scalar
from amdockvs.project.strata_store import StrataMoleculeStore

EVALUABLE = StrataScope("main.n_atoms > 0")
PAINS_KNOWN = StrataScope(
    "(main.pains_matches_json IS NOT NULL AND json_type(main.pains_matches_json) = 'ARRAY')"
)

_NUMERIC_OPS = {
    OP.LT: "<",
    OP.LTE: "<=",
    OP.GT: ">",
    OP.GTE: ">=",
    OP.EQ: "=",
}

_ALLOWED_FIELDS: frozenset[str] = frozenset(MoleculeRecord.model_fields.keys()) | {
    "ro5_violations",
    "pains_matches",
    "pains_matches_json",
    "extra_data",
    "extra_data_json",
}


def _combine_scopes(conds: Sequence[StrataScope]) -> StrataScope:
    items = [c for c in conds if c is not None]
    if not items:
        return StrataScope("1 = 1")
    out = items[0]
    for nxt in items[1:]:
        out = out & nxt
    return out


def criteria_conditions(criteria: SmallMoleculeFilterCriteria) -> list[StrataScope]:
    """DuckDB ``StrataScope`` conditions for filter rules (ANDed)."""
    conds: list[StrataScope] = []
    for rule in criteria.rules:
        if rule.field == F.PAINS_MATCHES:
            count_expr = (
                "COALESCE(CASE WHEN main.pains_matches_json IS NOT NULL "
                "AND json_type(main.pains_matches_json) = 'ARRAY' "
                "THEN CAST(json_array_length(main.pains_matches_json) AS INTEGER) ELSE 0 END, 0)"
            )
            if rule.operator == OP.IS_EMPTY:
                conds.append(StrataScope(f"{count_expr} = 0"))
            elif rule.operator == OP.HAS_ANY:
                conds.append(StrataScope(f"{count_expr} > 0"))
            continue
        if rule.field == F.RO5_VIOLATIONS:
            if rule.operator == OP.IS_EMPTY:
                conds.append(StrataScope("COALESCE(main.ro5_violations, 0) = 0"))
            elif rule.operator == OP.HAS_ANY:
                conds.append(StrataScope("COALESCE(main.ro5_violations, 0) > 0"))
            continue
        op_sql = _NUMERIC_OPS.get(rule.operator)
        if rule.field not in _ALLOWED_FIELDS or op_sql is None or rule.value is None:
            continue
        conds.append(StrataScope(f'COALESCE(main."{rule.field}", 0) {op_sql} ?', (rule.value,)))
    return conds


def evaluable(criteria: SmallMoleculeFilterCriteria) -> list[StrataScope]:
    conds: list[StrataScope] = [EVALUABLE, PAINS_KNOWN] if criteria.needs_pains() else [EVALUABLE]
    for f in sorted(criteria.deferred_fields()):
        if f in _ALLOWED_FIELDS:
            conds.append(StrataScope(f'main."{f}" IS NOT NULL'))
    return conds


def scope_conditions(project_db, scope) -> list[StrataScope]:
    """Translate MoleculeScope into ``StrataScope`` conditions over ``amd_molecules AS main``."""
    conds: list[StrataScope] = []
    set_id = getattr(scope, "source_set_id", None)
    if set_id is not None:
        conds.append(
            StrataScope(
                "main.id IN (SELECT molecule_id FROM amd_molecule_set_members WHERE set_id = ?)",
                (int(set_id),),
                ("amd_molecule_set_members",),
            )
        )
    for key, value in dict(getattr(scope, "filters", None) or {}).items():
        field, _, op = str(key).partition("__")
        op = op or "eq"
        if field not in _ALLOWED_FIELDS:
            raise ValueError(f"Strata filter can't translate scope key '{key}'.")
        col_sql = f'main."{field}"'
        if op == "eq":
            conds.append(StrataScope(f"{col_sql} = ?", (value,)))
        elif op == "ne":
            conds.append(StrataScope(f"{col_sql} != ?", (value,)))
        elif op == "gt":
            conds.append(StrataScope(f"{col_sql} > ?", (value,)))
        elif op == "gte":
            conds.append(StrataScope(f"{col_sql} >= ?", (value,)))
        elif op == "lt":
            conds.append(StrataScope(f"{col_sql} < ?", (value,)))
        elif op == "lte":
            conds.append(StrataScope(f"{col_sql} <= ?", (value,)))
        elif op == "in":
            vals = list(value or ())
            if not vals:
                conds.append(StrataScope("1 = 0"))
            else:
                ph = ", ".join("?" for _ in vals)
                conds.append(StrataScope(f"{col_sql} IN ({ph})", tuple(vals)))
        elif op == "not_in":
            vals = list(value or ())
            if vals:
                ph = ", ".join("?" for _ in vals)
                conds.append(StrataScope(f"{col_sql} NOT IN ({ph})", tuple(vals)))
        elif op == "is_null":
            conds.append(StrataScope(f"{col_sql} IS NULL" if value else f"{col_sql} IS NOT NULL"))
        elif op == "is_not_null":
            conds.append(StrataScope(f"{col_sql} IS NOT NULL" if value else f"{col_sql} IS NULL"))
        else:
            raise ValueError(f"Strata filter can't translate scope key '{key}'.")
    return conds


def _count(project_db, conds: Sequence[StrataScope]) -> int:
    combined = _combine_scopes(conds)
    sql = f"SELECT COUNT(*) FROM amd_molecules AS main WHERE {combined.sql}"
    return int(
        strata_query_scalar(
            project_db, sql, combined.params, tables=("amd_molecules", *combined.tables), default=0
        )
        or 0
    )


def counts(project_db, scope_conds: list[StrataScope], criteria: SmallMoleculeFilterCriteria) -> dict[str, int]:
    crit, judged = criteria_conditions(criteria), evaluable(criteria)
    scanned = _count(project_db, scope_conds)
    n_evaluable = _count(project_db, [*scope_conds, *judged])
    matched = _count(project_db, [*scope_conds, *judged, *crit])
    return {
        "scanned": scanned,
        "evaluable": n_evaluable,
        "matched": matched,
        "skipped": scanned - n_evaluable,
        "nonmatched": n_evaluable - matched,
    }


def apply_state(
    project_db,
    scope_conds: list[StrataScope],
    criteria: SmallMoleculeFilterCriteria,
    *,
    activate_matches: bool,
    exclude_nonmatches: bool,
    reason: str,
) -> tuple[int, int]:
    crit, judged = criteria_conditions(criteria), evaluable(criteria)
    activated = excluded = 0
    store = StrataMoleculeStore(project_db)

    if activate_matches:
        combined = _combine_scopes([*scope_conds, *judged, *crit])
        rows = strata_query_rows(
            project_db,
            f"SELECT main.id FROM amd_molecules AS main WHERE {combined.sql}",
            combined.params,
            tables=("amd_molecules", *combined.tables),
        )
        ids = [int(r["id"]) for r in rows]
        if ids:
            store.update([{"id": mid, "excluded": False, "exclusion_reason": ""} for mid in ids])
        activated = len(ids)

    if exclude_nonmatches:
        if crit:
            pass_scope = _combine_scopes(crit)
            fail_scope = StrataScope(f"NOT ({pass_scope.sql})", pass_scope.params, pass_scope.tables)
            combined = _combine_scopes([*scope_conds, *judged, fail_scope])
            rows = strata_query_rows(
                project_db,
                f"SELECT main.id FROM amd_molecules AS main WHERE {combined.sql}",
                combined.params,
                tables=("amd_molecules", *combined.tables),
            )
            ids = [int(r["id"]) for r in rows]
            if ids:
                store.update([{"id": mid, "excluded": True, "exclusion_reason": str(reason or "")} for mid in ids])
            excluded = len(ids)

    return activated, excluded


def matched_ids(project_db, scope_conds: list[StrataScope], criteria: SmallMoleculeFilterCriteria) -> list[int]:
    combined = _combine_scopes([*scope_conds, *evaluable(criteria), *criteria_conditions(criteria)])
    rows = strata_query_rows(
        project_db,
        f"SELECT main.id FROM amd_molecules AS main WHERE {combined.sql} ORDER BY main.id",
        combined.params,
        tables=("amd_molecules", *combined.tables),
    )
    return [int(r["id"]) for r in rows if r.get("id") is not None]


__all__ = [
    "EVALUABLE",
    "PAINS_KNOWN",
    "apply_state",
    "counts",
    "criteria_conditions",
    "evaluable",
    "matched_ids",
    "scope_conditions",
]
