"""DuckDB-over-Strata fast-path for small-molecule filtering.

All filter rules, evaluability checks, and MoleculeScope predicates compile to ``StrataScope``
fragments executed in DuckDB against ``amd_molecules AS main`` (and ``amd_molecule_set_members``
when scoped to a set). Mutations write back through ``StrataMoleculeStore.update``.
"""
from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from amdockvs.chemistry.descriptors import DEFERRED_DESCRIPTOR_FIELDS
from amdockvs.chemistry.filtering import (
    SmallMoleculeFilterCriteria,
    SmallMoleculeFilterField as F,
    SmallMoleculeFilterOperator as OP,
)
from amdockvs.core.record_fields import BASIC_DESCRIPTOR_FIELDS
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project import molecule_marks
from amdockvs.project.strata_query import StrataScope
from amdockvs.molecules.scopes import MoleculeScope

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

_FIELD_COST = {F.N_ATOMS: 0, **dict.fromkeys(DEFERRED_DESCRIPTOR_FIELDS, 2),
               F.RO5_VIOLATIONS: 3, F.PAINS_MATCHES: 4}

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
    return [property_available(field) for field in criteria.required_properties()]


def property_available(field: str) -> StrataScope:
    if field == F.N_ATOMS:
        return StrataScope("COALESCE(main.n_atoms, 0) > 0")
    if field == F.PAINS_MATCHES:
        return PAINS_KNOWN
    if field in BASIC_DESCRIPTOR_FIELDS:
        return StrataScope(f'main."{field}" IS NOT NULL')
    raise ValueError(f"Unsupported filter property: {field!r}.")


def scope_conditions(scope, *, exclusion_reason_prefix: str = "") -> list[StrataScope]:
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
    if prefix := str(exclusion_reason_prefix or "").strip():
        conds.append(StrataScope("main.exclusion_reason LIKE ?", (f"{prefix}%",)))
    return conds


def _rule_verdict(criteria):
    tests = []
    for rule in criteria.rules:
        single = SmallMoleculeFilterCriteria((rule,))
        conditions = criteria_conditions(single)
        if conditions:
            known = _combine_scopes(evaluable(single))
            passed = _combine_scopes(conditions)
            tests.append(StrataScope(f"(CASE WHEN {known.sql} THEN {passed.sql} END)",
                                     (*known.params, *passed.params)))
    # False AND NULL is false: one failed rule is decisive even with missing properties.
    return _combine_scopes(tests)


def _evaluation_sql(scope, criteria, exclusion_reason_prefix, property_fields, *, defer_pains=False):
    where = _combine_scopes(scope_conditions(scope, exclusion_reason_prefix=exclusion_reason_prefix))
    verdict = _rule_verdict(criteria)
    availability = "".join(f", ({property_available(name).sql})" for name in property_fields)
    cheap_sql, cheap_params = "", ()
    if defer_pains:
        cheap = _rule_verdict(SmallMoleculeFilterCriteria(tuple(rule for rule in criteria.rules
                                                              if rule.field != F.PAINS_MATCHES)))
        cheap_sql, cheap_params = f", COALESCE(CAST(({cheap.sql}) AS INTEGER), -1)", cheap.params
    sql = (
        f"SELECT main.id, COALESCE(CAST(({verdict.sql}) AS INTEGER), -1) AS verdict"
        f"{availability}{cheap_sql} "
        f"FROM amd_molecules AS main WHERE {where.sql}"
    )
    return sql, (*verdict.params, *cheap_params, *where.params)


def _evaluated_batches(project_db, scope, criteria, *, exclusion_reason_prefix="", property_fields=(), **options):
    scope = scope or MoleculeScope()
    sql, params = _evaluation_sql(scope, criteria, exclusion_reason_prefix, property_fields)
    yield from query_molecule_batches(project_db, scope, sql, params, **options)


def _scan_projection(scope, sql, extra_columns=()):
    from amdockvs.project.strata_query import _molecule_columns

    columns = tuple(dict.fromkeys((*extra_columns, *_molecule_columns(sql))))
    options = {
        "roles": bool({"role_mask", "is_ligand", "is_receptor", "is_reference"}.intersection(columns)),
        "set_id": scope.source_set_id,
    }
    return columns, options


def _preview_projection(scope, criteria, exclusion_reason_prefix, compute_missing, *, defer_pains=False):
    fields = criteria.required_properties() if compute_missing else ()
    sql, params = _evaluation_sql(scope, criteria, exclusion_reason_prefix, fields, defer_pains=defer_pains)
    structures = ("record", "format", "stored_payload_id", "current_payload_id") if fields else ()
    return fields, sql, params, structures


def prepare_preview_scan(project_db, path, scope, criteria, *, exclusion_reason_prefix, compute_missing, check):
    from amdockvs.project.molecule_scan import prepare_scan

    _, sql, _, structures = _preview_projection(scope, criteria, exclusion_reason_prefix, compute_missing)
    columns, options = _scan_projection(scope, sql, structures)
    prepare_scan(project_db, path, columns, check=check, **options)


def query_molecule_batches(
    project_db, scope, sql, params, *, extra_columns=(), selected=None, check=lambda: None, transform=None,
    sources=None, snapshot=None,
):
    import json
    from contextlib import closing

    import duckdb
    import pyarrow as pa
    import pyarrow.compute as pc

    from amdockvs.project.molecule_scan import molecule_scan
    columns, scan_options = _scan_projection(scope, sql, extra_columns)
    batch_shards = 8 if "record" in columns else 128
    # _molecule_batches derives Ro5 from these four columns when it is requested.
    shard_selected = None
    if selected is not None:
        index, verdict = selected

        def shard_selected(entry):
            bounds = json.loads(entry["meta"] or "{}")
            if "first_id" not in bounds:
                return True
            return index.overlaps(bounds["first_id"], bounds["last_id"])

    # The marks, sets and relations of the scope are bitsets: shards they leave out are not read and
    # their other rows never reach DuckDB.
    from amdockvs.molecules.scope_ids import Unsupported, narrowing
    try:
        keep, drop, _ = narrowing(project_db, scope.filters, scope.source_set_id)
    except (Unsupported, ValueError):
        keep, drop = None, None
    if keep is not None:
        by_selection = shard_selected

        def shard_selected(entry):
            bounds = json.loads(entry["meta"] or "{}")
            if "first_id" in bounds and not keep.any(bounds["first_id"], bounds["last_id"] + 1):
                return False
            return by_selection is None or by_selection(entry)

    scope_fields = {key.partition("__")[0] for key in scope.filters}
    with molecule_scan(project_db, columns, snapshot=snapshot, check=check, **scan_options) as (store, overlays):
        with closing(duckdb.connect(config={"threads": 1, "memory_limit": "64MB"})) as con:
            for batch in store._molecule_batches(columns=columns, include_excluded=True, overlays=overlays,
                                                 shard_selected=shard_selected, batch_shards=batch_shards,
                                                 derive_ro5=False, sources=sources):
                check()
                if keep is not None or drop:
                    ids = batch["id"].to_numpy()
                    batch = batch.filter(pa.array(keep.contains(ids) if keep is not None else ~drop.contains(ids)))
                    if not batch.num_rows:
                        continue
                if selected is not None:
                    candidates = index.ids(batch["id"], verdict)
                    batch = batch.filter(pc.is_in(batch["id"], value_set=candidates))
                    if not batch.num_rows:
                        continue
                if scope.source_set_id is not None:
                    member_ids = overlays.members("members", batch["id"])
                    con.register("amd_molecule_set_members", pa.table({
                        "molecule_id": member_ids,
                        "set_id": pa.repeat(pa.scalar(scope.source_set_id, type=pa.int64()), len(member_ids)),
                    }))
                if "pains_matches" in scope_fields:
                    batch = batch.append_column("pains_matches", pc.fill_null(batch["pains_matches_json"], "null"))
                if "extra_data" in scope_fields:
                    batch = batch.append_column("extra_data", batch["extra_data_json"])
                con.register("amd_molecules", batch)
                result = con.execute(sql, params).fetchall()
                con.unregister("amd_molecules")
                if transform is not None:
                    updated = transform(batch, result)
                    if updated is not batch:
                        con.register("amd_molecules", updated)
                        result = con.execute(sql, params).fetchall()
                        con.unregister("amd_molecules")
                if scope.source_set_id is not None:
                    con.unregister("amd_molecule_set_members")
                yield batch, result


def build_preview_part(
    project_db, scope, criteria, *, exclusion_reason_prefix, compute_missing,
    sources, snapshot, total, check, progress, defer_pains=False,
):
    """Evaluate the allotted input shards, returning the Arrow batches of one result shard."""
    import pyarrow as pa

    from amdockvs.molecules.filter_index import OUTCOME_SCHEMA, PREPARED_SCHEMA, outcome_table
    from amdockvs.molecules.filter_properties import calculate_missing, merge_values

    counts = dict.fromkeys(("scanned", "matched", "nonmatched", "computed"), 0)
    fields, sql, params, structures = _preview_projection(scope, criteria, exclusion_reason_prefix, compute_missing,
                                                         defer_pains=defer_pains)
    rules = [(rule, SmallMoleculeFilterCriteria((rule,)).required_properties())
             for rule in sorted(criteria.rules, key=lambda rule: _FIELD_COST.get(rule.field, 1))]
    visited, computed, tables = 0, {}, []
    deferred = {} if defer_pains else None

    def calculate(batch, result):
        nonlocal computed
        if deferred is not None:
            deferred.clear()
        values, computed = calculate_missing(project_db, batch, result, fields, rules, check, deferred_pains=deferred)
        counts["computed"] += len(computed)
        return merge_values(batch, values)[0]

    for batch, result in query_molecule_batches(
        project_db, scope, sql, params, check=check, transform=calculate if fields else None,
        extra_columns=structures, sources=sources, snapshot=snapshot,
    ):
        counts["scanned"] += len(result)
        counts["matched"] += sum(row[1] == 1 for row in result)
        counts["nonmatched"] += sum(row[1] == 0 for row in result)
        table = outcome_table(result, computed, deferred)
        # A descriptor rule in the scope can remove a row after its properties were computed.
        extra = (computed.keys() | (deferred or {}).keys()) - {row[0] for row in result}
        if extra:
            tables.append(outcome_table(((mid, -1) for mid in sorted(extra)), computed, deferred))
        if table.num_rows:
            tables.append(table)
        visited += batch.num_rows
        progress(min(100.0, 100.0 * visited / max(1, total)))
    check()
    schema = PREPARED_SCHEMA if defer_pains else OUTCOME_SCHEMA
    return counts, pa.concat_tables(tables) if tables else schema.empty_table()


def persist_outcome_properties(project_db, outcomes):
    """Save the descriptors in ``outcomes`` (preview rows) to the live state, filling only its
    missing values, in one publication. Returns the ids saved."""
    import pyarrow as pa
    import pyarrow.compute as pc

    from amdockvs.molecules.filter_index import calculated_values
    from amdockvs.molecules.filter_properties import merge_values
    from amdockvs.project.strata_store import MOLECULE_STATE_SCHEMA, STATE_GROUP_OF, StrataMoleculeStore

    outcomes = outcomes.filter(pc.is_valid(outcomes["properties"]))
    saved = []
    if not outcomes.num_rows:
        return pa.array(saved, type=pa.int64())
    store = StrataMoleculeStore(project_db)
    with store.db.publish():
        for batch in store._molecule_batches(ids=set(outcomes["id"].to_pylist()), include_excluded=True,
                                             columns=MOLECULE_STATE_SCHEMA.names, derive_ro5=False):
            calculated = calculated_values(outcomes, batch)
            batch, changed = merge_values(batch, calculated)
            if changed:
                ids = pa.array(sorted(changed), type=pa.int64())
                rows = batch.filter(pc.is_in(batch["id"], value_set=ids))
                names = {name for values in calculated.values() for name in values}
                for group in {STATE_GROUP_OF[name] for name in names if name in STATE_GROUP_OF}:
                    store.state.write(group, rows.select(store.state.schema_of(group).names))
                saved.append(ids)
    return pa.concat_arrays(saved) if saved else pa.array([], type=pa.int64())


def apply_preview(
    project_db, path, scope, criteria, *, action, reason="", exclusion_reason_prefix="", set_name="",
    check=lambda: None,
):
    """Use the approved IDs, rechecking those candidates against live state in one publication."""
    from tempfile import TemporaryDirectory
    from pathlib import Path

    import pyarrow as pa
    import pyarrow.compute as pc

    from amdockvs.molecules.filter_index import open_preview_index
    from amdockvs.molecules.filter_properties import merge_values
    from amdockvs.project.ipc_scan import sort_batches
    from amdockvs.project.strata_store import MOLECULE_STATE_SCHEMA, MoleculeSetStore, StrataMoleculeStore

    approved = 0 if action == "enrich" else 1
    store = StrataMoleculeStore(project_db)
    with open_preview_index(path, verdict=approved) as index, store.db.publish():
        def use_cached(batch, _result):
            return merge_values(batch, index.calculated(batch))[0]

        def changes():
            for batch, result in _evaluated_batches(
                store.db, scope, criteria, exclusion_reason_prefix=exclusion_reason_prefix,
                selected=(index, approved), extra_columns=MOLECULE_STATE_SCHEMA.names, check=check,
                transform=use_cached,
            ):
                ids = pa.array([mid for mid, verdict in result if verdict == approved], type=pa.int64())
                if len(ids):
                    yield batch.filter(pc.is_in(batch["id"], value_set=ids)).select(MOLECULE_STATE_SCHEMA.names)

        if action == "tag":
            schema = pa.schema([("id", pa.int64())])
            with TemporaryDirectory(prefix="members-", dir=path.parent) as scratch:
                members = Path(scratch) / "ids.arrow"
                count = 0
                with pa.ipc.new_file(str(members), schema) as writer:
                    for table in changes():
                        count += table.num_rows
                        writer.write_table(table.select(["id"]), max_chunksize=8192)

                def ids():
                    with pa.memory_map(str(members), "r") as source:
                        reader = pa.ipc.open_file(source)
                        batches = (reader.get_batch(i) for i in range(reader.num_record_batches))
                        for batch in sort_batches(batches, schema, "id", Path(scratch) / "sort"):
                            check()
                            yield from batch["id"].to_pylist()

                set_id = MoleculeSetStore(store.db).create_from_sorted_ids(set_name, ids(), count=count)
                check()
                return count, set_id

        ids = [table["id"].to_numpy() for table in changes()]
        ids = np.concatenate(ids) if ids else np.zeros(0, np.int64)
        check()
        if action == "enrich":
            return 0, molecule_marks.exclude(store.db, ids, reason)
        return molecule_marks.include(store.db, ids), 0


def cut_counts(project_db) -> list[tuple[str, int]]:
    """Excluded molecules by reason, largest first. Every cut writes its own reason (a filter
    Apply, a diversity pick, a failed preparation...), so a reason is a cut to undo."""
    return molecule_marks.cut_counts(project_db)


def cut_ids(project_db, reason: str) -> list[int]:
    """Ids of the molecules excluded with exactly ``reason``: what undoing that cut re-includes,
    whether or not they pass any rule now (Recover is the rules-based one)."""
    ids = molecule_marks.by_reason(project_db).get(reason)
    return ids.ids().tolist() if ids else []
