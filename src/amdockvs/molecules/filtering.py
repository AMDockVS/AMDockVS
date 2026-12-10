"""Small-molecule filtering over the molecule table, in Arrow.

Filter rules and the MoleculeScope compile to ``ms_flow.table`` expressions, evaluated batch by batch
with Arrow kernels: a rule whose properties are unknown gives null, and ``false AND null`` is false,
so one failed rule decides even when others cannot be evaluated. Mutations write back through
``StrataMoleculeStore``. ``scope_conditions`` (SQL) stays for the table views until they read through
ms_flow too.
"""
from __future__ import annotations

import operator
from typing import Mapping

import numpy as np
from ms_flow.table import Expr, all_of, coalesce, col, if_else, lookup

from amdockvs.chemistry.descriptors import DEFERRED_DESCRIPTOR_FIELDS
from amdockvs.chemistry.filtering import (
    SmallMoleculeFilterCriteria,
    SmallMoleculeFilterField as F,
    SmallMoleculeFilterOperator as OP,
)
from amdockvs.core.record_fields import BASIC_DESCRIPTOR_FIELDS
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project import molecule_marks
from amdockvs.project.strata_query import StrataScope, derived
from amdockvs.molecules.scopes import MoleculeScope

_NUMERIC_OPS = {OP.LT: operator.lt, OP.LTE: operator.le, OP.GT: operator.gt, OP.GTE: operator.ge, OP.EQ: operator.eq}
_SCOPE_OPS = {"eq": operator.eq, "ne": operator.ne, "gt": operator.gt, "gte": operator.ge,
              "lt": operator.lt, "lte": operator.le}

_FIELD_COST = {F.N_ATOMS: 0, **dict.fromkeys(DEFERRED_DESCRIPTOR_FIELDS, 2),
               F.RO5_VIOLATIONS: 3, F.PAINS_MATCHES: 4}

_ALLOWED_FIELDS: frozenset[str] = frozenset(MoleculeRecord.model_fields.keys()) | {
    "ro5_violations",
    "pains_matches",
    "pains_matches_json",
    "pains_any",
    "extra_data",
    "extra_data_json",
}

# Columns a batch gets before evaluation, and what they are read from.
SET_MEMBER = "__in_source_set"
_DERIVED = {SET_MEMBER: (), "pains_matches": ("pains_matches_json",), "extra_data": ("extra_data_json",)}


def rule_passes(rule) -> Expr | None:
    """Whether a molecule passes ``rule``, given its properties are known; None: not a rule we evaluate."""
    if rule.field == F.PAINS_MATCHES:
        return {OP.IS_EMPTY: col("pains_any") == False, OP.HAS_ANY: col("pains_any") == True}.get(rule.operator)  # noqa: E712
    if rule.field == F.RO5_VIOLATIONS:
        count = coalesce(col("ro5_violations"), 0)
        return {OP.IS_EMPTY: count == 0, OP.HAS_ANY: count > 0}.get(rule.operator)
    if rule.field not in _ALLOWED_FIELDS or rule.operator not in _NUMERIC_OPS or rule.value is None:
        return None
    return _NUMERIC_OPS[rule.operator](coalesce(col(rule.field), 0), rule.value)


def property_available(field: str) -> Expr:
    if field == F.N_ATOMS:
        return coalesce(col("n_atoms"), 0) > 0
    if field == F.PAINS_MATCHES:
        return col("pains_any").is_valid()
    if field in BASIC_DESCRIPTOR_FIELDS:
        return col(field).is_valid()
    raise ValueError(f"Unsupported filter property: {field!r}.")


def evaluable(criteria: SmallMoleculeFilterCriteria) -> list[Expr]:
    return [property_available(field) for field in criteria.required_properties()]


def rule_verdict(criteria: SmallMoleculeFilterCriteria) -> Expr:
    """True: passes every rule; false: fails one; null: none failed but some are unknown."""
    tests = []
    for rule in criteria.rules:
        passed = rule_passes(rule)
        if passed is not None:
            tests.append(if_else(all_of(evaluable(SmallMoleculeFilterCriteria((rule,)))), passed))
    return all_of(tests)


def as_verdict(value: Expr) -> Expr:
    """1 / 0 / -1 for true / false / null."""
    return coalesce(if_else(value, 1, if_else(~value, 0)), -1)


def set_members_table(project_db, set_id: str):
    """The molecules of one set (``id``), for :func:`scope_expr`'s lookup."""
    import pyarrow as pa

    from amdockvs.project.strata_store import MoleculeSetStore

    return pa.table({"id": pa.array(MoleculeSetStore(project_db).members(int(set_id)), pa.int64())})


def scope_expr(scope, *, exclusion_reason_prefix: str = "", set_lookup: bool = False) -> Expr:
    """MoleculeScope as an expression over the molecule table. A set scope reads ``SET_MEMBER``,
    or with ``set_lookup`` looks the set's members up (a table view, which has no such column)."""
    conds: list[Expr] = []
    if (set_id := getattr(scope, "source_set_id", None)) is not None:
        conds.append(lookup(col("id"), derived(set_members_table, int(set_id)), "id", "id").is_valid()
                     if set_lookup else col(SET_MEMBER))
    for key, value in dict(getattr(scope, "filters", None) or {}).items():
        field, _, op = str(key).partition("__")
        op = op or "eq"
        if field not in _ALLOWED_FIELDS:
            raise ValueError(f"The molecule filter can't translate scope key '{key}'.")
        column = col(field)
        if op in _SCOPE_OPS:
            conds.append(_SCOPE_OPS[op](column, value))
        elif op == "in":
            conds.append(column.isin(value or ()))
        elif op == "not_in":
            if value:
                conds.append(~column.isin(value))
        elif op == "is_null":
            conds.append(column.is_null() if value else column.is_valid())
        elif op == "is_not_null":
            conds.append(column.is_valid() if value else column.is_null())
        else:
            raise ValueError(f"The molecule filter can't translate scope key '{key}'.")
    if prefix := str(exclusion_reason_prefix or "").strip():
        conds.append(col("exclusion_reason").starts_with(prefix))
    return all_of(conds)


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


def known_column(field: str) -> str:
    """The result column saying whether ``field`` is known."""
    return f"known:{field}"


def _evaluation(scope, criteria, exclusion_reason_prefix, property_fields, *, defer_pains=False):
    """``(where, outputs)``: the rows to evaluate, and per row its ``verdict``, whether each of
    ``property_fields`` is known and, with ``defer_pains``, the verdict without the PAINS rules (``cheap``)."""
    where = scope_expr(scope, exclusion_reason_prefix=exclusion_reason_prefix)
    outputs = {"verdict": as_verdict(rule_verdict(criteria)),
               **{known_column(name): property_available(name) for name in property_fields}}
    if defer_pains:
        cheap = SmallMoleculeFilterCriteria(tuple(rule for rule in criteria.rules if rule.field != F.PAINS_MATCHES))
        outputs["cheap"] = as_verdict(rule_verdict(cheap))
    return where, outputs


def _evaluated_batches(project_db, scope, criteria, *, exclusion_reason_prefix="", property_fields=(), **options):
    scope = scope or MoleculeScope()
    where, outputs = _evaluation(scope, criteria, exclusion_reason_prefix, property_fields)
    yield from query_molecule_batches(project_db, scope, where, outputs, **options)


def _scan_projection(scope, exprs, extra_columns=()):
    names = frozenset().union(*(expr.columns for expr in exprs))
    read = [name for name in sorted(names) if name not in _DERIVED]
    read += [source for name in sorted(names) if name in _DERIVED for source in _DERIVED[name]]
    if "pains_any" in read:
        read.append("pains_matches_json")  # computing PAINS fills both
    columns = tuple(dict.fromkeys((*extra_columns, "id", *read)))
    options = {
        "roles": bool({"role_mask", "is_ligand", "is_receptor", "is_reference"}.intersection(columns)),
        "set_id": scope.source_set_id,
    }
    return columns, options


def _preview_projection(scope, criteria, exclusion_reason_prefix, compute_missing, *, defer_pains=False):
    fields = criteria.required_properties() if compute_missing else ()
    where, outputs = _evaluation(scope, criteria, exclusion_reason_prefix, fields, defer_pains=defer_pains)
    structures = ("record", "format", "has_stored", "has_current") if fields else ()
    return fields, where, outputs, structures


def prepare_preview_scan(project_db, path, scope, criteria, *, exclusion_reason_prefix, compute_missing, check):
    from amdockvs.project.molecule_scan import prepare_scan

    _, where, outputs, structures = _preview_projection(scope, criteria, exclusion_reason_prefix, compute_missing)
    columns, options = _scan_projection(scope, (where, *outputs.values()), structures)
    prepare_scan(project_db, path, columns, check=check, **options)


def _evaluate(batch, where: Expr, outputs: Mapping[str, Expr]):
    """An Arrow table: ``id`` and each output, for the rows of ``batch`` that ``where`` keeps."""
    import pyarrow as pa

    kept = batch.filter(where.mask(batch))
    columns = {"id": kept["id"]}
    for name, expr in outputs.items():
        value = expr.evaluate(kept)
        columns[name] = pa.repeat(value, kept.num_rows) if isinstance(value, pa.Scalar) else value
    return pa.table(columns)


def query_molecule_batches(
    project_db, scope, where: Expr, outputs: Mapping[str, Expr], *, extra_columns=(), selected=None,
    check=lambda: None, transform=None, sources=None, snapshot=None,
):
    """``(batch, result)`` per molecule batch of ``scope``: ``result`` is an Arrow table of ``id``
    and the named ``outputs`` for the rows ``where`` keeps. ``transform(batch, result)`` may return
    an updated batch, evaluated again."""
    import json

    import pyarrow as pa
    import pyarrow.compute as pc

    from amdockvs.project.molecule_scan import molecule_scan
    columns, scan_options = _scan_projection(scope, (where, *outputs.values()), extra_columns)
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
    # their other rows are never evaluated.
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
                members = overlays.members("members", batch["id"])
                batch = batch.append_column(SET_MEMBER, pc.is_in(batch["id"], value_set=members))
            if "pains_matches" in scope_fields:
                batch = batch.append_column("pains_matches", pc.fill_null(batch["pains_matches_json"], "null"))
            if "extra_data" in scope_fields:
                batch = batch.append_column("extra_data", batch["extra_data_json"])
            result = _evaluate(batch, where, outputs)
            if transform is not None:
                updated = transform(batch, result)
                if updated is not batch:
                    batch, result = updated, _evaluate(updated, where, outputs)
            yield batch, result

def build_preview_part(
    project_db, scope, criteria, *, exclusion_reason_prefix, compute_missing,
    sources, snapshot, total, check, progress, defer_pains=False,
):
    """Evaluate the allotted input shards, returning the Arrow batches of one result shard."""
    import pyarrow as pa
    import pyarrow.compute as pc

    from amdockvs.molecules.filter_index import OUTCOME_SCHEMA, PREPARED_SCHEMA, outcome_table
    from amdockvs.molecules.filter_properties import calculate_missing, merge_values

    counts = dict.fromkeys(("scanned", "matched", "nonmatched", "computed"), 0)
    fields, where, outputs, structures = _preview_projection(scope, criteria, exclusion_reason_prefix, compute_missing,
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
        project_db, scope, where, outputs, check=check, transform=calculate if fields else None,
        extra_columns=structures, sources=sources, snapshot=snapshot,
    ):
        verdicts = result["verdict"]
        counts["scanned"] += result.num_rows
        counts["matched"] += pc.sum(pc.equal(verdicts, 1)).as_py() or 0
        counts["nonmatched"] += pc.sum(pc.equal(verdicts, 0)).as_py() or 0
        table = outcome_table(result, computed, deferred)
        # A descriptor rule in the scope can remove a row after its properties were computed.
        touched = pa.array(sorted(computed.keys() | (deferred or {}).keys()), pa.int64())
        extra = touched.filter(pc.invert(pc.is_in(touched, value_set=result["id"])))
        if len(extra):
            tables.append(outcome_table(pa.table({"id": extra, "verdict": pa.repeat(pa.scalar(-1, pa.int64()), len(extra))}),
                                        computed, deferred))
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
            calculated = calculated_values(outcomes, batch, project_db)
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
    check=lambda: None, progress=lambda done: None,
):
    """Use the approved IDs, rechecking those candidates against live state in one publication.
    ``progress(done)``: approved candidates rechecked so far, after each batch."""
    import pyarrow.compute as pc
    from ms_flow.strata import IdSet

    from amdockvs.molecules.filter_index import open_preview_index
    from amdockvs.molecules.filter_properties import merge_values
    from amdockvs.project.strata_store import MOLECULE_STATE_SCHEMA, MoleculeSetStore, StrataMoleculeStore

    approved = 0 if action == "enrich" else 1
    store = StrataMoleculeStore(project_db)
    with open_preview_index(path, verdict=approved) as index, store.db.publish():
        def use_cached(batch, _result):
            return merge_values(batch, index.calculated(batch, project_db))[0]

        def changes():
            done = 0
            for batch, result in _evaluated_batches(
                store.db, scope, criteria, exclusion_reason_prefix=exclusion_reason_prefix,
                selected=(index, approved), extra_columns=MOLECULE_STATE_SCHEMA.names, check=check,
                transform=use_cached,
            ):
                ids = result["id"].filter(pc.equal(result["verdict"], approved))
                done += len(ids)
                progress(done)
                if len(ids):
                    yield batch.filter(pc.is_in(batch["id"], value_set=ids)).select(MOLECULE_STATE_SCHEMA.names)

        if action == "tag":  # a set is a bitset: OR each batch in, 1 bit per id
            members = IdSet()
            for table in changes():
                members = members | IdSet.from_ids(table["id"].to_numpy())
                check()
            set_id = MoleculeSetStore(store.db).create_filter_set(set_name, members)
            check()
            return len(members), set_id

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
