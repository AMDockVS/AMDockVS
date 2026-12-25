"""Strata-backed table configs for the docking results view.

These are declarative specs, not widgets: every computed column here is an
:class:`ms_flow.table.Expr` that :class:`StrataQueryBuilder` evaluates over Arrow, looking up
the Strata tables, the SQLite ``amd_docking_runs`` / ``amd_codes`` tables and the aggregates
built here per read (:func:`derived`).
They live outside ``ui/`` so widgets stay free of SQLAlchemy; ``ms_table`` imports lazily,
so ``table_config`` loads no Qt (ms_components > 0.9.0).
"""
from __future__ import annotations

import threading
from functools import partial
from typing import Any

import pyarrow as pa
import pyarrow.compute as pc
from ms_components.ms_table.table_config import (
    AlignHint,
    ColumnDef,
    ColumnKind,
    FilterOperator,
    FilterSpec,
    SortSpec,
    TableConfig,
    TableLoadMode,
)
from ms_flow.strata import IdSet
from ms_flow.table import Expr, coalesce, col, concat, if_else, lookup

from amdockvs.binding_sites.repository import site_name_expr
from amdockvs.core.constants import (
    TABLE_CODES,
    TABLE_DOCKING_RUNS,
    TABLE_MOLECULES,
    TABLE_SCREENING_TARGETS,
)
from amdockvs.core.vocab import TargetState
from amdockvs.models import DockingResultRecord, MoleculeRecord
from amdockvs.models.codes import code_id
from amdockvs.project.strata_query import arrow_table, derived


def fmt_float(value: float | None) -> str:
    return "-" if value is None else f"{value:.2f}"


_REDOCKING_CODE = code_id("run_kind", "redocking")
_STOPPED = (TargetState.FAILED, TargetState.CANCELED)

_RUNS = pa.schema([("id", pa.int64()), ("run_kind", pa.int64()), ("protocol_hash", pa.string()),
                   ("protocol_label", pa.string())])
_RESULTS = pa.schema([("docking_run_id", pa.int64()), ("receptor_molecule_id", pa.int64()),
                      ("ligand_molecule_id", pa.int64()), ("pose_rank", pa.int64()), ("score", pa.float64())])
_PAIRS = pa.schema([f for f in _RESULTS if f.name != "pose_rank"])
_KEYS = ["receptor_molecule_id", "docking_run_id", "ligand_molecule_id"]
_TARGETS = pa.schema([("docking_run_id", pa.int64()), ("receptor_entity_id", pa.int64()),
                      ("state", pa.string()), ("ligands_total", pa.int64()), ("ligands_done", pa.int64())])


def _run_field(name: str) -> Expr:
    """A column of the row's docking run (``amd_docking_runs``)."""
    return lookup(col("docking_run_id"), TABLE_DOCKING_RUNS, "id", name)


def _run_kind() -> Expr:
    return coalesce(lookup(_run_field("run_kind"), TABLE_CODES, "id", "name"), "")


def _molecule_name(column: str) -> Expr:
    """The molecule's name, or `#id` when it was imported without one (a SMILES file with no titles)."""
    name = lookup(col(column), TABLE_MOLECULES, "id", "name")
    return coalesce(if_else(name != "", name), concat("#", col(column)))


# -- Aggregates: tables the rows look up, kept until the project is written (`arrow_table`) ------
# They are rebuilt after every write, from partials (`_folded`) that a write only adds its rows to.

def _read(project_db, name: str, schema: pa.Schema) -> pa.Table:
    table = arrow_table(project_db, name, schema.names)
    if not table.num_rows:
        return schema.empty_table()
    return pa.table({f.name: pc.cast(table[f.name], f.type) for f in schema})


def _with_runs(project_db, table: pa.Table) -> pa.Table:
    """``table`` with its run's kind, program and label; a row of a run that is gone has none.
    For small tables only: a big one is narrowed by `_runs_of` ids instead."""
    runs = _read(project_db, TABLE_DOCKING_RUNS, _RUNS)
    at = pc.index_in(table["docking_run_id"], value_set=runs["id"])
    for name in ("run_kind", "protocol_hash", "protocol_label"):
        table = table.append_column(name, pc.take(runs[name], at))
    return table


def _not_redocking(table: pa.Table, protocol_hash: str = "") -> pa.Table:
    keep = pc.not_equal(table["run_kind"], _REDOCKING_CODE)
    if protocol_hash:
        keep = pc.and_(keep, pc.equal(table["protocol_hash"], protocol_hash))
    return table.filter(keep)


def _runs_of(project_db, protocol_hash: str = "") -> pa.Array:
    """The ids of the runs `_not_redocking` keeps: the results are filtered by them, never
    widened with their run's columns (that copied strings onto every row of millions)."""
    return _not_redocking(_read(project_db, TABLE_DOCKING_RUNS, _RUNS), protocol_hash)["id"]


def _in(table: pa.Table, run_ids: pa.Array) -> pa.Table:
    return table.filter(pc.is_in(table["docking_run_id"], value_set=run_ids))


def _typed(table: pa.Table, schema: pa.Schema) -> pa.Table:
    typed = {f.name: pc.cast(table[f.name], f.type) for f in schema}
    return pa.table({"id": table["id"], **typed} if "id" in table.column_names else typed)


_FOLDS: dict[tuple, tuple] = {}  # (project, what) -> (results version, ids folded in, partial)
_FOLD_LOCK = threading.Lock()  # ponytail: one lock for all; per-slot locks if reads wait on each other


def _folded(project_db, what: tuple, schema: pa.Schema, keys: list[str], reduce, merge) -> pa.Table:
    """``merge`` of ``reduce(rows of the read, the table)`` over every docking result
    (``schema`` columns), one row per
    ``keys``, kept across writes: a write that only appends rows folds those in, as a running job
    does after each task. A delete, a repack or a row written again reads the whole table again,
    a shard at a time."""
    from amdockvs.project.strata_store import DockingResultStore

    store = DockingResultStore(project_db)
    rows = store.rows
    slot = (str(store.db.db_path), *what)
    with _FOLD_LOCK:
        version = rows.version()
        hit = _FOLDS.get(slot)
        if hit is not None and hit[0] == version:
            return hit[2]
        new = None if hit is None else rows.written_since(hit[0], schema.names)
        if new is not None and not (new & hit[1]):
            seen = hit[1] | new
            part = reduce(_typed(rows.read(schema.names, ids=new), schema), rows)
            partial = pa.concat_tables([hit[2], part])
            # A task brings ligands of its own: a merge (a second over millions) only when it
            # brings a key already there; the chunks a write adds are joined now and then.
            if _overlaps(hit[2], part, keys):
                partial = merge(partial)
            elif partial.column(0).num_chunks > 64:
                partial = partial.combine_chunks()
        else:
            seen = rows.ids()
            partial = merge(pa.concat_tables([reduce(schema.empty_table(), rows), *(
                reduce(_typed(batch, schema), rows) for batch in rows.scan(schema.names))]))
        # A write while folding, or one a publication may still roll back, is folded next time.
        if store.db.publication is None and rows.version() == version:
            _FOLDS[slot] = (version, seen, partial)
        return partial


def _overlaps(table: pa.Table, part: pa.Table, keys: list[str]) -> bool:
    """Whether ``part`` holds a ``keys`` value ``table`` holds: the few rows of ``table`` with one
    of ``part``'s ligands are matched, not all of them."""
    near = table.filter(pc.is_in(table["ligand_molecule_id"], value_set=part["ligand_molecule_id"]))
    return near.num_rows > 0 and near.join(part.select(keys), keys, join_type="left semi").num_rows > 0


_COUNTS = ("poses", "scored", "failed")


def _with_counts(grouped: pa.Table, *names: str) -> pa.Table:
    return pa.table({**{k: grouped[k] for k in _KEYS}, **dict(zip(_COUNTS, (grouped[n] for n in names)))})


def _failed(part: pa.Table, rows) -> pa.Array:
    """Which rows of ``part`` the engine rejected: it says so with an error, and stores the pair
    as that one row with no score. Only a row with no score can be one, and a screening that
    works has none, so the error column is read for those rows alone and never for all of them."""
    unscored = pc.is_null(part["score"])
    if not pc.any(unscored).as_py():
        return pc.cast(unscored, pa.int64())
    errors = rows.read(["error"], ids=IdSet.from_ids(part.filter(unscored)["id"]))
    failed = errors.filter(pc.not_equal(pc.fill_null(errors["error"], ""), ""))["id"]
    return pc.cast(pc.is_in(part["id"], value_set=failed.combine_chunks()), pa.int64())


def _count_poses(part: pa.Table, rows) -> pa.Table:
    """``part``'s poses per pair: how many, how many scored, and how many the engine rejected."""
    part = pa.table({**{k: part[k] for k in _KEYS}, "score": part["score"], "failed": _failed(part, rows)})
    return _with_counts(part.group_by(_KEYS).aggregate(
        [([], "count_all"), ("score", "count"), ("failed", "sum")]), "count_all", "score_count", "failed_sum")


def _kept(pairs: pa.Table) -> pa.Table:
    """``pairs`` the engine docked: one whose every pose failed is not one of them."""
    return pairs.filter(pc.less(pairs["failed"], pairs["poses"]))


def _pairs(project_db) -> pa.Table:
    """Per (receptor, run, ligand) docked: its poses, and how many are scored or failed."""
    return _folded(project_db, ("pairs",), _PAIRS, _KEYS, _count_poses,
                   lambda part: _with_counts(part.group_by(_KEYS).aggregate(
                       [(name, "sum") for name in _COUNTS]), *(f"{name}_sum" for name in _COUNTS)))


def _per_run(pairs: pa.Table) -> dict[tuple[int, int], int]:
    """Ligands per (receptor, run) of ``pairs``, one row per (receptor, run, ligand): its rows."""
    grouped = pairs.group_by(["receptor_molecule_id", "docking_run_id"]).aggregate([([], "count_all")])
    return dict(zip(zip(grouped["receptor_molecule_id"].to_pylist(), grouped["docking_run_id"].to_pylist()),
                    grouped["count_all"].to_pylist()))


def _per_receptor(pairs: pa.Table, per_run: dict[tuple[int, int], int]) -> dict[int, int]:
    """Distinct ligands per receptor of ``pairs`` (``per_run``: `_per_run` of them). A receptor
    of one run counts that run's rows; only one of several runs is counted distinct (that is
    ~40x slower over millions)."""
    counts: dict[int, int] = {}
    for receptor, _run in per_run:
        counts[receptor] = counts.get(receptor, 0) + 1
    several = [receptor for receptor, runs in counts.items() if runs > 1]
    counts = {receptor: n for (receptor, _run), n in per_run.items()}
    if several:
        pairs = pairs.filter(pc.is_in(pairs["receptor_molecule_id"], value_set=pa.array(several, pa.int64())))
        grouped = pairs.group_by("receptor_molecule_id").aggregate([("ligand_molecule_id", "count_distinct")])
        counts.update(zip(grouped["receptor_molecule_id"].to_pylist(),
                          grouped["ligand_molecule_id_count_distinct"].to_pylist()))
    return counts


def receptor_progress_table(project_db, protocol_hash: str = "") -> pa.Table:
    """Per receptor docked or scheduled: Ligands/Docked/state of one program (or every one),
    Scored, and ``in_play``. A run's latest plan per program counts; ``expected`` (every ligand
    docked) stands in where no plan does."""
    plain, mine = _runs_of(project_db), _runs_of(project_db, protocol_hash)
    pairs = _pairs(project_db)
    receptors = set(pc.unique(_in(pairs, plain)["receptor_molecule_id"]).to_pylist())
    docked_results = _kept(pairs)
    scored_results = pairs.filter(pc.greater(pairs["scored"], 0))
    scoped = _in(docked_results, mine)
    own = _per_run(docked_results)

    def in_runs(runs: pa.Array) -> dict[tuple[int, int], int]:
        runs = set(runs.to_pylist())
        return {key: n for key, n in own.items() if key[1] in runs}

    docked = _per_receptor(scoped, in_runs(mine))
    scored = _per_receptor(_in(scored_results, plain), _per_run(_in(scored_results, plain)))
    expected_ = []

    def expected():  # only where a receptor has no plan, and once
        if not expected_:
            expected_.append(next(iter(docked.values())) if len(docked) == 1
                             else pc.count_distinct(scoped["ligand_molecule_id"]).as_py())
        return expected_[0]

    targets = _read(project_db, TABLE_SCREENING_TARGETS, _TARGETS)
    latest: dict[tuple, dict] = {}
    for plan in _not_redocking(_with_runs(project_db, targets), protocol_hash).to_pylist():
        key = (plan["receptor_entity_id"], plan["protocol_hash"])
        if key not in latest or plan["docking_run_id"] > latest[key]["docking_run_id"]:
            latest[key] = plan
    plans: dict[int, list[dict]] = {}
    for (receptor, _hash), plan in latest.items():
        done = plan["ligands_done"]
        plan["docked"] = None if done is None else done + own.get((receptor, plan["docking_run_id"]), 0)
        plans.setdefault(receptor, []).append(plan)

    def total(values, fallback):
        values = [v for v in values if v is not None]
        return sum(values) if values else fallback()

    rows = []
    for receptor in sorted({*receptors, *targets["receptor_entity_id"].to_pylist()}):
        mine = plans.get(receptor, [])
        state = max(mine, key=lambda p: (p["state"] in _STOPPED, p["docking_run_id"]), default=None)
        lines = [f"{p['protocol_label'] or ''}\t{p['docked']}\t{p['ligands_total']}" for p in mine
                 if p["docked"] is not None and p["ligands_total"] is not None]
        rows.append({
            "id": receptor,
            "ligands": total((p["ligands_total"] for p in mine), expected),
            "progress": total((p["docked"] for p in mine), lambda: docked.get(receptor, 0)),
            "run_state": state and state["state"],
            "per_program": "\n".join(lines) if lines and not protocol_hash else None,
            "scored": scored.get(receptor, 0),
            "in_play": True,
        })
    return pa.Table.from_pylist(rows, schema=pa.schema([
        ("id", pa.int64()), ("ligands", pa.int64()), ("progress", pa.int64()), ("run_state", pa.string()),
        ("per_program", pa.string()), ("scored", pa.int64()), ("in_play", pa.bool_())]))


def receptor_progress_columns(protocol_hash: str = "") -> dict[str, Expr]:
    """The receptor pane's Ligands/Docked/state of one program, or summed over every program."""
    name = derived(receptor_progress_table, protocol_hash)

    def value(column):
        return lookup(col("id"), name, "id", column)

    return {
        "ligands": value("ligands"),
        "progress": value("progress"),
        "run_state": value("run_state"),
        "per_program": value("per_program"),
        "scored": coalesce(value("scored"), 0),
        # A receptor a run scheduled belongs here from the moment it is scheduled: in a
        # campaign its results land at the end, and until then it would be invisible.
        "in_play": coalesce(value("in_play"), False),
    }


def receptor_progress(project_db, receptor_ids=(), protocol_hash: str = "") -> dict[int, dict[str, Any]]:
    """The same Ligands/Docked/state cells, to patch a live table in place: of these receptors,
    or of every receptor a run planned (how a newly planned one is noticed)."""
    ids = {int(value) for value in receptor_ids if int(value) > 0}
    if receptor_ids and not ids:
        return {}
    names = ("ligands", "progress", "run_state", "per_program")
    return {int(row["id"]): {n: row[n] for n in names}
            for row in arrow_table(project_db, derived(receptor_progress_table, protocol_hash)).to_pylist()
            if row["id"] in ids or not ids}


def pose_counts_table(project_db) -> pa.Table:
    """Poses per (receptor, ligand, run), keyed ``receptor:ligand:run``."""
    pairs = _pairs(project_db)
    keys = ["receptor_molecule_id", "ligand_molecule_id", "docking_run_id"]
    key = pc.binary_join_element_wise(*(pc.cast(pairs[k], pa.string()) for k in keys), ":")
    return pa.table({"key": key, "poses": pairs["poses"]})


def _pose_count_expr() -> Expr:
    key = concat(col("receptor_molecule_id"), ":", col("ligand_molecule_id"), ":", col("docking_run_id"))
    return coalesce(lookup(key, derived(pose_counts_table), "key", "poses"), 0)


def _progress_tooltip(row: dict) -> str:
    ligands = int(row.get("ligands") or 0)
    docked = int(row.get("progress") or 0)
    text = f"{docked:,} of {ligands:,} ligands docked, {max(ligands - docked, 0):,} pending"
    each = [line.split("\t") for line in str(row.get("per_program") or "").splitlines()]
    if len(each) < 2:
        return text
    return text + "\n" + "".join(f"\n{label}: {int(done):,} of {int(total):,}" for label, done, total in sorted(each))


def _progress_tone(row: dict) -> str:
    """Red when this receptor's latest run stopped before the end, failed or canceled."""
    return "red" if row.get("run_state") in _STOPPED else "green"


def results_receptor_config(protocol_hash: str = "") -> TableConfig:
    """`protocol_hash` scopes Ligands/Docked to one program; swap them with
    `receptor_progress_columns` when the program filter changes."""
    progress = receptor_progress_columns(protocol_hash)
    return TableConfig(
        model_class=MoleculeRecord,
        columns=[
            ColumnDef("name", label="Receptor", width=120),
            # Hidden: the Docked bar already shows "done/total"; kept because it is the bar's max.
            ColumnDef("ligands", label="Ligands", visible=False, kind=ColumnKind.INTEGER,
                      align=AlignHint.RIGHT, expr=progress["ligands"], width=75, sortable=False),
            ColumnDef("progress", label="Docked", kind=ColumnKind.PROGRESS, progress_max="ligands",
                      expr=progress["progress"], width=160, sortable=False, filterable=False,
                      tooltip=_progress_tooltip, progress_tone=_progress_tone),
            ColumnDef("run_state", visible=False, expr=progress["run_state"], sortable=False),
            ColumnDef("per_program", visible=False, expr=progress["per_program"], sortable=False),
            ColumnDef("scored", label="Scored", visible=False, kind=ColumnKind.INTEGER,
                      align=AlignHint.RIGHT, expr=progress["scored"], width=65, sortable=False),
            ColumnDef("in_play", visible=False, expr=progress["in_play"]),
        ],
        default_filters=[
            FilterSpec("is_receptor", FilterOperator.EQ, True),
            FilterSpec("in_play", FilterOperator.EQ, True),
        ],
        default_sort=[],
        load_mode=TableLoadMode.INFINITE,
        infinite_cache_pages=2,
        multi_select=False,
        show_filters=False,
        show_search=False,
        show_record_count=False,
        empty_message="No receptor has been docked or scheduled yet",
    )


# What each Ligand column means, on hover over its header. The formulas are the ones
# `metrics.docking_metrics` uses; the "good" bars are common rules of thumb, not AMDock's.
_LIGAND_HELP = {
    "score": "Best docking score of this ligand (kcal/mol, lower is better).",
    "ligand_efficiency": ("Ligand efficiency: score / heavy atoms (kcal/mol per atom).\n"
                          "More negative is better; around -0.3 or better is a common bar."),
    "lipophilic_efficiency": ("Lipophilic ligand efficiency: pKi - cLogP.\n"
                              "Higher is better; affinity not bought with greasiness (5+ is good)."),
    "predicted_pki": ("Predicted pKi: -log10(Ki), Ki estimated from the score as dG = RT ln(Ki).\n"
                      "Higher is better; 7 is about 100 nM."),
    "fit_quality": ("Fit quality: |LE| scaled to the LE expected for this size (Reynolds/Hopkins).\n"
                    "Removes the bias toward small ligands; 0.8 or above is good."),
    "bei": ("Binding efficiency index: pKi / molecular weight (kDa).\n"
            "Higher is better; 20+ is typical of good leads."),
    "sei": ("Surface efficiency index: pKi / (TPSA / 100 Å²).\n"
            "Higher is better; affinity per unit of polar surface."),
    "pose_count": "Poses saved for this ligand. Pick it to list them in the Pose table.",
}


def results_ligand_config() -> TableConfig:
    config = TableConfig(
        model_class=DockingResultRecord,
        columns=[
            ColumnDef("ligand_name", label="Ligand", width=120,
                      expr=_molecule_name("ligand_molecule_id")),
            ColumnDef("score", label="Best", kind=ColumnKind.NUMBER, align=AlignHint.RIGHT,
                      formatter=fmt_float, width=65),
            ColumnDef("ligand_efficiency", label="LE", kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, formatter=fmt_float, width=55),
            ColumnDef("lipophilic_efficiency", label="LLE", kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, expr=col("lle"), formatter=fmt_float,
                      width=60),
            ColumnDef("predicted_pki", label="pKi", kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, formatter=fmt_float, width=55),
            ColumnDef("fit_quality", label="FQ", kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, formatter=fmt_float, width=55),
            ColumnDef("bei", label="BEI", kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, formatter=fmt_float, width=72),
            ColumnDef("sei", label="SEI", visible=False, kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, formatter=fmt_float, width=65),
            # Hidden: the Pose table beside it already lists (and counts) them.
            ColumnDef("pose_count", label="Poses", visible=False, kind=ColumnKind.INTEGER,
                      align=AlignHint.RIGHT, expr=_pose_count_expr(), width=65),
            # Shown only under "All programs": a ligand docked by two programs is two rows.
            ColumnDef("protocol_label", label="Program", visible=False, expr=_run_field("protocol_label"),
                      width=110),
            ColumnDef("protocol_hash", visible=False, expr=_run_field("protocol_hash")),
            ColumnDef("run_id", visible=False, expr=_run_field("run_id")),
            ColumnDef("run_kind", visible=False, expr=_run_kind()),
            ColumnDef("score_sort", visible=False,
                      expr=coalesce(col("score"), 1.0e100)),
        ],
        default_filters=[
            FilterSpec("receptor_molecule_id", FilterOperator.EQ, -1),
            FilterSpec("pose_rank", FilterOperator.EQ, 1),
            FilterSpec("run_kind", FilterOperator.NEQ, "redocking"),
        ],
        default_sort=[SortSpec("score_sort")],
        page_size=100,
        load_mode=TableLoadMode.INFINITE,
        infinite_cache_pages=2,
        multi_select=True,  # several rows side by side in PyMOL
        show_filters=False,
        show_search=False,
        empty_message="No ligands for this receptor and filter scope",
        stretch_last_column=False,
    )
    for column in config.columns:
        column.header_tooltip = _LIGAND_HELP.get(column.field)
    return config


def offtarget_scores_table(project_db, receptor_id: str, pose_rank: str, protocol_hash: str) -> pa.Table:
    """Per ligand, its best score on ``receptor_id`` at pose ``pose_rank`` by ``protocol_hash``."""
    receptor, rank = int(receptor_id), int(pose_rank)

    def best(part: pa.Table) -> pa.Table:
        keys = ["docking_run_id", "ligand_molecule_id"]
        grouped = part.group_by(keys).aggregate([("score", "min")])
        return pa.table({**{k: grouped[k] for k in keys}, "score": grouped["score_min"]})

    def at_pose(part: pa.Table, _rows=None) -> pa.Table:
        return best(part.filter(pc.and_(pc.equal(part["receptor_molecule_id"], receptor),
                                        pc.equal(part["pose_rank"], rank))))

    scores = _in(_folded(project_db, ("offtarget", receptor, rank), _RESULTS, ["docking_run_id", "ligand_molecule_id"],
                         at_pose, best), _runs_of(project_db, protocol_hash))
    if len(pc.unique(scores["docking_run_id"])) > 1:  # one run: a row per ligand already
        grouped = scores.group_by("ligand_molecule_id").aggregate([("score", "min")])
        scores = pa.table({"ligand_molecule_id": grouped["ligand_molecule_id"], "score": grouped["score_min"]})
    return scores.select(["ligand_molecule_id", "score"])


def docked_on_table(project_db, protocol_hash: str, receptor_ids: str) -> pa.Table:
    """The ligands ``protocol_hash`` docked on any of ``receptor_ids`` (comma separated)."""
    ids = pa.array([int(i) for i in receptor_ids.split(",") if i], pa.int64())
    pairs = _kept(_in(_pairs(project_db), _runs_of(project_db, protocol_hash)))
    # A ligand on several of them repeats: a lookup takes the first, no unique over millions.
    return pairs.filter(pc.is_in(pairs["receptor_molecule_id"], value_set=ids)).select(["ligand_molecule_id"])


def _offtarget_score(receptor_id: int, pose_rank: int, protocol_hash: str) -> Expr:
    """The score of this row's ligand on another receptor: that receptor's pose ``pose_rank``
    from a run of the same protocol."""
    name = derived(offtarget_scores_table, int(receptor_id), int(pose_rank), protocol_hash)
    return lookup(col("ligand_molecule_id"), name, "ligand_molecule_id", "score")


def offtarget_config(
    *,
    target: tuple[int, str],
    off_targets: list[tuple[int, str]],
    ranks: dict[int, int],
    protocol_hash: str,
    tooltip=None,
) -> TableConfig:
    """One row per ligand docked on the target and on at least one off-target."""
    target_id, target_name = target
    target_rank = int(ranks.get(target_id, 1))
    target_score = (
        col("score")
        if target_rank == 1
        else _offtarget_score(target_id, target_rank, protocol_hash)
    )

    def tip(receptor_id):
        return None if tooltip is None else partial(tooltip, receptor_id)

    columns = [
        ColumnDef("ligand_name", label="Ligand", width=140,
                  expr=_molecule_name("ligand_molecule_id")),
        ColumnDef("target_score", label=f"{target_name} (T)", kind=ColumnKind.NUMBER, width=110,
                  expr=target_score, tooltip=tip(target_id)),
    ]
    for receptor_id, name in off_targets:
        score = _offtarget_score(receptor_id, ranks.get(receptor_id, 1), protocol_hash)
        columns.append(ColumnDef(f"ddg_{int(receptor_id)}", label=name, kind=ColumnKind.NUMBER,
                                 width=110, expr=score - target_score,
                                 tooltip=tip(receptor_id)))
    filters: list[FilterSpec] = [
        FilterSpec("receptor_molecule_id", FilterOperator.EQ, int(target_id)),
        FilterSpec("pose_rank", FilterOperator.EQ, 1),
        FilterSpec("score", FilterOperator.NOT_NULL, None),
        FilterSpec("protocol_hash", FilterOperator.EQ, protocol_hash),
        FilterSpec("run_kind", FilterOperator.NEQ, "redocking"),
    ]
    if off_targets:
        name = derived(docked_on_table, protocol_hash, ",".join(str(int(rid)) for rid, _ in off_targets))
        columns.append(ColumnDef("docked_elsewhere", visible=False, expr=lookup(
            col("ligand_molecule_id"), name, "ligand_molecule_id", "ligand_molecule_id").is_valid()))
        filters.append(FilterSpec("docked_elsewhere", FilterOperator.EQ, True,
                                  label="docked on an off-target"))
    columns += [
        ColumnDef("protocol_hash", visible=False, expr=_run_field("protocol_hash")),
        ColumnDef("run_kind", visible=False, expr=_run_kind()),
    ]
    return TableConfig(
        model_class=DockingResultRecord,
        columns=columns,
        default_filters=filters,
        default_sort=[SortSpec("target_score")],
        page_size=100,
        load_mode=TableLoadMode.INFINITE,
        infinite_cache_pages=2,
        multi_select=False,
        show_filters=False,
        show_search=False,
        row_height=32,
        empty_message="No ligand docked on the target and an off-target with this protocol",
    )


def results_pose_config() -> TableConfig:
    return TableConfig(
        model_class=DockingResultRecord,
        columns=[
            ColumnDef("pose_rank", label="Pose", kind=ColumnKind.INTEGER, align=AlignHint.RIGHT, sortable=False,
                      width=65),
            ColumnDef("score", label="Score", kind=ColumnKind.NUMBER, align=AlignHint.RIGHT,
                      formatter=fmt_float, sortable=False, width=75),
            ColumnDef("rmsd_vs_reference", label="RMSD ref", kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, formatter=fmt_float, width=65),
            ColumnDef("binding_site", label="Site", expr=site_name_expr(), sortable=False, width=90),
            ColumnDef("ligand_efficiency", label="LE", visible=False, kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, formatter=fmt_float, width=65),
            ColumnDef("predicted_pki", label="pKi", visible=False, kind=ColumnKind.NUMBER,
                      align=AlignHint.RIGHT, formatter=fmt_float, width=65),
            ColumnDef("protocol_hash", visible=False, expr=_run_field("protocol_hash")),
            ColumnDef("run_id", visible=False, expr=_run_field("run_id")),
            ColumnDef("run_kind", visible=False, expr=_run_kind()),
        ],
        default_sort=[SortSpec("pose_rank")],
        page_size=20,
        load_mode=TableLoadMode.INFINITE,
        infinite_cache_pages=2,
        multi_select=True,  # several rows side by side in PyMOL
        show_filters=False,
        show_search=False,
        empty_message="No poses for this ligand",
    )
