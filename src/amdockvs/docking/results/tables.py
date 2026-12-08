"""DuckDB/Strata-backed table configs for the docking results view.

These are declarative specs, not widgets: every computed column here is a
:class:`StrataExpr` that :class:`StrataQueryBuilder` evaluates inside DuckDB over
Strata Arrow tables and the SQLite ``amd_docking_runs`` / ``amd_codes`` tables.
They live outside ``ui/`` so widgets stay free of SQLAlchemy; ``ms_table`` imports lazily,
so ``table_config`` loads no Qt (ms_components > 0.9.0).
"""
from __future__ import annotations

from functools import partial
from typing import Any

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

from amdockvs.core.constants import (
    TABLE_BINDING_SITES,
    TABLE_CODES,
    TABLE_DOCKING_RESULTS,
    TABLE_DOCKING_RUNS,
    TABLE_MOLECULES,
    TABLE_SCREENING_TARGETS,
)
from amdockvs.core.vocab import TargetState
from amdockvs.models import DockingResultRecord, MoleculeRecord
from amdockvs.models.codes import code_id, code_name_sql
from amdockvs.project.strata_query import StrataExpr, strata_query_rows


def fmt_float(value: float | None) -> str:
    return "-" if value is None else f"{value:.2f}"


_REDOCKING_CODE = code_id("run_kind", "redocking")
_STOPPED = (TargetState.FAILED, TargetState.CANCELED)
_STOPPED_SQL = ", ".join(f"'{s}'" for s in _STOPPED)


def _sql_quote(value: str) -> str:
    return "'" + str(value or "").replace("'", "''") + "'"


def _run_field(name: str) -> StrataExpr:
    """A column of the row's docking run (``amd_docking_runs``)."""
    return StrataExpr(
        f"(SELECT dr.{name} FROM {TABLE_DOCKING_RUNS} dr WHERE dr.id = main.docking_run_id LIMIT 1)",
        tables=(TABLE_DOCKING_RUNS,),
    )


def _run_kind() -> StrataExpr:
    return StrataExpr(
        f"(SELECT {code_name_sql('dr.run_kind')} FROM {TABLE_DOCKING_RUNS} dr "
        "WHERE dr.id = main.docking_run_id LIMIT 1)",
        tables=(TABLE_DOCKING_RUNS, TABLE_CODES),
    )


def _molecule_name(col: str) -> StrataExpr:
    """The molecule's name, or `#id` when it was imported without one (a SMILES file with no titles)."""
    return StrataExpr(
        f"COALESCE((SELECT NULLIF(m.name, '') FROM {TABLE_MOLECULES} m WHERE m.id = main.{col} LIMIT 1), "
        f"'#' || CAST(main.{col} AS VARCHAR))",
        tables=(TABLE_MOLECULES,),
    )


def _site_name() -> StrataExpr:
    """The site the pose was docked into: a receptor may be docked in several at once."""
    return StrataExpr(
        f"(SELECT COALESCE(NULLIF(bs.name, ''), 'BS ' || CAST(bs.id AS VARCHAR)) "
        f"FROM {TABLE_BINDING_SITES} bs WHERE bs.id = main.binding_site_id LIMIT 1)",
        tables=(TABLE_BINDING_SITES,),
    )


def _receptor_result_count(*, completed: bool = False) -> StrataExpr:
    extra = " AND r.score IS NOT NULL" if completed else ""
    return StrataExpr(
        f"(SELECT COUNT(DISTINCT r.ligand_molecule_id) "
        f"FROM {TABLE_DOCKING_RESULTS} r "
        f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = r.docking_run_id "
        f"WHERE r.receptor_molecule_id = main.id AND dr.run_kind != {_REDOCKING_CODE}{extra})",
        tables=(TABLE_DOCKING_RESULTS, TABLE_DOCKING_RUNS),
    )


_RECEPTOR_DOCKED = _receptor_result_count()
_RECEPTOR_DONE = _receptor_result_count(completed=True)
_RECEPTOR_HAS_RESULTS_SQL = (
    f"EXISTS (SELECT 1 FROM {TABLE_DOCKING_RESULTS} r "
    f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = r.docking_run_id "
    f"WHERE r.receptor_molecule_id = main.id AND dr.run_kind != {_REDOCKING_CODE})"
)
_RECEPTOR_SCHEDULED_SQL = (
    f"EXISTS (SELECT 1 FROM {TABLE_SCREENING_TARGETS} st "
    "WHERE st.receptor_entity_id = main.id)"
)


def _docked_of_sql(protocol_hash: str) -> str:
    """Distinct ligands with a result for this receptor from any run of this program."""
    return (
        f"(SELECT COUNT(DISTINCT r.ligand_molecule_id) "
        f"FROM {TABLE_DOCKING_RESULTS} r "
        f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = r.docking_run_id "
        f"WHERE r.receptor_molecule_id = main.id "
        f"AND dr.protocol_hash = {_sql_quote(protocol_hash)} "
        f"AND dr.run_kind != {_REDOCKING_CODE})"
    )


def _latest_plans_where(protocol_hash: str, *, target_alias: str = "t", run_alias: str = "dr") -> str:
    """Predicate selecting the latest screening target row per protocol for ``main.id``."""
    proto_filter = (
        f" AND {run_alias}.protocol_hash = {_sql_quote(protocol_hash)}"
        if protocol_hash else ""
    )
    proto_filter_inner = (
        f" AND dr2.protocol_hash = {_sql_quote(protocol_hash)}"
        if protocol_hash else ""
    )
    return (
        f"{target_alias}.receptor_entity_id = main.id "
        f"AND {run_alias}.run_kind != {_REDOCKING_CODE}{proto_filter} "
        f"AND {target_alias}.docking_run_id = ("
        f"SELECT MAX(t2.docking_run_id) FROM {TABLE_SCREENING_TARGETS} t2 "
        f"JOIN {TABLE_DOCKING_RUNS} dr2 ON dr2.id = t2.docking_run_id "
        f"WHERE t2.receptor_entity_id = main.id "
        f"AND dr2.run_kind != {_REDOCKING_CODE} "
        f"AND dr2.protocol_hash = {run_alias}.protocol_hash{proto_filter_inner})"
    )


def _plan_docked_sql(target_alias: str = "t", run_alias: str = "dr") -> str:
    """Of the ligands this run selected, how many are docked."""
    own = (
        f"(SELECT COUNT(DISTINCT r.ligand_molecule_id) FROM {TABLE_DOCKING_RESULTS} r "
        f"WHERE r.receptor_molecule_id = {target_alias}.receptor_entity_id "
        f"AND r.docking_run_id = {run_alias}.id)"
    )
    return f"({target_alias}.ligands_done + {own})"


def _over_plans_sql(protocol_hash: str, value_sql: str, *, aggregate: str = "SUM") -> str:
    where = _latest_plans_where(protocol_hash, target_alias="t", run_alias="dr")
    return (
        f"(SELECT {aggregate}({value_sql}) "
        f"FROM {TABLE_SCREENING_TARGETS} t "
        f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = t.docking_run_id "
        f"WHERE {where})"
    )


def _plan_state(protocol_hash: str) -> StrataExpr:
    """The latest plan's state; over several programs a stopped one wins, so the bar is red."""
    where = _latest_plans_where(protocol_hash, target_alias="t", run_alias="dr")
    return StrataExpr(
        f"(SELECT t.state FROM {TABLE_SCREENING_TARGETS} t "
        f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = t.docking_run_id "
        f"WHERE {where} "
        f"ORDER BY (t.state IN ({_STOPPED_SQL})) DESC, t.docking_run_id DESC LIMIT 1)",
        tables=(TABLE_SCREENING_TARGETS, TABLE_DOCKING_RUNS),
    )


def receptor_progress_columns(protocol_hash: str = "") -> dict[str, StrataExpr]:
    """The receptor pane's Ligands/Docked/state of one program, or summed over every program."""
    proto_clause = (
        f" AND dr.protocol_hash = {_sql_quote(protocol_hash)}"
        if protocol_hash else ""
    )
    expected_sql = (
        f"(SELECT COUNT(DISTINCT r.ligand_molecule_id) "
        f"FROM {TABLE_DOCKING_RESULTS} r "
        f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = r.docking_run_id "
        f"WHERE dr.run_kind != {_REDOCKING_CODE}{proto_clause})"
    )
    results_sql = _docked_of_sql(protocol_hash) if protocol_hash else _RECEPTOR_DOCKED.sql
    all_tables = (TABLE_SCREENING_TARGETS, TABLE_DOCKING_RUNS, TABLE_DOCKING_RESULTS)

    columns: dict[str, StrataExpr] = {
        "ligands": StrataExpr(
            f"COALESCE({_over_plans_sql(protocol_hash, 't.ligands_total')}, {expected_sql})",
            tables=all_tables,
        ),
        "progress": StrataExpr(
            f"COALESCE({_over_plans_sql(protocol_hash, _plan_docked_sql('t', 'dr'))}, {results_sql})",
            tables=all_tables,
        ),
        "run_state": _plan_state(protocol_hash),
        "per_program": StrataExpr("CAST(NULL AS VARCHAR)"),
    }
    if not protocol_hash:
        line_sql = (
            f"COALESCE(dr.protocol_label, '') || '\t' || "
            f"CAST(({_plan_docked_sql('t', 'dr')}) AS VARCHAR) || '\t' || "
            "CAST(t.ligands_total AS VARCHAR)"
        )
        where = _latest_plans_where("", target_alias="t", run_alias="dr")
        columns["per_program"] = StrataExpr(
            f"(SELECT STRING_AGG({line_sql}, '\n') "
            f"FROM {TABLE_SCREENING_TARGETS} t "
            f"JOIN {TABLE_DOCKING_RUNS} dr ON dr.id = t.docking_run_id "
            f"WHERE {where})",
            tables=all_tables,
        )
    return columns


def receptor_progress(project_db, receptor_ids=(), protocol_hash: str = "") -> dict[int, dict[str, Any]]:
    """The same Ligands/Docked/state cells, to patch a live table in place: of these receptors,
    or of every receptor a run planned (how a newly planned one is noticed)."""
    columns = receptor_progress_columns(protocol_hash)
    ids = [int(value) for value in receptor_ids if int(value) > 0]
    if receptor_ids and not ids:
        return {}
    select_parts = ["main.id AS id"] + [f"({expr.sql}) AS \"{name}\"" for name, expr in columns.items()]
    params: list[Any] = []
    if ids:
        ph = ", ".join("?" for _ in ids)
        where_sql = f"main.id IN ({ph})"
        params.extend(ids)
    else:
        where_sql = _RECEPTOR_SCHEDULED_SQL
    sql = f"SELECT {', '.join(select_parts)} FROM {TABLE_MOLECULES} AS main WHERE {where_sql}"
    tables = (TABLE_MOLECULES, TABLE_SCREENING_TARGETS, TABLE_DOCKING_RUNS, TABLE_DOCKING_RESULTS)
    rows = strata_query_rows(project_db, sql, params, tables=tables)
    return {
        int(row["id"]): {name: row.get(name) for name in columns}
        for row in rows
        if row.get("id") is not None
    }


def _pose_count_expr() -> StrataExpr:
    return StrataExpr(
        f"(SELECT COUNT(*) FROM {TABLE_DOCKING_RESULTS} p "
        "WHERE p.receptor_molecule_id = main.receptor_molecule_id "
        "AND p.ligand_molecule_id = main.ligand_molecule_id "
        "AND p.docking_run_id = main.docking_run_id)",
        tables=(TABLE_DOCKING_RESULTS,),
    )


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
    in_play_expr = StrataExpr(
        f"({_RECEPTOR_HAS_RESULTS_SQL} OR {_RECEPTOR_SCHEDULED_SQL})",
        tables=(TABLE_DOCKING_RESULTS, TABLE_DOCKING_RUNS, TABLE_SCREENING_TARGETS),
    )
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
                      align=AlignHint.RIGHT, expr=_RECEPTOR_DONE, width=65, sortable=False),
            # A receptor a run scheduled belongs here from the moment it is scheduled: in a
            # campaign its results land at the end, and until then it would be invisible.
            ColumnDef("in_play", visible=False, expr=in_play_expr),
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
                      align=AlignHint.RIGHT, expr=StrataExpr("main.lle"), formatter=fmt_float,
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
                      expr=StrataExpr("COALESCE(main.score, 1.0e100)")),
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


def _offtarget_score(receptor_id: int, pose_rank: int, protocol_hash: str) -> StrataExpr:
    """The score of this row's ligand on another receptor: that receptor's pose ``pose_rank``
    from a run of the same protocol."""
    return StrataExpr(
        f"(SELECT MIN(other.score) FROM {TABLE_DOCKING_RESULTS} other "
        f"JOIN {TABLE_DOCKING_RUNS} run ON run.id = other.docking_run_id "
        f"WHERE other.receptor_molecule_id = ? "
        f"AND other.ligand_molecule_id = main.ligand_molecule_id "
        f"AND other.pose_rank = ? "
        f"AND run.protocol_hash = ? "
        f"AND run.run_kind != {_REDOCKING_CODE})",
        params=(int(receptor_id), int(pose_rank), str(protocol_hash)),
        tables=(TABLE_DOCKING_RESULTS, TABLE_DOCKING_RUNS),
    )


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
        StrataExpr("main.score")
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
        off_ids = [int(rid) for rid, _ in off_targets]
        ph = ", ".join("?" for _ in off_ids)
        docked_elsewhere = StrataExpr(
            f"SELECT other.ligand_molecule_id FROM {TABLE_DOCKING_RESULTS} other "
            f"JOIN {TABLE_DOCKING_RUNS} run ON run.id = other.docking_run_id "
            f"WHERE other.receptor_molecule_id IN ({ph}) "
            f"AND run.protocol_hash = ? "
            f"AND run.run_kind != {_REDOCKING_CODE}",
            params=(*off_ids, str(protocol_hash)),
            tables=(TABLE_DOCKING_RESULTS, TABLE_DOCKING_RUNS),
        )
        filters.append(FilterSpec("ligand_molecule_id", FilterOperator.IN, docked_elsewhere,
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
            ColumnDef("binding_site", label="Site", expr=_site_name(), sortable=False, width=90),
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
