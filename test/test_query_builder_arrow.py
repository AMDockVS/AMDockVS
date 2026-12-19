"""The table builder over Arrow (table expressions): filters, order, paging and scopes as SQL would."""
import pytest
from ms_components.ms_table.table_config import ColumnDef, FilterOperator, FilterSpec, SortSpec, TableConfig
from ms_flow.core.database import ProjectStore
from ms_flow.table import col, concat, lookup
from strata_seed import strata_add

from amdockvs.models import MoleculeRecord
from amdockvs.project.strata_query import StrataScope
from amdockvs.ui.catalog.strata_query_builder import StrataQueryBuilder

# Each case with what it keeps, in plain Python (the oracle).
CASES = [
    dict(filters=[], sorts=[], keep=lambda m: True),
    dict(filters=[FilterSpec("mw", FilterOperator.GT, 300.0)], sorts=[SortSpec("mw", descending=True)],
         keep=lambda m: m.mw > 300),
    dict(filters=[FilterSpec("logp", FilterOperator.NOT_NULL, None)], sorts=[SortSpec("logp")],
         keep=lambda m: m.logp is not None),
    dict(filters=[FilterSpec("name", FilterOperator.ILIKE, "%M1%")], sorts=[SortSpec("name")],
         keep=lambda m: "m1" in m.name),
    dict(filters=[FilterSpec("id", FilterOperator.IN, [2, 5, 9, 40])], sorts=[SortSpec("logp", descending=True)],
         keep=lambda m: m.id in {2, 5, 9, 40}),
    dict(filters=[FilterSpec("id", FilterOperator.NOT_IN, [1, 2, 3])], sorts=[SortSpec("logp")], search="m1",
         keep=lambda m: m.id not in {1, 2, 3} and ("m1" in m.name or "m1" in str(m.mw))),
    dict(filters=[], sorts=[SortSpec("logp")], scope=StrataScope.from_ids(range(3, 30, 2)),
         keep=lambda m: m.id in range(3, 30, 2)),
]


def _expected(mols, case):
    """SQL order: nulls first ascending, last descending; ties by id."""
    def key(m):
        parts = []
        for sort in case["sorts"]:
            v = getattr(m, sort.field)
            parts += [v is None, None if v is None else -v] if sort.descending else [v is not None, v]
        return (*parts, m.id)
    return [m.id for m in sorted((m for m in mols if case["keep"](m)), key=key)]


def _ids(rows):
    return [row["__raw__"].id for row in rows]


def _walk(builder):
    """Every page by offset, then every page by cursor."""
    by_offset, page = [], 0
    while True:
        rows, more = builder.fetch_window_at(page)
        by_offset += _ids(rows)
        page += 1
        if not more:
            break
    by_cursor, cursor = [], None
    while True:
        rows, more = builder.fetch_window_after(cursor)
        by_cursor += _ids(rows)
        if not more:
            break
        cursor = builder.cursor_of(rows[-1])
    return builder.count(), builder.all_ids(), by_offset, by_cursor


@pytest.mark.parametrize("case", CASES)
def test_arrow_plan_reads_what_sql_reads(tmp_path, case):
    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        mols = strata_add(db, [MoleculeRecord(name=f"m{i}" if i % 5 else "", mw=100.0 + 37 * (i % 11),
                                              logp=None if i % 4 == 0 else float(i % 7)) for i in range(1, 41)])
        config = TableConfig(model_class=MoleculeRecord, page_size=7,
                             columns=[ColumnDef("name"), ColumnDef("mw"), ColumnDef("logp")])
        builder = StrataQueryBuilder(db, config)
        builder.set_filters(case["filters"]).set_sort(case["sorts"])
        if case.get("search"):
            builder.set_search(case["search"], ["name", "mw"])
        if case.get("scope"):
            builder.set_external_clause("scope", case["scope"])
        expected = _expected(mols, case)
        assert _walk(builder) == (len(expected), expected, expected, expected)
    finally:
        ProjectStore.clear_cached_stores()


def test_expression_columns_filter_sort_and_show(tmp_path):
    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        mols = strata_add(db, [MoleculeRecord(name=name, mw=mw) for name, mw in
                               (("b", 300.0), ("", 120.0), ("a", 250.0))])
        label = concat("#", col("id").as_string())
        config = TableConfig(model_class=MoleculeRecord, page_size=10, columns=[
            ColumnDef("label", expr=label),
            ColumnDef("same_name", expr=lookup(col("id"), "amd_molecules", "id", "name")),
            ColumnDef("heavy", expr=col("mw") * 2),
        ])
        builder = StrataQueryBuilder(db, config).set_sort([SortSpec("heavy", descending=True)])
        builder.set_filters([FilterSpec("heavy", FilterOperator.GT, 400.0)])
        rows, more = builder.fetch_window_at(0)
        assert not more and builder.count() == 2
        assert [(r["label"], r["same_name"], r["heavy"]) for r in rows] == [
            (f"#{mols[0].id}", "b", 600.0), (f"#{mols[2].id}", "a", 500.0)]
    finally:
        ProjectStore.clear_cached_stores()


def _rows(db, config, filters=None):
    builder = StrataQueryBuilder(db, config)
    if filters is not None:
        builder.set_filters(filters)
    rows, more = builder.fetch_window_at(0)
    assert not more and builder.count() == len(rows)
    return rows


def test_docking_result_tables(tmp_path):
    from amdockvs.docking.results import tables
    from amdockvs.models import BindingSite, DockingResult, DockingRun
    from amdockvs.screening.campaign import plan_targets

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        r1, r2, _r3 = strata_add(db, [MoleculeRecord(name=f"r{i}", is_receptor=True) for i in (1, 2, 3)])
        l4, l5, l6 = strata_add(db, [MoleculeRecord(name=n, is_ligand=True) for n in ("l4", "", "l6")])
        unnamed, pocket = strata_add(db, BindingSite(molecule_id=r1.id), BindingSite(molecule_id=r1.id, name="pocket"))
        vina, redock, gnina = strata_add(
            db,
            DockingRun(run_id="a", engine="vina", protocol_hash="h", protocol_label="Vina"),
            DockingRun(run_id="b", engine="vina", run_kind="redocking", protocol_hash="h"),
            DockingRun(run_id="c", engine="gnina", protocol_hash="x", protocol_label="Gnina"),
        )

        def pose(receptor, ligand, run, score, rank=1, site=None):
            return DockingResult(receptor_molecule_id=receptor.id, ligand_molecule_id=ligand.id,
                                 docking_run_id=run.id, score=score, pose_rank=rank, binding_site_id=site)

        strata_add(db, pose(r1, l4, vina, -9.0, site=unnamed.id), pose(r1, l4, vina, -8.0, 2, pocket.id),
                   pose(r1, l5, vina, -7.0), pose(r1, l6, vina, None), pose(r1, l4, redock, -12.0),
                   pose(r2, l4, vina, -6.0), pose(r2, l5, vina, -8.0), pose(r1, l6, gnina, None))
        plan_targets(db, docking_run_id=vina.id, receptors=[{"receptor_id": r2.id, "ligands_done": 0}],
                     ligands_total=3, engine="vina")

        def receptors(protocol_hash):
            rows = _rows(db, tables.results_receptor_config(protocol_hash))
            return {r["name"]: (r["ligands"], r["progress"], r["scored"], r["per_program"]) for r in rows}

        # r3 has neither results nor a plan; r1 has no plan, so every docked ligand is its total.
        assert receptors("") == {"r1": (3, 3, 2, None), "r2": (3, 2, 2, "Vina\t2\t3")}
        assert receptors("x") == {"r1": (1, 1, 2, None), "r2": (1, 0, 2, None)}

        rows = _rows(db, tables.results_ligand_config(), [
            FilterSpec("receptor_molecule_id", FilterOperator.EQ, r1.id),
            FilterSpec("pose_rank", FilterOperator.EQ, 1),
            FilterSpec("run_kind", FilterOperator.NEQ, "redocking")])
        assert [(r["ligand_name"], r["score"], r["pose_count"], r["protocol_label"]) for r in rows] == [
            ("l4", "-9.00", 2, "Vina"), (f"#{l5.id}", "-7.00", 1, "Vina"), ("l6", None, 1, "Vina"),
            ("l6", None, 1, "Gnina")]

        rows = _rows(db, tables.results_pose_config(), [
            FilterSpec("receptor_molecule_id", FilterOperator.EQ, r1.id),
            FilterSpec("ligand_molecule_id", FilterOperator.EQ, l4.id),
            FilterSpec("run_kind", FilterOperator.NEQ, "redocking")])
        assert [(r["pose_rank"], r["binding_site"]) for r in rows] == [(1, f"BS {unnamed.id}"), (2, "pocket")]

        config = tables.offtarget_config(target=(r1.id, "r1"), off_targets=[(r2.id, "r2")], ranks={},
                                         protocol_hash="h")
        rows = _rows(db, config)
        assert [(r["ligand_name"], r["target_score"], r[f"ddg_{r2.id}"]) for r in rows] == [
            ("l4", -9.0, 3.0), (f"#{l5.id}", -7.0, -1.0)]
    finally:
        ProjectStore.clear_cached_stores()


def test_result_aggregates_fold_appends(tmp_path, monkeypatch):
    """A write that only appends results is folded into the kept partials, the results table is
    not read again, and the aggregates match a build from scratch."""
    from amdockvs.docking.results import tables
    from amdockvs.models import DockingResult, DockingRun
    from amdockvs.project.strata_store import DockingResultStore

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        r1, r2 = strata_add(db, [MoleculeRecord(name=f"r{i}", is_receptor=True) for i in (1, 2)])
        l4, l5, l6 = strata_add(db, [MoleculeRecord(name=n, is_ligand=True) for n in ("l4", "l5", "l6")])
        vina = strata_add(db, DockingRun(run_id="a", engine="vina", protocol_hash="h"))

        def pose(receptor, ligand, score, rank=1):
            return DockingResult(receptor_molecule_id=receptor.id, ligand_molecule_id=ligand.id,
                                 docking_run_id=vina.id, score=score, pose_rank=rank)

        def aggregates():
            return [t.sort_by(t.column_names[0]).to_pylist() for t in (
                tables.receptor_progress_table(db), tables.pose_counts_table(db),
                tables.offtarget_scores_table(db, str(r2.id), "1", ""), tables.docked_on_table(db, "", str(r2.id)))]

        strata_add(db, pose(r1, l4, -9.0), pose(r2, l4, None))
        aggregates()
        # A new pair and a second pose of a known one.
        strata_add(db, pose(r2, l5, -7.0), pose(r1, l4, -8.0, 2))
        rows = type(DockingResultStore(db).rows)
        scan = rows.scan
        monkeypatch.setattr(rows, "scan", lambda *a, **k: pytest.fail("the whole table was read again"))
        folded = aggregates()
        monkeypatch.setattr(rows, "scan", scan)
        tables._FOLDS.clear()
        assert folded == aggregates()
        assert folded[1] == [{"key": f"{r1.id}:{l4.id}:{vina.id}", "poses": 2},
                             {"key": f"{r2.id}:{l4.id}:{vina.id}", "poses": 1},
                             {"key": f"{r2.id}:{l5.id}:{vina.id}", "poses": 1}]
        # l4 on r1 again in a second run: Docked counts distinct ligands, not one per run.
        # l4 on r2 scored nothing but failed with nothing either, so it is docked; l6 failed.
        rerun = strata_add(db, DockingRun(run_id="b", engine="vina", protocol_hash="h"))
        strata_add(db, DockingResult(receptor_molecule_id=r1.id, ligand_molecule_id=l4.id,
                                     docking_run_id=rerun.id, score=-9.5, pose_rank=1),
                   DockingResult(receptor_molecule_id=r2.id, ligand_molecule_id=l6.id,
                                 docking_run_id=vina.id, pose_rank=1, error="the engine crashed"))
        progress = tables.receptor_progress_table(db).to_pylist()
        assert {r["id"]: (r["progress"], r["scored"]) for r in progress} == {r1.id: (1, 1), r2.id: (2, 1)}
    finally:
        ProjectStore.clear_cached_stores()


def test_scopes_that_look_tables_up(tmp_path):
    """A set scope and the no-box clause read their tables where the page is read."""
    from amdockvs.docking.repository import unboxed_expr
    from amdockvs.models import BindingSite
    from amdockvs.molecules.filtering import scope_expr
    from amdockvs.molecules.scopes import MoleculeScope
    from amdockvs.project.sets import create_snapshot_set

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        mols = strata_add(db, [MoleculeRecord(name=f"m{i}") for i in range(6)])
        ref = create_snapshot_set(db, entity_kind="molecule", name="s", entity_ids=[mols[1].id, mols[4].id])
        strata_add(db, BindingSite(molecule_id=mols[2].id, is_active=True, center_x=0, center_y=0, center_z=0,
                                   size_x=20, size_y=20, size_z=20),
                   BindingSite(molecule_id=mols[3].id, is_active=False, center_x=0, center_y=0, center_z=0,
                               size_x=20, size_y=20, size_z=20))
        config = TableConfig(model_class=MoleculeRecord, page_size=10, columns=[ColumnDef("name")])

        def names(expr):
            builder = StrataQueryBuilder(db, config).set_external_clause("x", StrataScope(expr))
            return [r["name"] for r in builder.fetch_window_at(0)[0]]

        assert names(scope_expr(MoleculeScope(source_set_id=ref.id), set_lookup=True)) == ["m1", "m4"]
        assert names(unboxed_expr()) == ["m0", "m1", "m3", "m4", "m5"]
    finally:
        ProjectStore.clear_cached_stores()


def test_a_write_shows_in_the_next_page_and_count(tmp_path, monkeypatch):
    """The ids of a view are kept between its pages, and only until the project is written."""
    from amdockvs.core.constants import TABLE_DOCKING_RESULTS
    from amdockvs.models import DockingResult
    from amdockvs.project import strata_query
    from amdockvs.project.strata_store import DockingResultStore

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        mols = strata_add(db, [MoleculeRecord(name=f"m{9 - i}", is_ligand=True) for i in range(6)])

        def pose(i):
            return DockingResult(receptor_molecule_id=1, ligand_molecule_id=mols[i].id, docking_run_id=1,
                                 score=-float(i), pose_rank=1)

        rows = strata_add(db, [pose(i) for i in range(5)])
        name = lookup(col("ligand_molecule_id"), "amd_molecules", "id", "name")
        order = ((col("score"), "ascending"),)

        def page(after=None, order=order, **cursor):
            return [r["id"] for r in strata_query.plan_rows(db, TABLE_DOCKING_RESULTS, order=order, limit=2,
                                                            after=after, **cursor)]

        best = [r.id for r in rows[::-1]]
        assert page() == best[:2]
        builds = []
        frame = strata_query._planner.frame
        monkeypatch.setattr(strata_query._planner, "frame", lambda *a, **k: builds.append(a) or frame(*a, **k))
        after = col("score") > -3.0  # the rows after best[1]
        assert page(after, after_id=best[1]) == best[2:4] and not builds
        assert strata_query.plan_count(db, TABLE_DOCKING_RESULTS) == 5

        DockingResultStore(db).delete([best[1]])  # the cursor's row is gone: where it was says where to go on
        assert page(after, after_id=best[1]) == best[2:4]
        assert strata_query.plan_count(db, TABLE_DOCKING_RESULTS) == 4
        new = strata_add(db, pose(5))
        assert page() == [getattr(new[0] if isinstance(new, (list, tuple)) else new, "id"), best[0]]

        by_name = page(order=((name, "ascending"),))
        monkeypatch.setattr(strata_query, "_FEW_MOLECULES", 0)  # names read by a scan, not by id
        ProjectStore.clear_cached_stores()
        assert page(order=((name, "ascending"),)) == by_name
    finally:
        ProjectStore.clear_cached_stores()
