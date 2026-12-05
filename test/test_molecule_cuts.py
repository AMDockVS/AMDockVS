"""Cuts: exclusions grouped by reason, one undone as a whole."""
from dataclasses import replace
from types import SimpleNamespace

from ms_flow.core.database.project import ProjectStore
from ms_flow.strata import IdSet
from strata_seed import strata_add

from amdockvs.chemistry.filtering import SmallMoleculeFilterCriteria, SmallMoleculeFilterRule
from amdockvs.models import MoleculeRecord
from amdockvs.molecules.api import MoleculeAPI
from amdockvs.molecules.filtering import cut_ids
from amdockvs.ui.tools.molecules.filter import FILTER_REASON_PREFIX, _cut_reason


def test_cuts_are_counted_by_reason_and_undone_one_at_a_time(tmp_path):
    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(db, *(MoleculeRecord(id=i, name=f"m{i}", is_ligand=True) for i in range(1, 7)))
        api = MoleculeAPI(SimpleNamespace(workspace=SimpleNamespace(project_db=db), _require_active_project=lambda: None))
        assert api.cuts() == []
        api.set_excluded_state([1, 2, 3], excluded=True, reason="filter A")
        api.set_excluded_state([4], excluded=True, reason="diversity: non-representative")
        assert api.cuts() == [("filter A", 3), ("diversity: non-representative", 1)]

        assert sorted(cut_ids(db, "filter A")) == [1, 2, 3]  # what the job re-includes
        assert cut_ids(db, "diversity: non-representative") == [4]
    finally:
        ProjectStore.clear_cached_stores()


def test_each_filter_apply_writes_its_own_reason():
    criteria = SmallMoleculeFilterCriteria(rules=(SmallMoleculeFilterRule(field="mw", operator="lte", value=500),))
    reason = _cut_reason("enrich", criteria)
    assert reason.startswith(f"{FILTER_REASON_PREFIX}:enrich ")  # Recover still finds it by prefix
    assert reason.endswith("(mw <= 500)")


def test_cuts_and_sets_are_bitsets_the_reads_derive(tmp_path):
    from amdockvs.project import molecule_marks
    from amdockvs.project.molecule_pages import MoleculePageIndex
    from amdockvs.project.strata_store import MoleculeSetStore, StrataMoleculeStore

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(db, *(MoleculeRecord(id=i, name=f"m{i}", is_ligand=True) for i in range(1, 11)))
        molecule_marks.exclude(db, [2, 3, 4], "old")
        StrataMoleculeStore(db).update([{"id": 4, "excluded": True, "exclusion_reason": "new"}])
        MoleculeSetStore(db).create_filter_set("s", IdSet.from_ids([5, 6]))

        rows = {r["id"]: r for r in StrataMoleculeStore(db).iter_molecules(
            include_excluded=True, columns=("id", "excluded", "exclusion_reason", "in_set"))}
        assert [rows[i]["exclusion_reason"] for i in (2, 4, 5)] == ["old", "new", ""]  # newest cut wins
        assert [i for i, r in rows.items() if r["in_set"]] == [5, 6]
        assert MoleculePageIndex.open(db, {"excluded": False}).total == 7
        assert MoleculePageIndex.open(db, {"excluded": True}).total == 3
        assert molecule_marks.cut_counts(db) == [("old", 2), ("new", 1)]

        shard = {"meta": '{"first_id": 2, "last_id": 4}', "n_records": 3, "n_dropped": 0}
        marks = molecule_marks.Marks(db, ("excluded",))
        assert marks.hides(shard) and not marks.hides({**shard, "n_records": 4})  # a read skips it whole

        assert molecule_marks.undo(db, "old") == 2
        assert molecule_marks.excluded(db).ids().tolist() == [4]
        assert molecule_marks.cut_counts(db) == [("new", 1)]
    finally:
        ProjectStore.clear_cached_stores()


def test_scope_counts_from_bitsets_match_sql(tmp_path):
    from amdockvs.molecules import scope_ids
    from amdockvs.molecules.api import _molecule_spec
    from amdockvs.molecules.scopes import MoleculeScope
    from amdockvs.project import molecule_marks
    from amdockvs.project.strata_query import strata_count, strata_ids
    from amdockvs.project.strata_store import MoleculeSetStore, StrataMoleculeStore

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(db, *(MoleculeRecord(id=i, name=f"m{i}", is_ligand=i % 4 != 0, is_receptor=i % 4 == 0,
                                        has_3d=i % 3 == 0, mw=100.0 * i) for i in range(1, 41)))
        molecule_marks.exclude(db, range(5, 12), "cut")
        StrataMoleculeStore(db).update([{"id": 20, "usage_class": "cofactor"}])
        set_id = MoleculeSetStore(db).create_filter_set("s", IdSet.from_ids(range(8, 30)))
        scopes = [
            MoleculeScope(),
            MoleculeScope(filters={"is_ligand": True, "excluded": False}),
            MoleculeScope(filters={"is_receptor": True}),
            MoleculeScope(filters={"excluded": True, "has_3d": True}),
            MoleculeScope(filters={"in_set": False, "mw__gte": 1500}),
            MoleculeScope(filters={"usage_class": "cofactor"}),
            MoleculeScope(filters={"id__in": [1, 2, 3, 6, 39]}, source_set_id=None),
            MoleculeScope(filters={"excluded": False, "name__startswith": "m1"}, source_set_id=set_id),
            MoleculeScope(filters={"is_ligand": True}, limit=5),
        ]
        for scope in scopes:
            spec = _molecule_spec(scope)
            assert scope_ids.count(db, spec) == strata_count(db, spec), scope
            assert scope_ids.spec_ids(db, spec).ids().tolist() == sorted(strata_ids(db, replace(spec, limit=None))), scope
    finally:
        ProjectStore.clear_cached_stores()


def test_relation_subqueries_read_as_bitsets_match_duckdb(tmp_path, monkeypatch):
    from ms_flow.query import QuerySpec

    from amdockvs.docking.repository import docked_ligands_spec
    from amdockvs.models import BindingSite, DockingResultRecord, DockingRun, LigandActivity, LigandPrep
    from amdockvs.models.docking import defined_box_filters
    from amdockvs.molecules import scope_ids
    from amdockvs.project.sets import prepared_molecules_spec
    from amdockvs.project.strata_query import strata_query_table

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(db, *(MoleculeRecord(id=i, name=f"m{i}", is_ligand=i > 1, is_receptor=i == 1) for i in range(1, 21)))
        strata_add(db, LigandActivity(molecule_id=3, value=1.0), LigandActivity(molecule_id=4, value=2.0))
        box = dict(center_x=0, center_y=0, center_z=0, size_x=20, size_y=20, size_z=20)
        strata_add(db, BindingSite(molecule_id=1, name="ok", is_active=True, **box),
                   BindingSite(molecule_id=5, name="flat", is_active=True, **{**box, "size_z": 0}),
                   BindingSite(molecule_id=6, name="off", is_active=False, **box))
        strata_add(db, LigandPrep(molecule_id=7, family="vina", payload_id=11),
                   LigandPrep(molecule_id=8, family="vina", error="boom"),
                   LigandPrep(molecule_id=9, family="ad4", payload_id=12))
        strata_add(db, *(DockingRun(id=i, run_id=f"r{i}", engine=e) for i, e in ((1, "vina"), (2, "gnina"), (3, "vina"))))
        strata_add(db, *(DockingResultRecord(receptor_molecule_id=1, ligand_molecule_id=lig, docking_run_id=run,
                                             input_key=key, pose_rank=1)
                         for lig, run, key in ((10, 1, "a"), (11, 2, "a"), (12, 3, "b"), (13, 1, ""))))
        specs = [
            QuerySpec(table="amd_ligand_activities", fields=("molecule_id",)),
            QuerySpec(table="amd_binding_sites", fields=("molecule_id",), filters={"is_active": True, **defined_box_filters()}),
            prepared_molecules_spec(role_type="ligand", engine="vina"),
            prepared_molecules_spec(role_type="ligand", engine="vina", is_ready=False),
            docked_ligands_spec(receptor_id=1, engine="vina"),
            docked_ligands_spec(receptor_id=1, engine="vina", except_run=1),
            docked_ligands_spec(receptor_id=1, engine="vina", input_keys=["a"]),
            QuerySpec(table="amd_docking_results", fields=("ligand_molecule_id",),
                      filters={"docking_run_id__not_in_subquery": QuerySpec(table="amd_docking_runs", fields=("id",),
                                                                             filters={"engine": "gnina"})}),
        ]
        for spec in specs:
            sql, params = spec.compile()
            expected = sorted(strata_query_table(db, sql, params).column(0).drop_null().to_pylist())
            assert sorted(scope_ids.relation_values(db, spec).drop_null().to_pylist()) == expected, spec
        assert sorted(scope_ids.relation_values(db, specs[4]).to_pylist()) == [10, 12, 13]
        # A JOIN reads only the molecules the other table references, with the same rows.
        from amdockvs.project import strata_query

        join = "SELECT a.molecule_id, m.name FROM amd_ligand_activities a LEFT JOIN amd_molecules m ON m.id = a.molecule_id"
        reached = []
        real = strata_query._joined_molecule_ids
        monkeypatch.setattr(strata_query, "_joined_molecule_ids",
                            lambda sql, loaded: reached.append(real(sql, loaded)) or reached[-1])
        assert sorted(tuple(r.values()) for r in strata_query.strata_query_rows(db, join)) == [(3, "m3"), (4, "m4")]
        assert reached == [{3, 4}]
        assert real("SELECT id FROM amd_molecules m JOIN amd_ligand_activities a ON a.molecule_id = m.id", [object()]) is None
    finally:
        ProjectStore.clear_cached_stores()
