"""Cuts: exclusions grouped by reason, one undone as a whole."""
from dataclasses import replace
from types import SimpleNamespace

from ms_flow.core.database.project import ProjectStore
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
        MoleculeSetStore(db).create_from_sorted_ids("s", iter([5, 6]), count=2)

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
        set_id = MoleculeSetStore(db).create_from_sorted_ids("s", iter(range(8, 30)), count=22)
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
