"""Cuts: exclusions grouped by reason, one undone as a whole."""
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
