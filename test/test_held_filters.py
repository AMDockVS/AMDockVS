"""A table filter answered from the columns held in RAM equals the scan of the containers."""
import numpy as np
import pyarrow as pa
import pytest

from ms_flow.core.database import ProjectStore

from amdockvs.molecules import scope_ids
from amdockvs.project import table_reads
from amdockvs.project.storage import configure_strata_storage
from amdockvs.project.strata_store import ROLE_LIGAND, ROLE_RECEPTOR, StrataMoleculeStore

LIGANDS = ("is_ligand", True)
SHOWN = ("excluded", False)
FILTERS = [
    ((LIGANDS, SHOWN, ("mw__lte", 300.0)), ()),
    ((LIGANDS, ("excluded", True), ("mw__lte", 300.0)), ()),
    ((("mw__gt", 100.0), ("logp__lt", 3.0)), ()),
    ((LIGANDS, SHOWN, ("smiles__contains", "N")), ()),
    ((SHOWN, ("ro5_violations__gte", 1)), ()),
    ((LIGANDS, ("pains_any", True)), ()),
    ((("is_receptor", True), ("mw__gt", 0.0)), ()),
    ((LIGANDS, ("excluded", False), ("usage_class", "screening"), ("name__startswith", "m1")), ()),
]


@pytest.fixture
def db(tmp_path):
    db = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    configure_strata_storage(db)
    yield db
    db.disconnect()


def rows(rng, n, first=None):
    return [{"name": f"m{i}", "smiles": "CCN" if rng.random() < 0.3 else "CCO", "logp": float(rng.normal(3, 2)),
             "hba": int(rng.integers(0, 14)), "hbd": int(rng.integers(0, 8)),
             "mw": None if rng.random() < 0.1 else float(rng.uniform(80, 700)),
             **({} if first is None else {"id": first + i})} for i in range(n)]


def check(db, monkeypatch):
    for filters, drops in FILTERS:
        held = table_reads.native_ids(db_workspace(db), filters, drops, None)
        with monkeypatch.context() as patch:
            patch.setattr(scope_ids, "held_ids", lambda *a, **k: None)
            scan = table_reads.native_ids(db_workspace(db), filters, drops, None)
        assert held is not None and held == scan, filters


def db_workspace(db):
    from types import SimpleNamespace

    return SimpleNamespace(project_db=db)


def test_held_filters_follow_the_project(db, monkeypatch):
    rng = np.random.default_rng(5)
    store = StrataMoleculeStore(db)
    ids = store.append_records(rows(rng, 2000))
    ids = list(ids) if ids is not None else sorted(store.table(columns=["id"])["id"].to_pylist())
    asked = []
    held = scope_ids._columns.ids
    monkeypatch.setattr(scope_ids._columns, "ids", lambda *a, **k: asked.append(a[2]) or held(*a, **k))
    check(db, monkeypatch)
    assert asked  # the held path, not only the scan

    full = []
    from amdockvs.project.molecule_pages import MoleculePageIndex
    batches = MoleculePageIndex.batches
    monkeypatch.setattr(MoleculePageIndex, "batches", lambda self, names: full.append(names) or batches(self, names))
    for step in range(40):  # past `join_after`: the state's shards are joined on the way
        some = rng.choice(ids, 25, replace=False)
        store.update([{"id": int(i), "mw": float(rng.uniform(80, 700)), "logp": float(rng.normal(3, 2)),
                       "pains_matches_json": '["a"]' if rng.random() < 0.5 else "[]"} for i in some])
        if step in (3, 23):
            store.update([{"id": int(i), "excluded": True} for i in some[:9]])
            check(db, monkeypatch)
        if step in (6, 36):
            store.delete([int(i) for i in some[:4]])
            check(db, monkeypatch)
        if step == 17:
            store.set_roles({int(i): ROLE_RECEPTOR for i in some[:5]})
            check(db, monkeypatch)
        if step == 25:
            store.append_records(rows(rng, 300))
            check(db, monkeypatch)
    check(db, monkeypatch)
    assert not full, full  # every write was followed without a full read
    store.state.repack()
    check(db, monkeypatch)
    assert full  # moved rows cannot be told from written ones: read again


def test_few_rows_of_columns_not_held_are_scanned(db):
    from amdockvs.core.vocab import MoleculeType

    rng = np.random.default_rng(6)
    store = StrataMoleculeStore(db)
    store.append(rows(rng, 600), molecule_type=MoleculeType.SMALL_MOLECULE, role_mask=ROLE_LIGAND)
    store.append(rows(rng, 5), molecule_type=MoleculeType.PROTEIN, role_mask=ROLE_RECEPTOR)
    key = str(store.db.db_path)
    table_reads.native_ids(db_workspace(db), (("is_receptor", True), ("mw__gt", 0.0)), (), None)
    assert not scope_ids._columns.holds(key, ("mw",))
    table_reads.native_ids(db_workspace(db), (("is_ligand", True), ("mw__gt", 0.0)), (), None)
    assert scope_ids._columns.holds(key, ("mw",))


def test_the_pains_flag_of_one_row_is_the_one_of_the_column():
    from amdockvs.project.strata_store import _pains_any, pains_any_column

    texts = [None, "", "  ", "null", "[]", " [] ", "[ ]", '["quinone_A(370)"]', ' ["a", "b"]\n', "{}"]
    assert [_pains_any(text) for text in texts] == pains_any_column(pa.array(texts, pa.string())).to_pylist()
