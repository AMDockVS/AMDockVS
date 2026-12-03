"""Repack: a molecule collection rewritten without its deleted molecules, reads unchanged."""
from ms_flow.core.data import catalog
from ms_flow.core.database.project import ProjectStore
from strata_seed import strata_add, strata_all_molecules, strata_update_molecule

from amdockvs.models import MoleculeRecord
from amdockvs.project.molecule_pages import MoleculePageIndex
from amdockvs.project.strata_store import MOLECULE_COLLECTIONS, StrataMoleculeStore


def _base_rows(db, role):
    version = catalog.active_version_id(db, role)
    return sum(int(row["n_records"]) for row in catalog.files(db, catalog.shard_spec(role=role, generation_id=version)))


def test_repack_drops_deleted_rows_and_keeps_the_rest(tmp_path):
    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(db, *(MoleculeRecord(id=i, name=f"m{i}", is_ligand=True) for i in range(1, 7)))
        store = StrataMoleculeStore(db)
        role = MOLECULE_COLLECTIONS["small_molecule"][0]
        store.delete([2, 4])
        strata_update_molecule(db, 5, excluded=True, name="renamed")
        before = {m.id: (m.name, m.excluded, m.is_ligand) for m in strata_all_molecules(db)}
        assert _base_rows(db, role) == 6

        assert store.repack(min_dead=0.5) == {}  # 2 of 6 dead: under the threshold
        assert store.repack() == {role: 2}

        assert _base_rows(db, role) == 4  # excluded molecule 5 stays: a cut can be undone
        files = list((tmp_path / "data" / "molecules" / "small").rglob("*.arrows"))
        assert len(files) == 1, files  # the old version's container is gone from disk
        assert {m.id: (m.name, m.excluded, m.is_ligand) for m in strata_all_molecules(db)} == before
        assert store.repack() == {}  # nothing dead left in the base rows
        pages = MoleculePageIndex.open(db, {})
        assert pages is not None and pages.total == 4
    finally:
        ProjectStore.clear_cached_stores()
