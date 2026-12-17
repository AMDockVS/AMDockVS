"""Two jobs writing one molecule collection at once: each appends to its own container (no lock
to meet on), and one per job instead of one per commit."""
import sqlite3

from ms_flow.core.database import ProjectStore

from amdockvs.core.vocab import MoleculeType
from amdockvs.project.storage import configure_strata_storage
from amdockvs.project.strata_store import StrataMoleculeStore


def _containers(db_path, role):
    with sqlite3.connect(db_path) as conn:
        return conn.execute("SELECT count(*), coalesce(sum(n_rows), 0) FROM ms_containers WHERE role = ?",
                            (role,)).fetchone()


def test_each_job_appends_to_its_own_container(tmp_path):
    db = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(db)
        store = StrataMoleculeStore(db)
        receptors, ligands = {}, {}  # two jobs, writing in turns
        for i in range(6):
            store.append_records([{"name": f"rec-{i}", "molecule_type": MoleculeType.PROTEIN},
                                  {"name": f"cofactor-{i}"}], publishers=receptors)
            with db.publish():  # one job's commit while the other's is open (two threads in the app)
                store.append_records([{"name": f"lig-{i}"}], publishers=ligands)

        protein, _, _ = StrataMoleculeStore.collection_info(MoleculeType.PROTEIN)
        small, _, _ = StrataMoleculeStore.collection_info(MoleculeType.SMALL_MOLECULE)
        assert _containers(db.db_path, protein) == (1, 6)
        assert _containers(db.db_path, small) == (2, 12)  # the receptors' cofactors + the ligands
        assert sum(batch.num_rows for batch in store._molecule_batches(include_excluded=True)) == 18
    finally:
        db.disconnect()
