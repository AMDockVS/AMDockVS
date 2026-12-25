"""Descriptors travel as Arrow tables: what is stored is what the rows route stored."""
import pytest
from amdockvs.core.payloads import read_placed
from amdockvs.project.strata_store import FingerprintStore, StrataMoleculeStore
from amdockvs.qsar.jobs import DESCRIPTOR_GRAPH_OUTPUT, DescriptorJobParams, _iter_descriptor_batches
from amdockvs.qsar.tasks import calculate_descriptor_batch
from ms_flow.core.database.project import ProjectStore
from strata_seed import seed_structure

SMILES = ["CCO", "c1ccccc1O", "CC(=O)N", "CCN(CC)CC", "OCC(O)CO"]


@pytest.fixture
def project(tmp_path):
    db = ProjectStore()
    db.connect(str(tmp_path / "project.db"))
    ids = StrataMoleculeStore(db).append_records([
        {"name": f"m{i}", "molecule_type": "small_molecule", "is_ligand": True, "format": "smiles",
         "record": smiles.encode(), "smiles": smiles} for i, smiles in enumerate(SMILES)])
    seed_structure(db, ids[1], "CCCC", "smi", slot="current")  # its own structure wins over the imported one
    yield db, ids
    db.dispose()


def _stored(db, ids):
    names = ["id", "mw", "logp", "hbd", "ring_count", "fraction_csp3"]
    rows = StrataMoleculeStore(db).table(include_excluded=True, columns=names, ids=set(ids)).sort_by("id")
    return rows.select(names).to_pylist()


def test_tables_and_rows_store_the_same(project):
    db, ids = project
    params = DescriptorJobParams(batch_size=2, only_missing=False, compute_fingerprints=True)
    chunks = list(_iter_descriptor_batches(db, params))
    assert all(isinstance(chunk["items"], bytes) for chunk in chunks)
    items = [item for chunk in chunks for item in read_placed(chunk["items"], "structure")]
    assert [item["molecule_id"] for item in items] == sorted(ids)
    assert items[1]["structure"] == b"CCCC"

    results = [calculate_descriptor_batch(chunk) for chunk in chunks]
    assert isinstance(results[0]["molecules"], bytes) and isinstance(results[0]["fingerprints"], bytes)
    StrataMoleculeStore(db).delete([ids[4]])  # deleted while the job ran: left out, not an error
    sink = DESCRIPTOR_GRAPH_OUTPUT({}, {"project_db": db})
    sink.write([{"molecules": results[0]["molecules"], "fingerprints": results[0]["fingerprints"]}])
    sink.write(results[1:2])
    tables = _stored(db, ids[:4])
    bits = FingerprintStore(db).table(molecule_ids=ids[:4]).sort_by("molecule_id")
    assert tables[1]["mw"] == pytest.approx(58.12, abs=0.01) and bits.num_rows == 4

    from amdockvs.chemistry.descriptors import calculate_descriptor_rows
    names = ("mw", "logp", "hbd", "ring_count", "fraction_csp3")
    rows = calculate_descriptor_rows(items[:4], fingerprint={"radius": 2, "nbits": 2048})
    assert tables == [{"id": r["molecule_id"], **{n: r[n] for n in names}} for r in rows]
    assert bits["fp_binary"].to_pylist() == [bytes(r["fp_binary"]) for r in rows]
    sink.write(results[2:])  # only the deleted one
    assert _stored(db, ids[4:]) == []
