"""The preparation feed chunks lazily and filters out what is already prepared.

Replaces test_molecule_stream.py: MoleculeStream was deleted and its chunking/filtering are now
`itertools.batched` and the built-in `filter`, so what is left to protect is the consumer.
"""
import numpy as np
import pytest
from ms_flow.core.database.project import ProjectStore

from amdockvs.docking.preparation import jobs as preparation_jobs
from amdockvs.docking.preparation.jobs import PreparationJobParams, _iter_preparation_batches


@pytest.fixture
def store(tmp_path):
    return ProjectStore.open_at(tmp_path / "project.db")


def _fake_rows(pulled: list[int], total: int, asked: list[dict]):
    def iter_entity_rows(project_db, **kwargs):
        asked.append(dict(kwargs.get("filters") or {}))
        for i in range(1, total + 1):
            pulled.append(i)
            yield {"id": i, "record": b"CCO\n", "format": "smi"}  # imported inline: no structure container
    return iter_entity_rows


def _batches(monkeypatch, store, *, total, batch_size, force=False, asked=None):
    pulled: list[int] = []
    monkeypatch.setattr(preparation_jobs, "iter_entity_rows",
                        _fake_rows(pulled, total, asked if asked is not None else []))
    chunks = _iter_preparation_batches(
        project_db=store,
        entity_kind="ligand",
        params=PreparationJobParams(batch_size=batch_size, force=force),
    )
    return chunks, pulled


def test_first_chunk_arrives_without_draining_the_library(monkeypatch, store):
    chunks, pulled = _batches(monkeypatch, store, total=1000, batch_size=3)
    first = next(chunks)
    assert [row["id"] for row in first["rows"]] == [1, 2, 3]
    assert len(pulled) <= 256  # read by the window, not by the chunk, and nothing beyond it
    assert {(row["structure"], row["structure_kind"]) for row in first["rows"]} == {(b"CCO\n", "smi")}


def test_batches_are_bounded_by_element_count(monkeypatch, store):
    chunks, _ = _batches(monkeypatch, store, total=7, batch_size=3)
    assert [len(chunk["rows"]) for chunk in chunks] == [3, 3, 1]


def test_an_empty_scope_still_closes_the_job_with_one_chunk(monkeypatch, store):
    chunks, _ = _batches(monkeypatch, store, total=0, batch_size=3)
    assert [chunk["rows"] for chunk in chunks] == [[]]


def test_already_prepared_rows_are_left_out_by_the_query_unless_forced(monkeypatch, store):
    # The scope is narrowed in SQL, not after the fact: that is what makes the counted total and
    # the chunks the feed yields agree, so the job knows how many it has.
    asked: list[dict] = []
    chunks, _ = _batches(monkeypatch, store, total=5, batch_size=2, asked=asked)
    next(chunks)
    assert asked[-1]["prepared_ad4"] is False

    asked.clear()
    chunks, _ = _batches(monkeypatch, store, total=5, batch_size=2, force=True, asked=asked)
    assert [len(chunk["rows"]) for chunk in chunks] == [2, 2, 1]
    assert "prepared_ad4" not in asked[-1]


def test_a_ligand_is_prepared_from_its_bytes_and_a_pdbqt_is_not_copied():
    pytest.importorskip("ms_adtools")
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from amdockvs.docking.preparation.tasks import prepare_entities

    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    rows = [
        {"id": 1, "structure": Chem.MolToMolBlock(mol).encode(), "structure_kind": "sdf"},
        {"id": 2, "structure": b"REMARK\n", "structure_kind": "pdbqt"},
        {"id": 3, "structure": None, "structure_kind": ""},
    ]
    out = prepare_entities({"entity_kind": "ligand", "rows": rows})
    states, data = ({row["id"]: row for row in part.table().to_pylist()} for part in out["ligand_preps"])

    assert states[1]["ad4_error"] is None and b"ROOT" in data[1]["ad4_pdbqt"]
    assert data[2]["ad4_pdbqt"] == b"REMARK\n"  # already the engine's format: its own bytes
    assert data[3]["ad4_pdbqt"] is None and "no structure" in states[3]["ad4_error"]
    # the one that failed is excluded, one cut per engine (its error stays on its prep row)
    [failed] = out["molecule_failures"]
    assert failed["id"] == 3 and failed["excluded"]
    assert failed["exclusion_reason"] == "Docking preparation (ad4) failed"


def test_a_blocked_docking_says_how_many_of_what_and_which():
    from amdockvs.docking.api import _requirements_message

    message = _requirements_message("qvina", {
        "counts": {"ligands_total": 4083, "ligands_missing": 3, "receptors_total": 1, "receptors_missing": 0,
                   "receptor_grids_missing": 0},
        "missing": {"ligands_prepared": [1454, 1518, 3320], "receptors_prepared": [], "receptor_binding_sites": []},
    })
    assert message.startswith("Docking with qvina can't start: 3 of 4083 ligands are not prepared (ids 1454, 1518, 3320)")
    assert "receptor" not in message.split(".")[0]


@pytest.mark.parametrize("ids", [range(1, 5000), range(700, 3000, 3), [*range(1, 900), *range(2000, 2100), 9000, 70000], [5], []])
@pytest.mark.parametrize("size", [1, 3, 220, 256, 1024])
def test_tasks_end_where_a_stored_shard_does_and_are_counted_exactly(ids, size):
    pieces = list(preparation_jobs.by_range(({"id": i} for i in ids), size))
    assert [row["id"] for piece in pieces for row in piece] == list(ids)
    assert all(len(piece) <= size for piece in pieces)
    # small pieces only before a gap's end or last: scattered ids do not make a task per ligand
    assert len(pieces) <= max(1, 2 * len(list(ids)) / size + 1)
    assert preparation_jobs.count_by_range(np.array(list(ids), dtype=np.int64), size) == len(pieces)
    if size == 1024 and ids == range(1, 5000):
        assert [piece[0]["id"] for piece in pieces] == [1, 1024, 2048, 3072, 4096]
