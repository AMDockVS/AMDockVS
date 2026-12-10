"""D11: an input that is also the current form is one payload, not two; the original is kept as
SMILES or as the input as-is, never as a re-rendered copy."""
from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from rdkit import Chem
from rdkit.Chem import AllChem

from amdockvs.io.jobs import IMPORT_GRAPH_OUTPUT
from amdockvs.io.transformers.materializers import build_import_graph_payload, materialize_import_batch
from ms_flow.core.database import ProjectStore


def _batch(tmp_path, source: str, input_format: str, entries: list[dict], role="ligand", kind="small_molecule"):
    path = tmp_path / source
    path.write_text("", encoding="utf-8")
    return {
        "kind": role,
        "file_path": str(path),
        "storage_dir": str(tmp_path / "data"),
        "input_format": input_format,
        "primary_role": role,
        "molecule_kind": kind,
        "entries": entries,
    }


def _sdf_record(smiles: str, name: str) -> str:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=7)  # 3D, so the import also writes a model row
    mol.SetProp("_Name", name)
    return Chem.MolToMolBlock(mol) + "$$$$\n"


def _sdf_row(tmp_path, smiles: str) -> dict:
    record = _sdf_record(smiles, "m")
    return materialize_import_batch(_batch(tmp_path, "l.sdf", "sdf", [{"source_index": 0, "raw": record}]))[0]


def test_an_input_equal_to_the_current_form_is_one_payload_object(tmp_path):
    row = _sdf_row(tmp_path, "CCO")
    assert row["current_structure"] is None  # NULL = the stored form
    models = build_import_graph_payload([row])["molecule_models"]
    assert models[0]["slot"] == "stored" and "structure" not in models[0]  # the model is that structure


def test_a_changed_current_form_keeps_the_original_apart(tmp_path):
    row = _sdf_row(tmp_path, "CCO.[Na+]")
    assert row["stored_structure"] is not row["current_structure"]
    assert b"Na" in row["stored_structure"].data and b"Na" not in row["current_structure"].data


def test_a_smiles_import_keeps_the_smiles_as_the_original(tmp_path):
    batch = _batch(tmp_path, "l.smi", "smiles", [{"source_index": 0, "raw": "CCO ethanol"}])
    batch["input_config"] = {}
    row = materialize_import_batch(batch)[0]
    assert row["stored_structure"].kind == "smi" and row["stored_structure"].data == b"CCO"
    assert row["current_structure"] is None  # D6: no coordinates, no second form


def test_a_culled_smiles_keeps_its_current_form_as_smiles(tmp_path):
    batch = _batch(tmp_path, "l.smi", "smiles", [{"source_index": 0, "raw": "CCO.[Na+] salt"}])
    batch["input_config"] = {}
    row = materialize_import_batch(batch)[0]
    assert row["stored_structure"].data == b"CCO.[Na+]"
    assert row["current_structure"].kind == "smi" and row["current_structure"].data == b"CCO"


def test_a_receptor_import_lands_in_the_receptors_and_references_series(tmp_path):
    """The imported PDB is a payload of series `receptors`; the frozen cocrystal pair is
    `references`, the ligand row itself is an ordinary molecule."""
    from pathlib import Path

    from amdockvs.io.payloads import ImportBatchPayload
    from amdockvs.io.transformers.structures import _materialize_structure_rows

    het = [l for l in (Path(__file__).parent / "data" / "ccd_ligand.pdb").read_text().splitlines() if l.startswith("HETATM")]
    ca = [f"ATOM  {i:5d}  CA  ALA A{i:4d}    {i * 3.8:8.3f}{0:8.3f}{0:8.3f}  1.00 20.00           C" for i in range(1, 6)]
    source = tmp_path / "rec.pdb"
    source.write_text("\n".join(ca + het + ["END", ""]), encoding="utf-8")
    batch = ImportBatchPayload(
        kind="receptor", file_path=source, storage_dir=tmp_path, input_format="pdb",
        primary_role="receptor", molecule_kind="protein",
    )
    receptor, ligand = list(_materialize_structure_rows(batch=batch, entries=[]))

    assert receptor["stored_structure"].series == receptor["current_structure"].series == "receptors"
    assert receptor["stored_structure"].data == source.read_bytes()  # the input as-is
    assert ligand["current_structure"] is None
    assert ligand["stored_structure"].series == "molecules"
    spec = ligand["complex_spec"]
    assert spec["reference_receptor_payload_id"].series == spec["reference_ligand_payload_id"].series == "references"
    graph = build_import_graph_payload([receptor, ligand])
    assert graph["complexes"][0]["reference_ligand_payload_id"] is spec["reference_ligand_payload_id"]


def test_persisted_equal_forms_store_no_current_structure(tmp_path):
    from amdockvs.project.storage import configure_strata_storage
    from strata_seed import strata_all_molecules

    graph = build_import_graph_payload([_sdf_row(tmp_path, "CCO")])
    store = ProjectStore.open_at(tmp_path / "project.db")
    try:
        configure_strata_storage(store)
        IMPORT_GRAPH_OUTPUT({}, {"project_db": store}).write([graph])
        (molecule,) = strata_all_molecules(store)
        assert molecule.has_stored and not molecule.has_current
    finally:
        ProjectStore.clear_cached_stores()


def test_graph_delivery_rolls_back_and_replays_without_duplicates(tmp_path, monkeypatch):
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.project.strata_store import MoleculeModelStore, StrataMoleculeStore, StructureStore

    store = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    configure_strata_storage(store)
    graph = build_import_graph_payload([_sdf_row(tmp_path, "CCO")])
    handler = IMPORT_GRAPH_OUTPUT({}, {"project_db": store})

    def fail(*args):
        raise OSError("model publication failed")

    try:
        with monkeypatch.context() as fault:
            fault.setattr(MoleculeModelStore, "upsert", fail)
            with pytest.raises(OSError, match="model publication"):
                handler.write_batch("job", [("chunk", graph)])
        assert StrataMoleculeStore(store).count(include_excluded=True) == 0
        assert store.payloads.check().unreferenced == []

        handler.write_batch("job", [("chunk", graph)])
        store.disconnect()
        store = ProjectStore.open_at(tmp_path / "project.db")
        IMPORT_GRAPH_OUTPUT({}, {"project_db": store}).write_batch("job", [("chunk", graph)])
        (molecule,) = list(StrataMoleculeStore(store).iter_records())
        (model,) = MoleculeModelStore(store).list()
        assert model["molecule_id"] == molecule.id
        assert MoleculeModelStore(store).structure(model["id"]) == StructureStore(store).read([molecule.id], "stored")[molecule.id]
    finally:
        store.disconnect()


def test_repair_stops_when_the_reference_scan_fails(tmp_path, monkeypatch):
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.project.strata_store import ComplexStore, StrataMoleculeStore
    from ms_flow.payloads import Payload, PayloadStore

    store = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(store)
        with store.get_session() as session:
            (pid,) = store.payloads.put(session, [Payload(b"keep this")])
            session.commit()
        ComplexStore(store).upsert([{"receptor_molecule_id": 1, "ligand_molecule_id": 2,
                                     "reference_receptor_payload_id": pid}])
        report = store.payloads.check()
        assert pid not in report.unreferenced

        def unreadable(*args, **kwargs):
            raise OSError("unreadable collection")

        with monkeypatch.context() as fault:
            fault.setattr(StrataMoleculeStore, "_molecule_batches", unreadable)
            with pytest.raises(OSError, match="unreadable collection"):
                store.payloads.check()
            report.unreferenced.append(pid)  # a stale diagnosis must also be safe
            with pytest.raises(OSError, match="unreadable collection"):
                store.payloads.repair(report)
        with monkeypatch.context() as fault:
            fault.setattr(PayloadStore, "_external_reference_providers", {})
            with pytest.raises(RuntimeError, match="providers unavailable.*amdockvs"):
                store.payloads.release([pid])
        assert store.payloads.get(pid) == b"keep this"
    finally:
        store.disconnect()


def test_an_import_chunk_goes_by_its_file_and_records():
    from amdockvs.io.jobs import import_label

    assert import_label({"file_path": "/x/lib.smi", "span_first_index": 2000, "span_count": 1000}) == "lib.smi 2000-2999"
    assert import_label({"file_path": "/x/lib.sdf"}) == "lib.sdf"
