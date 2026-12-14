"""Ligand rows on a cluster's queue: their chunks travel with each ligand's place in its payload
container (sent whole to the host), and come back there as the very chunks `docking_job` runs here."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ms_flow.engine import Dir, File
from ms_flow.runner import plain


def _chunks(receptor: File, out: Dir, refs: dict[int, tuple] | None = None) -> list[dict]:
    from amdockvs.core.payloads import placed

    refs = refs or {}

    def pair(ligand_id, receptor_id):
        return {"ligand_id": ligand_id, "receptor_id": receptor_id,
                "ligand": placed(refs.get(ligand_id, ("/nowhere/c.arrows", 0, 0, "data"))),
                "receptor_path": receptor, "box_center": [1.0, 2.0, 3.0], "num_modes": 9,
                "ligand_descriptors": {"mw": float(ligand_id)}}
    failed = {"ligand_id": 4, "receptor_id": 20, "invalid_reason": "no grid"}
    # Receptor-major, as the feed docks: the second receptor's ligands start again from the lowest id.
    return [{"pairs": [pair(1, 10), pair(2, 10)], "engine": "vina", "output_dir": out, "docking_run_id": 7},
            {"pairs": [pair(3, 10), pair(1, 20)], "engine": "vina", "output_dir": out, "docking_run_id": 7},
            {"pairs": [pair(2, 20), failed], "engine": "vina", "output_dir": out, "docking_run_id": 7}]


def test_rows_travel_as_references_and_read_the_same_bytes_there(tmp_path, monkeypatch):
    from ms_flow.core.database.project import ProjectStore

    import amdockvs.docking.campaign as campaign
    import amdockvs.docking.tasks as tasks
    from amdockvs.core.payloads import read_placed
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.project.strata_store import BlobStore
    from payload_seed import seed_payload

    store =ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(store)
        texts = {n: f"PDBQT {n}\n" for n in (1, 2, 3)}
        ids = {n: seed_payload(store, text, "pdbqt") for n, text in texts.items()}
        refs = BlobStore(store).references(list(ids.values()))
    finally:
        ProjectStore.clear_cached_stores()
    receptor = tmp_path / "r.pdbqt"
    receptor.write_text("RECEPTOR")

    def chunks():
        return _chunks(File(str(receptor)), Dir(str(tmp_path / "out")), {n: refs[pid] for n, pid in ids.items()})

    manifest = campaign.pack_rows(chunks(), tmp_path / "transport", cpu=2)
    assert campaign.pack_rows(chunks(), tmp_path / "transport", cpu=2) == manifest  # found again
    elements = list(campaign.read_elements(manifest))
    assert all(element["_cpu_required"] == 2 for element in elements)
    assert "receptor_path" in elements[0]["common"]  # what the pairs share is said once
    assert isinstance(elements[0]["pairs"][0]["ligand"][0], File)  # its container travels

    seen = []
    monkeypatch.setattr(tasks, "dock_with_interactions", lambda chunk: seen.append(chunk) or {})
    for element in elements:
        tasks.dock_rows(element)
    # `dock_pairs` reads each place from the container files alone, wherever they landed.
    ligands = [pair.get("ligand") for chunk in seen for pair in read_placed(chunk["pairs"], "ligand")]
    assert ligands == [texts[n].encode() for n in (1, 2, 3, 1, 2)] + [None]
    assert [chunk["docking_run_id"] for chunk in seen] == [7, 7, 7]


def test_a_stopped_campaign_keeps_its_manifest_for_resume(tmp_path, monkeypatch):
    from types import SimpleNamespace

    import amdockvs.docking.campaign as campaign

    manifest = campaign.pack_rows(_chunks(File(str(tmp_path / "r.pdbqt")), Dir(str(tmp_path / "out"))),
                                  tmp_path / "t", cpu=1)
    assert len(manifest.stem) == 16

    class Project:
        pass

    project = Project()
    monkeypatch.setitem(campaign.configs, project, {"project_db": None})
    monkeypatch.setattr(campaign, "_supersede", lambda *_: None)
    params = SimpleNamespace(elements=str(manifest), model_dump=lambda mode: {})
    for status in ("canceled", "failed"):
        campaign._rows_ended(params, project, SimpleNamespace(status=status))
        assert manifest.exists()  # Resume reads it again
    campaign._rows_ended(params, project, SimpleNamespace(status="completed"))
    assert not list((tmp_path / "t").iterdir())


def test_queued_jobs_can_still_read_a_json_manifest(tmp_path):
    from amdockvs.docking.campaign import read_elements

    path = tmp_path / "old.json"
    chunks = _chunks(File("/inputs/receptor.pdbqt"), Dir("/outputs"))
    path.write_text(json.dumps({"elements": plain(chunks, "test queue")}))
    restored = list(read_elements(path))
    assert restored == chunks
    assert isinstance(restored[0]["pairs"][0]["receptor_path"], File)


def test_clearing_the_queue_files_by_hand_frees_what_a_stopped_campaign_kept(tmp_path, monkeypatch):
    import amdockvs.docking.campaign as campaign

    folder = tmp_path / "t"
    campaign.pack_rows(_chunks(File(str(tmp_path / "r.pdbqt")), Dir(str(tmp_path / "out"))), folder, cpu=1)
    size = sum(path.stat().st_size for path in folder.iterdir())
    monkeypatch.setattr(campaign, "transport_folder", lambda _db: folder)
    assert campaign.clear_transport(None) == size > 0
    assert not list(folder.iterdir())
    assert campaign.clear_transport(None) == 0  # nothing left, or never packed


def test_an_offtarget_run_reaches_a_queue_once_its_reference_is_docked(tmp_path):
    """What an off-target stage docks is the reference's Top-N, ranked when the run is packed and
    not while it runs: on a queue the reference has to be docked already, and the refusal says so."""
    import pytest
    from types import SimpleNamespace

    from ms_flow.core.database.project import ProjectStore

    from amdockvs.docking.api import DockingAPI
    from amdockvs.docking.jobs import DockingJobParams
    from amdockvs.docking.results.repository import docking_run_id
    from amdockvs.models.docking import DockingResult
    from amdockvs.models.molecules import MoleculeRecord
    from amdockvs.project.strata_store import DockingResultStore

    from strata_seed import strata_add

    store = ProjectStore.open_at(tmp_path / "project.db")
    reference = MoleculeRecord(name="ref", is_receptor=True)
    ligand = MoleculeRecord(name="lig", is_ligand=True)
    strata_add(store, reference, ligand)
    api = DockingAPI(SimpleNamespace(workspace=SimpleNamespace(project_db=store),
                                     _require_active_project=lambda: None,
                                     resolve_job_dependencies=lambda *a: None))
    params = DockingJobParams(output_dir=str(tmp_path / "docking"), engine="vina", preparation_engine="ad4",
                              protocol_metadata={"program": "vina", "hash": "ph1"},
                              selected_from_receptor_id=reference.id, selected_top_n=5)
    with pytest.raises(ValueError, match="dock the reference first"):
        api._check_queue(params)

    run = docking_run_id(store, run_id="r1", engine="vina", run_kind="screening",
                         protocol={"hash": "ph1", "program": "vina"})
    DockingResultStore(store).upsert([DockingResult.build_row(
        docking_run_id=run, receptor_molecule_id=reference.id, ligand_molecule_id=ligand.id,
        pose_rank=1, score=-9.0)])
    api._check_queue(params)  # the Top-N resolves now, so the pairs can be packed
    store.dispose()


def test_structures_sent_as_places_read_the_same_bytes_as_inline_ones(tmp_path):
    """A chemistry/QSAR/preparation feed for a host that does not see this disk names each
    structure's place (`with_structures(places=True)`); the task reads the same bytes there."""
    from ms_flow.core.database.project import ProjectStore

    from amdockvs.chemistry.structures import with_structures
    from amdockvs.core.payloads import read_placed
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.models import MoleculeRecord
    from strata_seed import seed_structure, strata_add

    store = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(store)
        molecules = strata_add(store, [MoleculeRecord(name=f"m{n}", is_ligand=True) for n in (1, 2)])
        for molecule in molecules:
            seed_structure(store, molecule.id, f"MOL {molecule.id}\n", "sdf")
        rows = [{"id": molecule.id, "has_current": True} for molecule in molecules]
        inline = list(with_structures(store, [dict(row) for row in rows]))
        placed = list(with_structures(store, [dict(row) for row in rows], places=True))
    finally:
        ProjectStore.clear_cached_stores()
    assert all(isinstance(row["structure"][0], File) for row in placed)
    assert [row["structure_kind"] for row in placed] == ["sdf", "sdf"]
    assert [row["structure"] for row in read_placed(placed, "structure")] == [row["structure"] for row in inline]
