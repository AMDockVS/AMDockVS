import time

import pytest


def test_storage_panel_reads_checks_and_compacts_off_the_gui_thread(tmp_path, monkeypatch):
    from amdockvs import AMDockVSRuntime  # before PySide: pydantic must finish importing first

    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication, QDialog, QLabel, QPushButton

    from amdockvs.ui.shell.project_summary import _storage_section
    from payload_seed import seed_payload

    app = QApplication.instance() or QApplication(["amdockvs-storage-panel-test"])
    monkeypatch.setenv("HOME", str(tmp_path))
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="storage", folder=tmp_path / "storage", description="")
        seed_payload(runtime.workspace.project_db, "ATOM\n", "pdb")
        dlg = QDialog()
        layout = _storage_section(dlg, runtime)
        dlg.setLayout(layout)
        text = next(w for w in dlg.findChildren(QLabel) if w.text() == "Reading…" or "Strata container" in w.text())
        buttons = {b.text(): b for b in dlg.findChildren(QPushButton)}

        def wait(fragment: str) -> str:
            deadline = time.monotonic() + 10
            while fragment not in text.text() and time.monotonic() < deadline:
                app.processEvents()
                time.sleep(0.01)
            return text.text()

        def said() -> str:  # the line under the buttons: "HH:MM:SS  what the last one did"
            return next((w.text() for w in dlg.findChildren(QLabel) if w.text()[2:3] == ":" and w.text()[:2].isdigit()), "")

        def settle() -> None:
            deadline = time.monotonic() + 10
            while not buttons["Repair"].isEnabled() and time.monotonic() < deadline:
                app.processEvents()
                time.sleep(0.01)

        assert "1 Strata container(s)" in wait("Strata container") and "Healthy" in text.text()
        buttons["Check"].click()
        assert not buttons["Compact"].isEnabled()  # one job at a time
        wait("Healthy")
        assert buttons["Compact"].isEnabled()
        assert "1 leftover" in text.text()  # the seeded structure no row points to
        assert said().endswith("Check: every structure read; 1 leftover item(s), Repair clears them.")
        buttons["Repair"].click()
        settle()
        assert text.text().endswith("Healthy")
        assert said().endswith("Repair: cleared 1 leftover item(s).")
        buttons["Compact"].click()
        settle()
        assert "0 Strata container(s)" in text.text() and "  Compact: " in said()
    finally:
        runtime.shutdown()


def test_new_project_stores_payloads_features_and_exclusions_in_strata_and_reopens(tmp_path):
    from ms_flow.artifacts import ArtifactRegistry
    from ms_flow.core.data.exclusions import active_exclusions, exclude
    from ms_flow.payloads import Payload

    from amdockvs import AMDockVSRuntime
    from amdockvs.chemistry.repository import sequences_by_molecule_ids
    from amdockvs.core.vocab import ReprType
    from amdockvs.project.strata_store import MoleculeRepresentationStore, StrataMoleculeStore

    runtime = AMDockVSRuntime()
    try:
        project = runtime.create_project(name="strata-native", folder=tmp_path / "project")
        db = runtime.workspace.project_db
        with db.get_session() as session:
            expected = [f"structure-{i}".encode() for i in range(70)]
            payloads = db.payloads.put(session, [Payload(data, "pdb", "receptors") for data in expected])
            seq_pid, = db.payloads.put(session, [Payload(b"MKV", "seq", "sequences")])
            session.commit()
        (molecule_id,) = StrataMoleculeStore(db).append_records(
            [{"name": "receptor", "is_receptor": True, "stored_payload_id": payloads[0]}]
        )
        MoleculeRepresentationStore(db).upsert(
            [{"molecule_id": molecule_id, "repr_type": ReprType.SEQUENCE_AA, "value": "", "payload_id": seq_pid}]
        )
        artifact_id = exclude(db, {1: [2, 5]}, ipc_sidecar=True)

        # Verify unified relative data/ layout and zero legacy .vol files
        project_dir = tmp_path / "project"
        assert list((project_dir / "data/molecules/structures/receptors/v1").rglob("*.arrows"))
        assert not list((project_dir / "volumes").glob("*.vol"))
        with db.get_session() as session:
            paths = [row[0] for row in session.connection().exec_driver_sql(
                "SELECT path FROM ms_containers WHERE role LIKE 'payload:%'"
            ).all()]
            assert paths and all(not p.startswith("/") and p.startswith("data/") for p in paths)
            assert session.connection().exec_driver_sql(
                "SELECT count(*) FROM ms_payloads WHERE container_id IS NULL OR volume_id IS NOT NULL").scalar() == 0

        runtime.close_project()
        runtime.open_project(project.id)
        db = runtime.workspace.project_db

        assert db.payloads.get_many(payloads) == dict(zip(payloads, expected))
        assert sequences_by_molecule_ids(db, [molecule_id]) == {molecule_id: "MKV"}
        artifact, = ArtifactRegistry(db).find(entity_kind="exclusion", status=None)
        assert (artifact.id, artifact.format) == (artifact_id, "arrow")
        assert active_exclusions(db).by_scope[1].tolist() == [2, 5]
    finally:
        runtime.shutdown()


def test_a_sharded_project_shows_its_library_in_the_project_dialog(tmp_path, monkeypatch):
    """The row counts read zero for a sharded library: its section reads the shard inventory."""
    from amdockvs import AMDockVSRuntime  # before PySide: pydantic must finish importing first

    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication, QDialog, QLabel

    from ms_flow.core.database.project_models import CatalogFile
    from ms_flow.core.data.catalog import activate_generation, create_generation
    from amdockvs.ui.shell.project_summary import _library_section

    app = QApplication.instance() or QApplication(["amdockvs-library-section-test"])
    monkeypatch.setenv("HOME", str(tmp_path))
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="library", folder=tmp_path / "library", description="")
        project_db = runtime.workspace.project_db
        generation = create_generation(project_db, step="import", folder=tmp_path)
        activate_generation(project_db, generation)
        with project_db.get_session() as session:
            session.add(CatalogFile(generation_id=generation, path=str(tmp_path / "lib.parquet"),
                                    n_shards=2, n_records=3000, n_active=3000))
            session.commit()
        dlg = QDialog()
        dlg.setLayout(_library_section(dlg, runtime))
        values = dlg.findChildren(QLabel, "summaryCountValue")
        deadline = time.monotonic() + 10
        while values[0].text() == "…" and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(0.01)
        assert [label.text() for label in values] == ["3,000", "2", "0", "0"]  # ligands, shards, docked, hits
        assert any(label.text().startswith("Last step: import") for label in dlg.findChildren(QLabel))
    finally:
        runtime.shutdown()


def test_the_copies_on_queues_are_brought_and_cleaned_from_the_project_dialog(monkeypatch):
    from amdockvs import AMDockVSRuntime  # noqa: F401  (pydantic before PySide)

    pytest.importorskip("PySide6")
    from types import SimpleNamespace

    from PySide6.QtWidgets import QApplication, QDialog, QLabel, QPushButton

    from amdockvs.ui.shell import project_summary

    app = QApplication.instance() or QApplication(["amdockvs-queues-test"])
    calls = []
    runtime = SimpleNamespace(
        queue_copies=lambda: {"vhpc": {"there": 3, "here_too": 2}},
        bring_from=lambda name: calls.append(("bring", name)) or [1, 2, 3],
        clean_host=lambda name, dry=False, confirm=False: calls.append(("clean", name, dry, confirm)) or [
            {"path": "/w/a.arrows", "verified": True, "removed": not dry},
            {"path": "/w/b.arrows", "verified": False, "removed": not dry and confirm}])
    asked = []
    monkeypatch.setattr(project_summary, "_confirm_clean",
                        lambda dlg, name, plan: asked.append((name, len(plan))) or (True, False))
    dlg = QDialog()
    dlg.setLayout(project_summary._queues_section(dlg, runtime))
    buttons = {b.text(): b for b in dlg.findChildren(QPushButton)}

    def settle(n):
        deadline = time.monotonic() + 10
        while len(calls) < n and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(0.01)
        for _ in range(20):
            app.processEvents()

    assert any("3 only there, 2 here too" in w.text() for w in dlg.findChildren(QLabel))
    buttons["Bring here"].click()
    settle(1)
    buttons["Clean vhpc…"].click()
    settle(3)
    assert calls == [("bring", "vhpc"), ("clean", "vhpc", True, False), ("clean", "vhpc", False, False)]
    assert asked == [("vhpc", 2)]


def test_compacting_the_project_merges_its_small_containers(tmp_path, monkeypatch):
    """What campaigns sealed one by one (each small) becomes one container again, off the jobs."""
    from amdockvs import AMDockVSRuntime
    from ms_flow.core.data import catalog
    from container_parts import part, receipt

    monkeypatch.setenv("HOME", str(tmp_path))
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="merge", folder=tmp_path / "merge", description="")
        db = runtime.workspace.project_db
        gen = catalog.create_generation(db, step="import")
        catalog.activate_generation(db, gen)
        with catalog.ContainerWriter(db, tmp_path / "merge" / "made", generation_id=gen, role="prepared:x",
                                     prefix="s:") as writer:
            for i in range(3):
                writer.commit_parts([receipt(part(tmp_path / "parts" / f"{i}.arrows", 8 * i), f"s:{i}")])
                writer.seal()
        assert len(list(catalog.files(db, catalog.shard_spec(role="prepared:x")))) == 3
        assert runtime.merge_containers() == 3
        assert len(list(catalog.files(db, catalog.shard_spec(role="prepared:x")))) == 1
        assert catalog.count(db, catalog.shard_spec(role="prepared:x")) == 3
    finally:
        runtime.shutdown()


def test_the_library_generations_are_gone_back_to_and_deleted_from_the_project_dialog(monkeypatch):
    from amdockvs import AMDockVSRuntime  # noqa: F401  (pydantic before PySide)

    pytest.importorskip("PySide6")
    from types import SimpleNamespace

    from PySide6.QtWidgets import QApplication, QDialog, QLabel, QPushButton

    from amdockvs.ui.shell import project_summary

    app = QApplication.instance() or QApplication(["amdockvs-generations-test"])
    calls = []
    rows = [{"id": 2, "step": "repack", "active": True, "kept": False, "shards": 1, "records": 4},
            {"id": 1, "step": "import", "active": False, "kept": True, "shards": 3, "records": 12}]
    loader = SimpleNamespace(library_generations=lambda: rows,
                             go_back_generation=lambda gen: calls.append(("back", gen)),
                             delete_generation=lambda gen: calls.append(("delete", gen)))
    monkeypatch.setattr(project_summary, "_confirm_delete_generation", lambda dlg, row: True)
    dlg = QDialog()
    dlg.setLayout(project_summary._generations_section(dlg, SimpleNamespace(loader=loader)))

    def settle(n):
        deadline = time.monotonic() + 10
        while len(calls) < n and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(0.01)

    deadline = time.monotonic() + 10
    while not dlg.findChildren(QPushButton) and time.monotonic() < deadline:
        app.processEvents()
        time.sleep(0.01)
    texts = [w.text() for w in dlg.findChildren(QLabel)]
    assert any("#2 repack" in t and "active" in t for t in texts) and any("#1 import" in t and "kept" in t for t in texts)
    buttons = {b.text(): b for b in dlg.findChildren(QPushButton)}
    assert set(buttons) == {"Go back", "Delete…"}  # only for the one that is not the library
    buttons["Go back"].click()
    settle(1)
    buttons["Delete…"].click()
    settle(2)
    assert calls == [("back", 1), ("delete", 1)]


def test_strata_project_db_unified_catalog_and_control_split(tmp_path):
    """Strata project.db creates ONLY 16 tables (10 ms_* catalog + 6 O(ops) amd_* control),
    persists storage_mode='strata' across reopens, and keeps all 17 high-cardinality tables lazy."""
    from ms_flow.core.data import catalog
    from ms_flow.core.database.project import ProjectStore

    from amdockvs.models import (
        ClusteringRun,
        CONTENT_MODELS,
        CONTROL_MODELS,
        DockingRun,
        ImportBatch,
        MoleculeSet,
        QSARModelRecord,
    )
    from amdockvs.models.codes import ensure_codes
    from amdockvs.project.storage import configure_strata_storage

    db_path = tmp_path / "strata_proj" / "project.db"
    store = ProjectStore.open_at(db_path, storage_mode="strata")
    try:
        ensure_codes(store)
        configure_strata_storage(store)
        with store.engine.connect() as conn:
            tables = {
                row[0]
                for row in conn.exec_driver_sql(
                    "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
                )
            }
        expected_ms = {
            "_schema_versions",
            "ms_project_meta",
            "ms_locations",
            "ms_collections",
            "ms_collection_versions",
            "ms_containers",
            "ms_payloads",
            "ms_payload_dicts",
            "ms_artifacts",
            "ms_relations",
        }
        expected_amd_control = {
            "amd_codes",
            "amd_import_batches",
            "amd_docking_runs",
            "amd_qsar_models",
            "amd_clustering_runs",
            "amd_molecule_sets",
        }
        assert {m.__tablename__ for m in CONTROL_MODELS} == expected_amd_control
        content_names = {m.__tablename__ for m in CONTENT_MODELS}
        assert len(tables) == 16
        assert tables == (expected_ms | expected_amd_control)
        assert not (tables & content_names)
        for moved in (
            "amd_molecules",
            "amd_binding_sites",
            "amd_complexes",
            "amd_ligand_activities",
            "amd_screening_targets",
            "amd_molecule_set_members",
            "amd_clustering_results",
            "amd_docking_results",
            "ms_volumes",
        ):
            assert moved not in tables

        # Control tables link directly to ms_collections via FK.
        lig_col_id = catalog.ensure_collection(store, "source", domain="dataset", directory="data/library/records")
        dock_col_id = catalog.ensure_collection(store, "summary", domain="dataset", directory="data/docking/library/summary")
        qsar_col_id = catalog.ensure_collection(store, "prediction", domain="dataset", directory="data/qsar/library")
        clust_col_id = catalog.ensure_collection(store, "clustering", domain="dataset", directory="data/diversity/clustering")

        with store.get_session() as session:
            session.add_all([
                ImportBatch(source="lib.smi", format="smiles", source_collection_id=lig_col_id),
                MoleculeSet(name="hits"),
                DockingRun(run_id="run-1", engine="vina", output_collection_id=dock_col_id),
                QSARModelRecord(name="m1", algorithm="ridge", target_endpoint="IC50", output_collection_id=qsar_col_id),
                ClusteringRun(run_id="c1", method="butina", output_collection_id=clust_col_id),
            ])
            session.commit()
    finally:
        store.disconnect()

    # Reopening without storage_mode preserves persisted storage_mode='strata' (still 16 tables).
    reopened = ProjectStore.open_at(db_path)
    try:
        with reopened.engine.connect() as conn:
            reopened_tables = {
                row[0]
                for row in conn.exec_driver_sql(
                    "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
                )
            }
        assert len(reopened_tables) == 16
        assert reopened_tables == (expected_ms | expected_amd_control)
        # All 17 content models are pure Pydantic/SQLModel DTOs (never SQLite tables).
        assert all(getattr(m, "__table__", None) is None for m in CONTENT_MODELS)
    finally:
        reopened.disconnect()


def test_strata_domain_stores_typed_molecules_roles_annotations_sets_and_targets(tmp_path):
    """End-to-end test of typed molecular containers, per-molecule role overlays, DeltaCollection
    stores (binding sites, complexes, activities, screening targets), and Arrow set sidecars
    on a pure 16-table Strata project.db."""
    from ms_flow.core.data import catalog
    from ms_flow.core.database.project import ProjectStore

    from amdockvs.core.vocab import MoleculeType, TargetState
    from amdockvs.models import DockingRun
    from amdockvs.models.codes import ensure_codes
    from amdockvs.molecules.library_stats import library_stats
    from amdockvs.molecules.storage import general_ligand_count, has_ligand_rows, has_receptor_rows
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.project.strata_store import (
        ActivityStore,
        BindingSiteStore,
        ComplexStore,
        MOLECULE_COLLECTIONS,
        MoleculeSetStore,
        ROLE_BOTH,
        ROLE_LIGAND,
        ROLE_RECEPTOR,
        ScreeningTargetStore,
        StrataMoleculeStore,
    )
    from amdockvs.screening import campaign

    store = ProjectStore.open_at(tmp_path / "strata_domain" / "project.db", storage_mode="strata")
    try:
        ensure_codes(store)
        configure_strata_storage(store)

        assert general_ligand_count(store) == 0
        assert not has_ligand_rows(store)
        assert not has_receptor_rows(store)

        # 1. Typed molecular containers: small molecules (256/shard) + proteins (4/shard)
        mols = StrataMoleculeStore(store)
        lig_eids = mols.append(
            [{"name": f"lig_{i}", "smiles": "CCO", "record": f"L{i}".encode()} for i in range(5)],
            molecule_type=MoleculeType.SMALL_MOLECULE,
            role_mask=ROLE_LIGAND,
        )
        prot_eids = mols.append(
            [{"name": f"prot_{i}", "format": "pdb", "record": f"P{i}".encode()} for i in range(6)],
            molecule_type=MoleculeType.PROTEIN,
            role_mask=ROLE_RECEPTOR,
        )
        assert len(lig_eids) == 5
        assert len(prot_eids) == 6
        assert has_ligand_rows(store)
        assert has_receptor_rows(store)

        # Container-level role_mask prunes protein containers when querying ligands
        prot_col = MOLECULE_COLLECTIONS[MoleculeType.PROTEIN][0]
        prot_ver = catalog.active_version_id(store, prot_col)
        assert list(catalog.files(store, catalog.shard_spec(role=prot_col, generation_id=prot_ver), role_mask_any=ROLE_LIGAND)) == []
        assert len(list(catalog.files(store, catalog.shard_spec(role=prot_col, generation_id=prot_ver), role_mask_any=ROLE_RECEPTOR))) == 1
        assert mols.count(role_mask_any=ROLE_LIGAND) == 5
        assert mols.count(role_mask_any=ROLE_RECEPTOR) == 6

        # Single-molecule role change: promote prot_0 to act as BOTH receptor and ligand (overlay)
        mols.set_roles({prot_eids[0]: ROLE_BOTH})
        assert len(list(catalog.files(store, catalog.shard_spec(role=prot_col, generation_id=prot_ver), role_mask_any=ROLE_LIGAND))) == 1
        lig_rows = list(mols.iter_molecules(role_mask_any=ROLE_LIGAND))
        rec_rows = list(mols.iter_molecules(role_mask_any=ROLE_RECEPTOR))
        assert {r["name"] for r in lig_rows} == {f"lig_{i}" for i in range(5)} | {"prot_0"}
        assert {r["name"] for r in rec_rows} == {f"prot_{i}" for i in range(6)}

        # 2. Binding sites, complexes, activities (DeltaCollection)
        sites = BindingSiteStore(store)
        sites.upsert([
            {"receptor_entity_id": prot_eids[0], "site_id": "s1", "name": "active", "center_x": 1.0, "center_y": 2.0, "center_z": 3.0},
            {"receptor_entity_id": prot_eids[0], "site_id": "s2", "name": "allosteric", "center_x": 4.0, "center_y": 5.0, "center_z": 6.0},
        ])
        sites.upsert([{"receptor_entity_id": prot_eids[0], "site_id": "s1", "name": "active_v2", "center_x": 1.5, "center_y": 2.0, "center_z": 3.0}])
        sites.delete([(prot_eids[0], "s2")])
        site_rows = sites.list(receptor_entity_id=prot_eids[0])
        assert len(site_rows) == 1 and site_rows[0]["name"] == "active_v2"

        complexes = ComplexStore(store)
        complexes.upsert([{"receptor_entity_id": prot_eids[0], "ligand_entity_id": lig_eids[0], "name": "cpx1", "chain_id": "A"}])
        assert len(complexes.list(receptor_entity_id=prot_eids[0])) == 1
        complexes.delete([(prot_eids[0], lig_eids[0])])
        assert complexes.list() == []

        activities = ActivityStore(store)
        activities.upsert([
            {"molecule_entity_id": lig_eids[0], "endpoint": "IC50", "value": 5.2, "units": "uM"},
            {"molecule_entity_id": lig_eids[1], "endpoint": "IC50", "value": 1.1, "units": "uM"},
        ])
        assert len(activities.list(endpoint="IC50")) == 2
        activities.delete([(lig_eids[1], "IC50")])
        assert [r["molecule_entity_id"] for r in activities.list(endpoint="IC50")] == [lig_eids[0]]

        # 3. Molecule sets (1 row in amd_molecule_sets + sorted uint64 Arrow sidecar)
        sets = MoleculeSetStore(store)
        sid = sets.create("top_hits", [lig_eids[0], lig_eids[2]])
        sets.add(sid, [prot_eids[0]])
        sets.remove(sid, [lig_eids[2]])
        assert set(sets.members(sid)) == {lig_eids[0], prot_eids[0]}
        assert sets.list_sets()[0]["n_members"] == 2
        sets.delete(sid)
        assert sets.list_sets() == []

        # 4. Screening targets & campaign lifecycle in pure Strata mode (no amd_screening_targets table)
        with store.get_session() as session:
            run = DockingRun(run_id="camp-1", engine="vina")
            session.add(run)
            session.commit()
            session.refresh(run)
            run_pk = int(run.id)

        planned = campaign.plan_targets(
            store,
            docking_run_id=run_pk,
            receptors=[
                {"receptor_id": prot_eids[0], "receptor_name": "prot_0", "state_key": "k0"},
                {"receptor_id": prot_eids[1], "receptor_name": "prot_1", "state_key": "k1"},
            ],
            ligands_total=100,
            engine="vina",
        )
        assert planned == 2
        assert campaign.target_keys(store, [run_pk]) == {"k0", "k1"}
        assert campaign.target_keys(store, [run_pk], receptor_id=prot_eids[0]) == {"k0"}

        campaign.advance_target(store, docking_run_id=run_pk, receptor_id=prot_eids[0], scored=40, hits=3)
        active = campaign.list_targets(store, run_id="camp-1", active_only=True)
        assert len(active) == 2
        p0 = next(r for r in active if r["receptor_molecule_id"] == prot_eids[0])
        assert p0["ligands_done"] == 40 and p0["pending"] == 60 and p0["hits"] == 3 and p0["state"] == TargetState.RUNNING

        src_gen = catalog.create_generation(store, step="import")
        catalog.activate_generation(store, src_gen)
        stats = library_stats(store)
        assert stats.campaigns == 1
        assert stats.receptors_docked == 2
        assert stats.ligands_docked == 40
        assert stats.hits == 3

        campaign.finish_run(store, docking_run_id=run_pk)
        assert campaign.list_targets(store, run_id="camp-1", active_only=True) == []
        finished = campaign.list_targets(store, run_id="camp-1")
        assert all(r["state"] == TargetState.DONE for r in finished)
        assert ScreeningTargetStore(store).compact() == 2

        # Verify project.db STILL has strictly 16 tables after all operations
        with store.engine.connect() as conn:
            final_tables = {
                row[0]
                for row in conn.exec_driver_sql(
                    "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
                )
            }
        assert len(final_tables) == 16
    finally:
        store.disconnect()


def test_runtime_create_and_reopen_strata_project_keeps_16_tables(tmp_path, monkeypatch):
    """AMDockVSRuntime.create_project(..., storage_mode='strata') and subsequent reopen keep 16 tables."""
    from amdockvs.runtime import AMDockVSRuntime

    monkeypatch.setenv("MS_FLOW_HOME", str(tmp_path / "ms_home"))
    rt = AMDockVSRuntime()
    try:
        summary = rt.create_project("StrataProj", tmp_path / "proj_rt", storage_mode="strata")
        with rt.workspace.project_db.engine.connect() as conn:
            tables_create = {
                row[0]
                for row in conn.exec_driver_sql(
                    "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
                )
            }
        assert len(tables_create) == 16
        assert rt.general_ligand_count() == 0
        assert not rt.has_shards()
        rt.close_project()

        rt.open_project(summary.id)
        with rt.workspace.project_db.engine.connect() as conn:
            tables_reopen = {
                row[0]
                for row in conn.exec_driver_sql(
                    "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
                )
            }
        assert tables_reopen == tables_create
        assert len(tables_reopen) == 16
    finally:
        if rt.workspace.active_context is not None:
            rt.close_project()



@pytest.mark.parametrize("mode", ["sqlite", "sqlite+volumes", "ipc", "strata"])
def test_content_collection_store_supports_all_four_modes(tmp_path, mode):
    import pyarrow as pa
    from pydantic import BaseModel
    from ms_flow.core.database.project import ProjectStore

    from amdockvs.project.storage import content_collection_store

    class _LigandRow(BaseModel):
        name: str
        smiles: str
        blob: bytes

    proj_dir = tmp_path / f"mode_{mode.replace('+', '_')}"
    db = ProjectStore.open_at(proj_dir / "project.db", storage_mode=mode if mode != "ipc" else None)
    try:
        with content_collection_store(db, mode=mode) as cstore:
            col = cstore.create_collection("ligands", model=_LigandRow, key=("name",), records_per_shard=4)
            batch = pa.Table.from_pylist(
                [{"name": f"m{i}", "smiles": "CCO", "blob": f"b{i}".encode()} for i in range(6)],
                schema=col.schema,
            )
            assert col.append(batch) == 6
            out = col.read(columns=["name", "smiles", "blob"])
            assert out.num_rows == 6
            assert set(out.column("name").to_pylist()) == {f"m{i}" for i in range(6)}
            assert set(out.column("blob").to_pylist()) == {f"b{i}".encode() for i in range(6)}
    finally:
        db.disconnect()
