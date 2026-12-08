"""A library import writes a slim row: PAINS and identity stay unknown (NULL) until asked for,
a curated import computes them, a PAINS filter skips the unknown rows instead of excluding them,
and the alerts job fills them in."""
import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from amdockvs.chemistry.filtering import (
    SmallMoleculeFilterCriteria,
    SmallMoleculeFilterField,
    SmallMoleculeFilterOperator,
    SmallMoleculeFilterRule,
)
from amdockvs.runtime import AMDockVSRuntime

# The second one is a catechol: a PAINS hit.
SMILES = "CCO a\nOc1ccccc1O b\n"


def _rows(rt, context: str):
    from amdockvs.project.strata_store import MoleculeRepresentationStore, StrataMoleculeStore

    db = rt.workspace.project_db
    reps = {
        (int(r["molecule_id"]), str(r["repr_type"])): r["value"]
        for r in MoleculeRepresentationStore(db).list()
    }
    return {
        m.name: (
            m.pains_matches,
            reps.get((int(m.id), "inchikey")),
            reps.get((int(m.id), "smiles_canonical")),
            json.dumps(m.extra_data),
        )
        for m in StrataMoleculeStore(db).iter_records(include_excluded=True)
        if m.usage_class == context
    }


def test_library_rows_are_slim_until_the_alerts_job(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    library = tmp_path / "lib.smi"
    library.write_text(SMILES)
    curated = tmp_path / "ref.smi"
    curated.write_text(SMILES.replace(" a", " ra").replace(" b", " rb"))
    rt = AMDockVSRuntime()
    rt.create_project(name="slim", folder=tmp_path / "project")
    try:
        rt.wait_for_jobs(rt.loader.load_molecules([library], primary_role="ligand", molecule_kind="small_molecule"), timeout_s=300)
        rt.wait_for_jobs(rt.loader.load_ligands([curated], primary_context="reference"), timeout_s=300)

        general = _rows(rt, "general")
        assert set(general) == {"a", "b"}
        for pains, key, smiles, extra in general.values():
            assert (pains, key, smiles) == (None, None, None)
            assert '"smiles"' not in extra and "fragmentation" not in extra
        reference = _rows(rt, "reference")
        assert reference["ra"][0] == [] and reference["rb"][0]
        assert all(row[1] and row[2] for row in reference.values())

        scope = rt.molecules.select(role="ligand")
        criteria = SmallMoleculeFilterCriteria(rules=(SmallMoleculeFilterRule(
            field=SmallMoleculeFilterField.PAINS_MATCHES,
            operator=SmallMoleculeFilterOperator.IS_EMPTY,
        ),))
        assert criteria.needs_pains()
        counts = rt.molecules.evaluate_filter(scope, criteria)
        assert (counts["skipped"], counts["evaluable"], counts["matched"]) == (2, 0, 0)  # the library rows: unknown, so skipped
        assert rt.molecules.apply_filter(scope, criteria, action="enrich", reason="t") == (0, 0)

        rt.wait_for_jobs([rt.qsar.compute_descriptors(alerts=True, executor_name="thread")], timeout_s=300)
        general = _rows(rt, "general")
        assert general["a"][0] == [] and general["b"][0]
        assert not any(row[1] or row[2] for row in general.values())  # PAINS only: no identity keys
        rt.wait_for_jobs([rt.qsar.compute_descriptors(identity=key, executor_name="thread")
                          for key in ("inchikey", "canonical_smiles")], timeout_s=300)
        assert all(row[1] and row[2] for row in _rows(rt, "general").values())
        counts = rt.molecules.evaluate_filter(scope, criteria)
        assert (counts["skipped"], counts["evaluable"], counts["matched"]) == (0, 2, 1)
    finally:
        rt.close_project()


@pytest.mark.parametrize("persist", [True, False])
def test_filter_preview_computes_and_keeps_its_result_until_applied(tmp_path, monkeypatch, persist):
    from PySide6.QtWidgets import QApplication, QMessageBox

    from amdockvs.project.strata_store import StrataMoleculeStore
    from amdockvs.ui.tools.molecules import filter as filter_ui

    app = QApplication.instance() or QApplication([])
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    library = tmp_path / "lib.smi"
    library.write_text("CCO pass\nCCCC fail\nCC outside\n")
    rt = AMDockVSRuntime()
    rt.create_project(name="filter", folder=tmp_path / "project")
    try:
        rt.wait_for_jobs(rt.loader.shard_ligands([library], executor_name="thread"), timeout_s=300)
        store = StrataMoleculeStore(rt.workspace.project_db)
        ids = {m.name: m.id for m in store.iter_records()}
        target = rt.molecules.create_set([ids["pass"], ids["fail"]], name="target")
        store.update([{"id": ids["pass"], "mw": 200.0}])
        widget = filter_ui.MoleculeFilterWidget(runtime=rt)
        assert widget.persist_descriptors.isChecked()
        widget.persist_descriptors.setChecked(persist)
        widget.target_scope_combo.setCurrentIndex(widget.target_scope_combo.findData("specific_set"))
        widget.set_combo.setCurrentIndex(widget.set_combo.findData(target.id))
        for i, field in enumerate((SmallMoleculeFilterField.N_ATOMS, SmallMoleculeFilterField.MW,
                                   SmallMoleculeFilterField.PAINS_MATCHES)):
            widget.small_molecule_rules_widget.add_rule()
            row = widget.small_molecule_rules_widget._rows_layout.itemAt(i).widget()
            row.field_combo.setCurrentIndex(row.field_combo.findData(field))
            if field == SmallMoleculeFilterField.N_ATOMS:
                row.int_value.setValue(4)
            elif field == SmallMoleculeFilterField.MW:
                row.double_value.setValue(500.0)
        monkeypatch.setattr(filter_ui, "run_async", lambda work, done, **_kwargs: done(work()))
        prompts = []
        choice = QMessageBox.Cancel

        def confirm(_parent, title, *_):
            prompts.append(title)
            return choice

        monkeypatch.setattr(QMessageBox, "question", confirm)
        monkeypatch.setattr(QMessageBox, "critical", lambda _parent, _title, message: pytest.fail(message))

        widget.preview_button.click()
        assert prompts == []
        _, saved, counts = widget._displayed_preview
        assert counts["matched"] == counts["nonmatched"] == 1
        # n_atoms comes from the import (2026-12-05): "fail" fails it before PAINS is computed.
        assert counts["computed"] == 1 and counts["persisted"] == (1 if persist else 0)
        assert saved.progress()["percent"] == 100
        assert "Matched 1" in widget.summary_label.text()
        assert [rt.molecules.get(ids[name]).n_atoms for name in ("pass", "fail", "outside")] == [3, 4, 2]
        assert rt.molecules.get(ids["pass"]).mw == 200.0
        assert rt.molecules.get(ids["fail"]).pains_matches is None
        assert not rt.molecules.get(ids["fail"]).excluded

        def no_job(*_args, **_kwargs):
            pytest.fail("the same preview should reuse the saved index")

        with monkeypatch.context() as reuse:
            reuse.setattr(rt, "submit_job", no_job)
            widget.preview_button.click()
        assert widget._displayed_preview[1].index == saved.index
        assert saved.index.exists()

        widget.apply_filter_button.click()
        assert prompts == ["Apply Molecule Filter"]
        assert saved.index.exists() and widget.apply_filter_button.isEnabled()
        assert not rt.molecules.get(ids["fail"]).excluded

        choice = QMessageBox.Yes
        widget.apply_filter_button.click()
        assert not rt.molecules.get(ids["pass"]).excluded
        assert rt.molecules.get(ids["fail"]).excluded
        assert rt.molecules.get(ids["fail"]).pains_matches is None
        assert not saved.index.exists()

        # The Apply is one cut in the Cuts list; Re-include undoes it as a whole.
        assert widget.cuts_tree.topLevelItemCount() == 1
        cut = widget.cuts_tree.topLevelItem(0)
        assert cut.text(0).startswith("ui.moltools.filter:enrich ") and cut.text(1) == "1"
        cut.setSelected(True)
        widget.undo_cut_button.click()
        assert prompts[-1] == "Re-include Cut"
        assert not rt.molecules.get(ids["fail"]).excluded
        assert widget.cuts_tree.topLevelItemCount() == 0
        widget.close()
        app.processEvents()
    finally:
        rt.close_project()


def test_filter_reads_legacy_compressed_sidecars_in_bounded_batches(tmp_path, monkeypatch):
    import pyarrow as pa

    from ms_flow.core.data.overlays import ENTITY_SET_KIND, ROLE_OVERRIDE_KIND
    from ms_flow.strata import IdSet, set_role_overrides, write_entity_set

    from amdockvs.project.molecule_scan import molecule_scan, sidecar_batches
    from amdockvs.project.strata_store import MoleculeSetStore

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    rt = AMDockVSRuntime()
    rt.create_project(name="filter-sidecars", folder=tmp_path / "project")
    try:
        db = rt.workspace.project_db
        ids = range(1, 20_001)
        write_entity_set(db, "set:999", ids)
        set_role_overrides(db, {mid: mid % 4 for mid in ids})
        set_id = MoleculeSetStore(db).create_filter_set("new", IdSet.from_ids(ids))
        for kind, key, field in (
            (ENTITY_SET_KIND, "set:999", "entity_id"),
            (ENTITY_SET_KIND, f"set:{set_id}", "entity_id"),
            (ROLE_OVERRIDE_KIND, None, "record_id"),
        ):
            offset = 1
            for batch in sidecar_batches(db, kind, key=key):
                assert batch.num_rows <= 8192
                end = offset + batch.num_rows
                assert batch[field].to_pylist() == list(range(offset, end))
                if kind == ROLE_OVERRIDE_KIND:
                    assert batch["role_mask"].to_pylist() == [mid % 4 for mid in range(offset, end)]
                offset = end
            assert offset == 20_001
        sample = pa.array([20, 8193, 20_000, 20_001], type=pa.int64())
        with molecule_scan(db, ("id",), roles=True, set_id=999) as (_, overlays):
            assert overlays.members("members", sample).to_pylist() == [20, 8193, 20_000]
            assert overlays(sample, sample.cast(pa.uint64())) == (None, None, {20: 0, 8193: 1, 20_000: 0})
    finally:
        rt.close_project()


@pytest.mark.usefixtures("inline_engine")
def test_filter_preview_merges_jobs_for_disjoint_shards(tmp_path, monkeypatch):
    from threading import Event

    from ms_flow.core.data import container

    from amdockvs.molecules import filter_jobs

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setattr(filter_jobs, "SHARDS_PER_PART", 1)
    library = tmp_path / "lib.smi"
    library.write_text("CCO pass\nOc1ccccc1O fail\nCCO pass_again\n")
    rt = AMDockVSRuntime()
    rt.create_project(name="filter-parts", folder=tmp_path / "project")
    preparing, proceed = Event(), Event()
    prepare = filter_jobs.prepare_preview_scan

    def pause_preparation(*args, **kwargs):
        preparing.set()
        assert proceed.wait(15)
        return prepare(*args, **kwargs)

    monkeypatch.setattr(filter_jobs, "prepare_preview_scan", pause_preparation)
    monkeypatch.setattr(filter_jobs.nvmolkit, "probe", lambda: False)
    try:
        rt.wait_for_jobs(rt.loader.shard_ligands([library], shard_size=1, executor_name="thread"), timeout_s=300)
        scope = rt.molecules.select(role="ligand")
        criteria = SmallMoleculeFilterCriteria(rules=(SmallMoleculeFilterRule(
            field=SmallMoleculeFilterField.PAINS_MATCHES, operator=SmallMoleculeFilterOperator.IS_EMPTY,
        ),))
        preview, job = rt.molecules.submit_filter_preview(scope, criteria)
        assert preparing.wait(15)
        queued = next(row for row in rt.workspace.jobs() if row.key == job)
        assert queued.chunks_total == 3 and queued.chunks_done == 0
        assert rt.measure_job(job)["estimate_from_items"] is True
        proceed.set()
        status = rt.wait_for_job(job)
        assert status.status == "completed", status.error
        snapshot = next(row for row in rt.workspace.jobs() if row.key == job)
        assert snapshot.chunks_done == snapshot.chunks_total == 3
        assert preview.measured_items() == (3, 3)
        assert preview.summary() == {"scanned": 3, "matched": 2, "nonmatched": 1, "computed": 3,
                                     "evaluable": 3, "skipped": 0, "persisted": 3}
        info, shards = container.read_index(preview.index)
        assert sorted((row["base_id"], json.loads(row["meta"])["visited"]) for row in shards) == [(0, 1), (1, 1), (2, 1)]
        assert sorted(container.read_table(preview.index, info, shards)["verdict"].to_pylist()) == [0, 1, 1]
        assert not list(preview.directory.rglob("*.db"))
        assert not list(preview.directory.glob("work-*"))
        reused, new_job = rt.molecules.submit_filter_preview(scope, criteria)
        assert new_job is None and reused.index == preview.index
        monkeypatch.setattr(rt, "run_destinations", lambda _job: [])
        with pytest.raises(RuntimeError, match="Start a local executor"):
            rt.molecules.submit_filter_preview(scope, criteria, reuse=False)
    finally:
        proceed.set()
        rt.close_project()


def test_filter_preview_short_circuits_atom_count_and_ro5_before_pains(tmp_path, monkeypatch):
    from ms_flow.core.data import container

    from amdockvs.project.strata_store import StrataMoleculeStore

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    library = tmp_path / "lib.smi"
    library.write_text(f"{'C' * 26} atom_count\n{'C' * 20} ro5\nOc1ccccc1O pains\nCCO pass\n")
    rt = AMDockVSRuntime()
    rt.create_project(name="filter-order", folder=tmp_path / "project")
    try:
        rt.wait_for_jobs(rt.loader.shard_ligands([library], executor_name="thread"), timeout_s=300)
        store = StrataMoleculeStore(rt.workspace.project_db)
        ids = {m.name: m.id for m in store.iter_records()}
        ids["known_fail"], ids["unreadable"] = store.append([
            {"name": "known_fail", "n_atoms": 25}, {"name": "unreadable", "n_atoms": 0},
        ])
        criteria = SmallMoleculeFilterCriteria(rules=(
            SmallMoleculeFilterRule(SmallMoleculeFilterField.PAINS_MATCHES, SmallMoleculeFilterOperator.IS_EMPTY),
            SmallMoleculeFilterRule(SmallMoleculeFilterField.RO5_VIOLATIONS, SmallMoleculeFilterOperator.IS_EMPTY),
            SmallMoleculeFilterRule(SmallMoleculeFilterField.N_ATOMS, SmallMoleculeFilterOperator.LT, 25),
        ))
        preview, job = rt.molecules.submit_filter_preview(rt.molecules.select(), criteria)
        status = rt.wait_for_job(job)
        assert status.status == "completed", status.error
        assert rt.workspace.origin(job)["params"]["ipc_results"] is True
        # n_atoms comes from the import (2026-12-05): "atom_count" fails on it, nothing computed.
        assert preview.summary() == {"scanned": 6, "matched": 1, "nonmatched": 4, "computed": 3,
                                     "evaluable": 5, "skipped": 1, "persisted": 3}
        info, shards = container.read_index(preview.index)
        table = container.read_table(preview.index, info, shards, ["id", "properties"])
        computed = {mid: {k: v for k, v in props.items() if v is not None}
                    for mid, props in zip(table["id"].to_pylist(), table["properties"].to_pylist()) if props is not None}
        assert ids["atom_count"] not in computed
        assert set(computed[ids["ro5"]]) == {"mw", "logp", "hbd", "hba"}
        assert computed[ids["pains"]]["pains_matches_json"] != "[]"
        assert computed[ids["pass"]]["pains_matches_json"] == "[]"
        assert set(computed) == {ids[name] for name in ("ro5", "pains", "pass")}

        job = rt.molecules.submit_filter_application(preview, action="enrich", reason="filter test")
        status = rt.wait_for_job(job)
        assert status.status == "completed", status.error
        assert {name for name, mid in ids.items() if rt.molecules.get(mid).excluded} == {
            "atom_count", "ro5", "pains", "known_fail",
        }
    finally:
        rt.close_project()


def test_gpu_pains_failure_finishes_the_same_part_on_cpu(monkeypatch):
    import pyarrow as pa
    from rdkit import Chem
    from ms_flow.core.data import container

    from amdockvs.molecules.filter_index import PREPARED_SCHEMA
    from amdockvs.molecules.filter_tasks import _finish_pains, nvmolkit

    table = pa.Table.from_pylist([
        {"id": 1, "verdict": 1, "graph": Chem.MolFromSmiles("CCO").ToBinary()},
        {"id": 2, "verdict": 1, "graph": Chem.MolFromSmiles("Oc1ccccc1O").ToBinary()},
        {"id": 3, "verdict": -1, "graph": Chem.MolFromSmiles("Oc1ccccc1O").ToBinary()},
    ], schema=PREPARED_SCHEMA)
    monkeypatch.setattr(nvmolkit, "pains_alerts", lambda _graphs: None)
    meta = {"visited": 3, "scanned": 3, "matched": 0, "nonmatched": 0, "computed": 0}
    result = _finish_pains({"pains_parts": [({"base_id": 7, "meta": json.dumps(meta)}, container.pack_table(table))],
                            "use_gpu": True, "pains_ops": [SmallMoleculeFilterOperator.IS_EMPTY]}, lambda _: None)
    attrs, _ = result["finished"][0]
    assert attrs["base_id"] == 7
    meta = json.loads(attrs["meta"])
    assert (meta["pains_backend"], meta["matched"], meta["nonmatched"], meta["computed"]) == ("RDKit", 1, 2, 3)


def test_filter_can_apply_a_saved_sqlite_preview(tmp_path, monkeypatch):
    import sqlite3
    from contextlib import closing

    from amdockvs.molecules.api import scope_payload
    from amdockvs.molecules.filter_jobs import FilterPreview
    from amdockvs.project.strata_store import StrataMoleculeStore

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    rt = AMDockVSRuntime()
    rt.create_project(name="legacy-filter", folder=tmp_path / "project")
    try:
        store = StrataMoleculeStore(rt.workspace.project_db)
        mid, = store.append([{"name": "fail", "n_atoms": 5}])
        scope = rt.molecules.select()
        criteria = SmallMoleculeFilterCriteria(rules=(SmallMoleculeFilterRule(
            SmallMoleculeFilterField.N_ATOMS, SmallMoleculeFilterOperator.LT, 4,
        ),))
        preview = FilterPreview(store.db, scope=scope_payload(scope), criteria=criteria.to_mapping(),
                                exclusion_reason_prefix="", persist_descriptors=True, compute_missing=True)
        preview.begin()
        legacy = preview.directory / "outcomes.db"
        with closing(sqlite3.connect(legacy)) as db, db:
            db.executescript("CREATE TABLE failed (id INTEGER PRIMARY KEY);"
                             "CREATE TABLE computed (id INTEGER PRIMARY KEY, payload INTEGER, properties TEXT);")
            db.execute("INSERT INTO failed VALUES (?)", (mid,))
        (preview.directory / "summary.json").write_text('{"nonmatched": 1}')
        reused, job = rt.molecules.submit_filter_preview(scope, criteria)
        assert job is None and reused.index == legacy
        status = rt.wait_for_job(rt.molecules.submit_filter_application(reused, action="enrich"))
        assert status.status == "completed", status.error
        assert reused.applied() == (0, 1)
        assert rt.molecules.get(mid).excluded
    finally:
        rt.close_project()


def test_filter_jobs_apply_only_the_confirmed_index_and_preserve_newer_changes(tmp_path, monkeypatch):
    from ms_flow.core.data import container
    from ms_flow.core.data.overlays import DeltaCollection

    from amdockvs.project.strata_store import StrataMoleculeStore

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    rt = AMDockVSRuntime()
    rt.create_project(name="filter-index", folder=tmp_path / "project")
    try:
        store = StrataMoleculeStore(rt.workspace.project_db)
        passed, failed, changed, unknown, manual = store.append([
            {"name": "pass", "n_atoms": 3, "mw": 100.0},
            {"name": "fail", "n_atoms": 5, "mw": 150.0},
            {"name": "changed", "n_atoms": 6},
            {"name": "unknown", "n_atoms": 0},
            {"name": "manual", "n_atoms": 3, "excluded": True, "exclusion_reason": "manual"},
        ])
        criteria = SmallMoleculeFilterCriteria(rules=(SmallMoleculeFilterRule(
            field=SmallMoleculeFilterField.N_ATOMS, operator=SmallMoleculeFilterOperator.LT, value=4,
        ),))
        scope = rt.molecules.select(excluded=False, in_set=False)
        read_latest = DeltaCollection.read_latest

        def keyed_only(self, **kwargs):
            if self.name == "molecule_state":
                assert kwargs.get("filters"), "the filter must not hydrate all molecule states"
            return read_latest(self, **kwargs)

        def whole_table(*_args, **_kwargs):
            pytest.fail("the filter must not hydrate the whole molecule table")

        monkeypatch.setattr(DeltaCollection, "read_latest", keyed_only)
        monkeypatch.setattr(StrataMoleculeStore, "table", whole_table)

        preview, job = rt.molecules.submit_filter_preview(scope, criteria, compute_missing=False, reuse=False)
        status = rt.wait_for_job(job)
        assert status.status == "completed", status.error
        assert preview.summary() == {"scanned": 4, "evaluable": 3, "matched": 1, "nonmatched": 2, "skipped": 1}
        info, shards = container.read_index(preview.index)
        table = container.read_table(preview.index, info, shards, ["id", "verdict"])
        assert dict(zip(table["id"].to_pylist(), table["verdict"].to_pylist())) == {passed: 1, failed: 0, changed: 0}
        assert not rt.molecules.get(failed).excluded

        store.update([{"id": failed, "mw": 160.0}, {"id": changed, "n_atoms": 3}, {"id": unknown, "n_atoms": 8}])
        job = rt.molecules.submit_filter_application(
            preview, action="enrich", reason="ui.moltools.filter:enrich",
        )
        status = rt.wait_for_job(job)
        assert status.status == "completed", status.error
        assert preview.applied() == (0, 1)
        assert rt.molecules.get(failed).excluded and rt.molecules.get(failed).mw == 160.0
        assert not rt.molecules.get(changed).excluded and not rt.molecules.get(unknown).excluded
        preview.discard()
        assert not preview.index.exists()

        tagged, set_id = rt.molecules.apply_filter(scope, criteria, action="tag", set_name="passes")
        assert tagged == 2
        from amdockvs.project.sets import list_molecule_set_ids

        assert list_molecule_set_ids(rt.workspace.project_db, set_id) == [passed, changed]
        assert rt.molecules.evaluate_filter(scope, criteria)["matched"] == 0

        criteria = SmallMoleculeFilterCriteria(rules=(SmallMoleculeFilterRule(
            field=SmallMoleculeFilterField.N_ATOMS, operator=SmallMoleculeFilterOperator.GTE, value=3,
        ),))
        assert rt.molecules.apply_filter(
            rt.molecules.select(excluded=True), criteria, action="recover", exclusion_reason_prefix="ui.moltools.filter",
        ) == (1, 0)
        assert not rt.molecules.get(failed).excluded and rt.molecules.get(manual).excluded
    finally:
        rt.close_project()
