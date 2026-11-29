from __future__ import annotations

from time import monotonic

import pytest

from amdockvs.io.shards import split_shard_key
from amdockvs.molecules.storage import ShardStore


@pytest.fixture
def library(tmp_path, monkeypatch):
    from amdockvs.runtime import AMDockVSRuntime

    for key in ("HOME", "MOLSUITE_HOME", "AMDOCK_HOME"):
        monkeypatch.setenv(key, str(tmp_path / key))
    monkeypatch.setenv("AMDOCK_OFFLINE", "1")
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="browse", folder=tmp_path / "project")
        first = tmp_path / "first.smi"
        first.write_text("CCO Zebra\nCCCC\nCC Alpha\n")
        second = tmp_path / "second.smi"
        second.write_text("CCN Beta\nCCCCC Delta\n")
        jobs = runtime.loader.shard_ligands(
            [str(first), str(second)], executor_name="thread", shard_size=2)
        states = runtime.wait_for_jobs(list(jobs), timeout_s=60)
        assert all(str(state.status).endswith("completed") for state in states.values()), states
        yield runtime
    finally:
        runtime.shutdown()


def test_ipc_pages_keep_import_identity_and_exclusions(library):
    from ms_flow.core.data import catalog

    index = library.shards.molecule_index()
    rows = index.page(0, 10)
    assert index.total == 5
    assert {row.name for row in rows} == {"Zebra", "first_1", "Alpha", "Beta", "Delta"}
    assert len({row.id for row in rows}) == 5
    assert index.page(1, 3) == rows[1:4]
    assert index.page(4, 256) == rows[4:]
    assert index.page(5, 256) == []
    assert all(row.format == "smiles" and row.structure[1] == "smi" for row in rows)
    assert all(row.source.endswith(("/first.smi", "/second.smi")) for row in rows)

    store = ShardStore(library.workspace.project_db)
    zebra = next(row for row in rows if row.name == "Zebra")
    store.exclude([zebra.id], reason="test")
    filtered = library.shards.molecule_index()
    assert filtered.total == 4
    assert filtered.page(0, 256) == [row for row in rows if row.id != zebra.id]
    batch, _ = split_shard_key(zebra.id)
    shard = next(row for row in store.iter_rows(catalog.shard_spec(scope=batch), whole=True)
                 if row["base_id"] == 0)
    file_index = library.shards.molecule_index(file_id=shard["file_id"])
    assert zebra.id not in {row.id for row in file_index.page(0, 256)}
    assert file_index.total > 0
    project_db = library.workspace.project_db
    generation = catalog.create_generation(project_db, step="test", folder=library.active_context.path)
    catalog.activate_generation(project_db, generation, keep_previous=True)
    assert library.shards.molecule_index().total == 0
    assert library.shards.molecule_index(file_id=shard["file_id"]).page(0, 256) == file_index.page(0, 256)


@pytest.mark.ui
def test_browse_table_loads_and_searches_shard_rows(library, monkeypatch):
    from PySide6.QtCore import QEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication
    from ms_components.ms_table import FilterOperator

    from amdockvs.ui.catalog import shard_molecules
    from amdockvs.ui.common.async_query import drain_async_reads

    app = QApplication.instance() or QApplication(["amdockvs-shard-browser-test"])

    def wait_until(condition):
        deadline = monotonic() + 5
        while not condition() and monotonic() < deadline:
            QTest.qWait(5)
        assert condition()

    widget = shard_molecules.ShardMoleculesWidget(runtime=library)
    widget.table._builder.set_page_size(2)
    model = widget.table.view.model()
    name = widget.table._config.column_by_field("name")
    monkeypatch.setattr("amdockvs.ui.catalog.common._depict", lambda *args, **kwargs: "")
    try:
        widget.resize(800, 200)
        widget.show()
        widget.set_file(None)
        wait_until(lambda: widget.table.record_total == 5)
        assert name.searchable and name.filterable and name.sortable
        widget.table._apply_column_search("name", "alp")
        wait_until(lambda: widget.table.record_total == 1)
        assert model.get_raw_object(0).name == "Alpha"
        widget.table._apply_column_filter("source", FilterOperator.EQ, str(library.active_context.path))
        wait_until(lambda: widget.table.record_total == 0)
        widget.table.clear_filters()
        wait_until(lambda: widget.table.record_total == 5)
        widget.table._handle_sort(name, additive=False)
        wait_until(lambda: model.get_raw_object(0) and model.get_raw_object(0).name == "Alpha")
        widget.table.view.verticalScrollBar().setValue(4)
        wait_until(lambda: model.get_raw_object(4) and model.get_raw_object(4).name == "first_1")
        widget.table.view.verticalScrollBar().setValue(0)
        wait_until(lambda: model.get_raw_object(0) and model.get_raw_object(0).name == "Alpha")

        monkeypatch.setattr(shard_molecules, "QUERY_ROW_LIMIT", 4)
        widget.refresh()
        wait_until(lambda: widget.table.record_total == 5 and not name.searchable)
        assert not name.filterable and not name.sortable
        assert "at most 4" in widget._status.text()
    finally:
        widget.close()
        widget.deleteLater()
        app.sendPostedEvents(None, QEvent.DeferredDelete)
        drain_async_reads()
        app.processEvents()


@pytest.mark.ui
def test_shards_opens_the_library_and_selected_container(library, monkeypatch):
    from PySide6.QtCore import QEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.common.async_query import drain_async_reads
    from amdockvs.ui.main_window import AMDockVSMainWindow
    from amdockvs.ui.view_ids import SHARDS_VIEW_ID, SHARD_MOLECULES_VIEW_ID

    app = QApplication.instance() or QApplication(["amdockvs-shards-entry-test"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    monkeypatch.setattr("amdockvs.ui.catalog.common._depict", lambda *args, **kwargs: "")
    window = AMDockVSMainWindow(runtime=library)
    try:
        window.show()
        inventory = window.open_or_focus_view(SHARDS_VIEW_ID)
        container = inventory.table.view.model().get_raw_object(0)
        assert container.n_active == 5
        inventory.table._config.toolbar_left[0].on_click([])
        browser = window.central_widget.open_view(SHARD_MOLECULES_VIEW_ID)
        assert browser is not None
        deadline = monotonic() + 5
        while browser.table.record_total != 5 and monotonic() < deadline:
            QTest.qWait(5)
        assert browser.table.record_total == 5
        assert browser._status.text() == "All local source containers"
        inventory.table.row_double_clicked.emit(container)
        while not browser._status.text().startswith("Container #") and monotonic() < deadline:
            QTest.qWait(5)
        assert browser._status.text() == f"Container #{container.id}"
    finally:
        window.close()
        window.deleteLater()
        app.sendPostedEvents(None, QEvent.DeferredDelete)
        drain_async_reads()
        app.processEvents()
