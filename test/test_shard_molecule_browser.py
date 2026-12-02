from __future__ import annotations

from pathlib import Path
from time import monotonic

import pytest

from ms_flow.core.data import catalog
from amdockvs.molecules.storage import ShardStore


@pytest.fixture(params=[False, True], ids=["ipc", "strata"])
def library(tmp_path, monkeypatch, request):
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
        def import_file(path):
            jobs = runtime.loader.shard_ligands([str(path)], executor_name="thread", shard_size=2,
                                                strata=request.param)
            states = runtime.wait_for_jobs(jobs, timeout_s=60)
            assert all(str(state.status).endswith("completed") for state in states.values()), states

        import_file(first)
        project_db = runtime.workspace.project_db
        (container,) = catalog.files(project_db)
        catalog.seal(project_db, container["id"])
        import_file(second)
        yield runtime
    finally:
        runtime.shutdown()


def test_ipc_pages_keep_import_identity_and_exclusions(library):
    project_db = library.workspace.project_db
    first, second = catalog.files(project_db)
    index = library.shards.molecule_index()
    rows = index.page(0, 10)
    assert index.total == 5
    assert {row.name for row in rows} == {"Zebra", "first_1", "Alpha", "Beta", "Delta"}
    from ms_flow.strata import is_entity_id, unpack_entity_id

    assert len({row.id for row in rows}) == 5
    assert len({row.entity_id for row in rows}) == 5
    assert all(is_entity_id(row.entity_id) and row.display_id == row.entity_id for row in rows)
    assert all(
        unpack_entity_id(row.entity_id) == (row.container_id, row.shard_index, row.row_index)
        for row in rows
    )
    assert all(index.by_entity_id(row.entity_id) == row for row in rows)
    if rows[0].strata_id is not None:
        assert [row.strata_id for row in rows] == [1, 2, 3, 4, 5]
        assert all(index.by_strata_id(row.strata_id) == row for row in rows)
    else:
        assert index.by_strata_id(1) is None
    assert index.page(1, 3) == rows[1:4]
    boundary_page = index.page(2, 2)
    assert [(row.container_id, row.shard_index) for row in boundary_page] == [
        (first["id"], 1), (second["id"], 0),
    ]
    assert index.page(4, 256) == rows[4:]
    assert index.page(5, 256) == []
    assert all(row.format == "smiles" and row.structure[1] == "smi" for row in rows)
    assert all(row.source.endswith(("/first.smi", "/second.smi")) for row in rows)

    store = ShardStore(project_db)
    zebra = next(row for row in rows if row.name == "Zebra")
    store.exclude([zebra.id], reason="test")
    (cut,) = (Path(library.active_context.path) / "exclusions").iterdir()
    assert cut.suffix == ".arrow"
    filtered = library.shards.molecule_index()
    assert filtered.by_strata_id(1) is None
    assert filtered.by_entity_id(zebra.entity_id) is None
    assert all(filtered.by_entity_id(row.entity_id) == row for row in rows if row.id != zebra.id)
    assert filtered.total == 4
    assert filtered.page(0, 256) == [row for row in rows if row.id != zebra.id]
    assert filtered.page(1, 2) == boundary_page
    generation = catalog.create_generation(project_db, step="test", folder=library.active_context.path)
    catalog.activate_generation(project_db, generation, keep_previous=True)
    assert library.shards.molecule_index().total == 0


def test_open_reads_only_counts_and_pages_open_their_containers(library, monkeypatch):
    db = library.workspace.project_db
    first, second = list(catalog.files(db))
    original = catalog.shards
    opened = []

    def read(project, spec, **options):
        opened.append(spec.filters["id"])
        return original(project, spec, **options)

    monkeypatch.setattr(catalog, "shards", read)
    index = library.shards.molecule_index()
    assert index.total == 5 and opened == []
    assert index.page(4, 1)[0].name == "Delta"
    assert opened == [second["id"]]
    assert [row.name for row in index.page(2, 2)] == ["Alpha", "Beta"]
    assert opened == [second["id"], first["id"]]


@pytest.mark.ui
def test_browse_table_loads_and_searches_shard_rows(library, monkeypatch):
    from PySide6.QtCore import QEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication
    from ms_components.ms_table import FilterOperator

    from amdockvs.ui.catalog import strata_molecules
    from amdockvs.ui.catalog.ligands import LigandWidget
    from amdockvs.ui.common.async_query import drain_async_reads

    app = QApplication.instance() or QApplication(["amdockvs-shard-browser-test"])

    def wait_until(condition):
        deadline = monotonic() + 5
        while not condition() and monotonic() < deadline:
            QTest.qWait(5)
        assert condition()

    widget = LigandWidget(runtime=library)
    widget.table._builder.set_page_size(2)
    model = widget.table._model  # full-table rows; the view itself shows a viewport-sized model
    name = widget.table._config.column_by_field("name")
    monkeypatch.setattr("amdockvs.ui.catalog.common._depict", lambda *args, **kwargs: "")
    try:
        widget.resize(800, 200)
        widget.show()
        wait_until(lambda: widget.table.record_total == 5)
        wait_until(lambda: model.get_raw_object(0) is not None)
        assert model.get_row_data(0)["id"] == model.get_raw_object(0).display_id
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

        monkeypatch.setattr(strata_molecules, "QUERY_ROW_LIMIT", 4)
        widget.refresh()
        wait_until(lambda: widget.table.record_total == 5 and not name.searchable)
        assert not name.filterable and not name.sortable
        assert "up to 4" in widget.table.toolTip()
        first, second = catalog.files(library.workspace.project_db)
        widget.table.view.verticalScrollBar().setValue(3)
        wait_until(lambda: model.get_raw_object(3) is not None)
        assert model.get_row_data(2)["container_id"] == first["id"]
        assert model.get_row_data(2)["shard_index"] == 1
        assert model.get_row_data(3)["container_id"] == second["id"]
        assert model.get_row_data(3)["shard_index"] == 0
    finally:
        widget.close()
        widget.deleteLater()
        app.sendPostedEvents(None, QEvent.DeferredDelete)
        drain_async_reads()
        app.processEvents()


@pytest.mark.ui
def test_the_library_opens_directly_in_a_sharded_project(library, monkeypatch):
    from PySide6.QtCore import QEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.common.async_query import drain_async_reads
    from amdockvs.ui.main_window import AMDockVSMainWindow
    from amdockvs.ui.view_ids import LIGANDS_VIEW_ID

    app = QApplication.instance() or QApplication(["amdockvs-shards-entry-test"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    monkeypatch.setattr("amdockvs.ui.catalog.common._depict", lambda *args, **kwargs: "")
    window = AMDockVSMainWindow(runtime=library)
    try:
        window.show()
        browser = window.central_widget.open_view(LIGANDS_VIEW_ID)
        assert browser is not None
        assert window.central_widget.current_view_id() == LIGANDS_VIEW_ID
        deadline = monotonic() + 5
        while browser.table.record_total != 5 and monotonic() < deadline:
            QTest.qWait(5)
        assert browser.table.record_total == 5
        assert "shard_molecules" not in window.views.catalog_actions
        action = window.views.catalog_actions[LIGANDS_VIEW_ID]
        assert action.isVisible()
        action.trigger()
        assert window.central_widget.open_view(LIGANDS_VIEW_ID) is None
        action.trigger()
        assert window.central_widget.current_view_id() == LIGANDS_VIEW_ID
    finally:
        window.close()
        window.deleteLater()
        app.sendPostedEvents(None, QEvent.DeferredDelete)
        drain_async_reads()
        app.processEvents()


@pytest.mark.ui
def test_ligands_table_pages_from_catalog_references_into_the_library(library, tmp_path, monkeypatch):
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.catalog.ligands import LigandWidget
    from amdockvs.ui.common.async_query import drain_async_reads

    reference = tmp_path / "reference.smi"
    reference.write_text("CCO Reference\n", encoding="utf-8")
    jobs = library.loader.load_ligands([reference], primary_context="reference", executor_name="thread")
    assert all(job.status == "completed" for job in library.wait_for_jobs(jobs).values())
    app = QApplication.instance() or QApplication(["amdockvs-mixed-ligands-test"])
    monkeypatch.setattr("amdockvs.ui.catalog.common._depict", lambda *args, **kwargs: "")
    widget = LigandWidget(runtime=library)
    widget.table._builder.set_page_size(2)
    model = widget.table._model  # full-table rows; the view itself shows a viewport-sized model

    def wait_for_row(row_number):
        deadline = monotonic() + 5
        while model.get_raw_object(row_number) is None and monotonic() < deadline:
            QTest.qWait(5)
        return model.get_raw_object(row_number)

    try:
        widget.resize(900, 200)
        widget.show()
        assert wait_for_row(0).name == "Reference"
        assert wait_for_row(1).name == "Zebra"
        assert widget.table.record_total == 6
        widget.table.view.verticalScrollBar().setValue(5)
        last = wait_for_row(5)
        assert last.name == "Delta"
        assert model.headerData(5, Qt.Vertical) == "6"
        assert model.get_row_data(5)["id"] == last.display_id
    finally:
        widget.close()
        widget.deleteLater()
        app.sendPostedEvents(None, QEvent.DeferredDelete)
        drain_async_reads()
        app.processEvents()
