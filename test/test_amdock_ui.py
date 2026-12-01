import shutil
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, "//src")

# pydantic BEFORE PySide6: shiboken's feature loader trips pydantic's lazy migration shim
# otherwise, and the module fails to import (see test_ui_job_feedback).
from amdockvs.runtime import AMDockVSRuntime

pytest.importorskip("PySide6")
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QDockWidget, QMainWindow, QToolButton, QWidget

from amdockvs.ui.main_window import AMDockVSMainWindow
from amdockvs.ui.shell.job_feedback import JobFeedbackController
from amdockvs.ui.shell.projects import ApplicationWidget, ProjectsWidget
from amdockvs.ui.catalog.activity import LigandActivityWidget
from amdockvs.ui.catalog.results import ComplexWidget
from amdockvs.ui.tools.docking import DockingStudioWidget, PrepStatusView
from amdockvs.ui.tools.binding_sites.detection import (
    P2RANK_SCORE_COLORS,
    _score_palette_indices,
)
from amdockvs.ui.catalog.molecules import MoleculeWidget
from amdockvs.ui.catalog.ligands import LigandWidget, _create_ligand_set
from amdockvs.ui.registry import STANDING_DATA_VIEWS, TOOL_VIEW_IDS, TOOLS
from amdockvs.ui.view_ids import (
    COMPLEX_PAIRS_VIEW_ID,
    BUILD_ID,
    COMPLEXES_VIEW_ID,
    DOCKING_VIEW_ID,
    LIGANDS_VIEW_ID,
    LIGAND_ACTIVITY_VIEW_ID,
    MOLECULES_VIEW_ID,
    OFFTARGET_VIEW_ID,
    PREP_STATUS_VIEW_ID,
    RECEPTOR_VIEW_ID,
    REDOCKING_VIEW_ID,
    SHARDS_VIEW_ID,
)


def _patch_fake_home(monkeypatch, fake_home: Path):
    monkeypatch.setenv("HOME", str(fake_home))


def test_p2rank_score_palette_is_ordered_and_distinct_for_ten_sites():
    scores = [9.8, 1.2, 7.4, 4.1, 8.6, 2.3, 6.2, 3.5, 5.0, 0.4]
    indices = _score_palette_indices(scores)

    assert len(P2RANK_SCORE_COLORS) == 10
    assert len(set(indices)) == 10
    assert [
        indices[index]
        for index in sorted(range(len(scores)), key=lambda item: scores[item])
    ] == list(range(10))


def test_2d_diagram_and_pymol_are_split_evenly_when_both_are_visible():
    app = QApplication.instance() or QApplication(["amdockvs-dock-sizing-test"])
    window = QMainWindow()
    window.resize(900, 800)
    window.setCentralWidget(QWidget())
    pymol = QDockWidget("PyMOL", window)
    diagram = QDockWidget("2D Interactions", window)
    pymol.setWidget(QWidget())
    diagram.setWidget(QWidget())
    window.addDockWidget(Qt.RightDockWidgetArea, pymol)
    window.splitDockWidget(pymol, diagram, Qt.Vertical)
    window.show()
    app.processEvents()
    window.resizeDocks([pymol, diagram], [3, 1], Qt.Vertical)
    app.processEvents()

    window.pymol_dock = pymol
    window.diagram_dock = diagram
    window.qsar_chart_dock = window.qsar_glow_dock = None
    AMDockVSMainWindow._split_viewer_docks_evenly(window)
    app.processEvents()

    assert abs(pymol.height() - diagram.height()) <= 2
    window.close()


def test_viewer_docks_are_disabled_on_views_that_cannot_feed_them():
    from types import SimpleNamespace

    from PySide6.QtWidgets import QToolButton

    from amdockvs.ui.view_ids import COMPLEXES_VIEW_ID, QSAR_ANALYSIS_VIEW_ID

    QApplication.instance() or QApplication(["amdockvs-viewer-docks-test"])
    ids = ("diagram", "qsar_chart", "qsar_glow")
    buttons = {dock_id: QToolButton(checkable=True) for dock_id in ids}
    closed = []
    manager = SimpleNamespace(
        buttons=buttons,
        docks={dock_id: QWidget(windowTitle=dock_id) for dock_id in ids},
        toggle=lambda dock_id, on: (closed.append(dock_id), buttons[dock_id].setChecked(on)),
    )
    window = SimpleNamespace(dock_manager=manager)
    buttons["diagram"].setChecked(True)  # the last complex's diagram, still open

    AMDockVSMainWindow._sync_viewer_docks_to_view(window, QSAR_ANALYSIS_VIEW_ID)
    assert closed == ["diagram"]
    assert {i: b.isEnabled() for i, b in buttons.items()} == {"diagram": False, "qsar_chart": True, "qsar_glow": True}
    assert "Docking Results" in buttons["diagram"].toolTip()

    AMDockVSMainWindow._sync_viewer_docks_to_view(window, COMPLEXES_VIEW_ID)
    assert {i: b.isEnabled() for i, b in buttons.items()} == {"diagram": True, "qsar_chart": False, "qsar_glow": False}
    assert buttons["diagram"].toolTip() == "diagram"


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_amdock_ui_smoke_instantiates_without_project(tmp_path, monkeypatch):
    _patch_fake_home(monkeypatch, tmp_path)

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    window = None
    runtime = AMDockVSRuntime()
    try:
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()
        assert window.windowTitle() == "AMDockVS"
        assert window.views.jobs_action.text() == "Jobs"
        assert window.jobs_dialog is None  # built on first open
        theme_menu = window.findChild(QToolButton, "menuBarTheme").menu()
        spectrum = next(action.menu() for action in theme_menu.actions()
                        if action.text() == "Spectrum themes")
        assert [action.text() for action in spectrum.actions()] == ["Light", "Dark"]
        dark = spectrum.actions()[1].menu()
        teal = next(action for action in dark.actions() if action.text() == "Teal")
        teal.trigger()
        from amdockvs.ui.common.theme import saved_theme_name

        assert saved_theme_name() == "spectrum_dark_teal"
        assert app.palette().highlight().color().name() == "#00bda4"
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


def test_projects_widget_registers_amdock_manifest_outside_workspace(tmp_path, monkeypatch):
    _patch_fake_home(monkeypatch, tmp_path)
    monkeypatch.setenv("MS_FLOW_WORKSPACE_ROOT", str(tmp_path))

    app = QApplication.instance() or QApplication(["amdockvs-projects-test"])
    runtime = AMDockVSRuntime()
    widget = ProjectsWidget(runtime=runtime)
    try:
        assert [manifest.app_id for manifest in widget._owned_backend.list_apps()] == ["amdockvs"]
    finally:
        widget.close()
        app.processEvents()
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_amdock_ui_opens_molecule_view_for_active_project(tmp_path, monkeypatch):
    _patch_fake_home(monkeypatch, tmp_path)

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    window = None
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="ui_project", folder=tmp_path / "project", description="ui test")
        window = AMDockVSMainWindow(runtime=runtime)
        # The logo opens the top data toolbar; it is branding, never a click target.
        assert window.views.catalog_toolbar.actions()[0].defaultWidget() is window.views.logo
        assert window.views.logo.testAttribute(Qt.WA_TransparentForMouseEvents)
        window.show()
        app.processEvents()

        if window._app_widget is not None:
            assert isinstance(window._app_widget, ApplicationWidget)
            assert window._app_widget.get_total_projects() >= 1

        snapshot = window.monitor_bridge.refresh_now()
        view = window.central_widget.open_or_focus_view(MOLECULES_VIEW_ID)
        app.processEvents()
        assert view is not None
        assert isinstance(view, MoleculeWidget)
        assert window.windowTitle() == "AMDockVS - ui_project"
        assert snapshot is not None
        assert snapshot.has_project is True
        assert snapshot.project_name == "ui_project"

    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_amdock_ui_jobs_dialog_is_one_window_and_the_indicator_steps_aside(tmp_path, monkeypatch):
    _patch_fake_home(monkeypatch, tmp_path)

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    window = None
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="ui_project", folder=tmp_path / "project", description="ui test")
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()

        window.central_widget.open_or_focus_view(MOLECULES_VIEW_ID)
        tabs = window.central_widget.main_content_tabs.count()
        window.views.jobs_action.trigger()
        app.processEvents()
        dialog = window.jobs_dialog
        # A window, not a tab: the central area is untouched and the indicator steps aside.
        assert dialog is not None and dialog.isVisible() and not dialog.isModal()
        assert window.central_widget.main_content_tabs.count() == tabs
        assert not window._status_bar.jobs_indicator.isVisible()
        assert window.open_jobs_monitor() is dialog  # single instance

        dialog.close()
        app.processEvents()
        # Closed -> the status-bar indicator is back, so a monitor indicator is always visible.
        assert not dialog.isVisible()
        assert window._status_bar.jobs_indicator.isVisible()
        assert window.open_jobs_monitor() is dialog
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_amdock_ui_toolbar_actions_track_open_views(tmp_path, monkeypatch):
    _patch_fake_home(monkeypatch, tmp_path)

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    window = None
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="ui_catalog_sync", folder=tmp_path / "project", description="ui test")
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()

        # Data views are checkable actions in the top toolbar (checked == tab open);
        # tools are checkable buttons in the left bar (checked == mounted in the panel).
        # Ligands/Receptors open by default; Molecules and Docking Studio start closed.
        assert set(window.tools.action_buttons) >= {DOCKING_VIEW_ID}
        # Multi-step studios up top, split by the bar's separator; the rest pinned to the bottom.
        bar = window.dock_manager.left_toolbar
        sections = {"top": bar._top_widget, "middle": bar._middle_widget, "bottom": bar._bottom_widget}
        for tool in TOOLS:
            assert sections[tool.section].isAncestorOf(window.tools.action_buttons[tool.view_id]), tool.title
        assert not bar._separator.isHidden()
        assert set(window.views.catalog_actions) >= {MOLECULES_VIEW_ID, LIGANDS_VIEW_ID}
        assert window.views.catalog_actions[LIGANDS_VIEW_ID].isChecked()
        assert not window.views.catalog_actions[MOLECULES_VIEW_ID].isChecked()

        # A catalog table opens as a central tab and checks its toolbar action.
        window.open_or_focus_view(MOLECULES_VIEW_ID)
        app.processEvents()
        assert window.views.catalog_actions[MOLECULES_VIEW_ID].isChecked()
        assert window.views.catalog_actions[LIGANDS_VIEW_ID].isChecked()

        # A tool (Docking Studio) opens in the LEFT tool panel — not a tab — and presses
        # its own button.
        tabs_before = window.central_widget.main_content_tabs.count()
        window.open_or_focus_view(DOCKING_VIEW_ID)
        app.processEvents()
        assert window.tools.active_tool == DOCKING_VIEW_ID
        assert window.tools_dock.isVisible()
        assert window.central_widget.main_content_tabs.count() == tabs_before  # no tab added
        assert window.tools.action_buttons[DOCKING_VIEW_ID].isChecked()

        # Hiding the tool panel releases the tool's button.
        window.dock_manager.toggle("tools", False)
        app.processEvents()
        assert window.tools.active_tool is None
        assert not window.tools.action_buttons[DOCKING_VIEW_ID].isChecked()

        molecules_index = next(
            index
            for index in range(window.central_widget.main_content_tabs.count())
            if window.central_widget.main_content_tabs.widget(index) is window.central_widget.open_view(MOLECULES_VIEW_ID)
        )
        window.central_widget.on_tab_close(molecules_index)
        app.processEvents()
        assert not window.views.catalog_actions[MOLECULES_VIEW_ID].isChecked()
        assert window.views.catalog_actions[LIGANDS_VIEW_ID].isChecked()

        # Complexes is contextual and ephemeral: Receptors → Show Complexes brings its button,
        # closing the tab takes it away again.
        from amdockvs.ui.catalog.receptors import show_receptor_complexes

        complexes = window.views.catalog_actions[COMPLEX_PAIRS_VIEW_ID]
        assert not complexes.isVisible()
        show_receptor_complexes(window, [SimpleNamespace(id=1, name="rec")])
        app.processEvents()
        assert complexes.isVisible() and complexes.isChecked()
        window.views.on_catalog_clicked(COMPLEX_PAIRS_VIEW_ID)  # current tab: the click closes it
        app.processEvents()
        assert not complexes.isVisible()
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_amdock_ui_opens_selected_project_in_place_when_no_active_project(tmp_path, monkeypatch):
    _patch_fake_home(monkeypatch, tmp_path)

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    runtime = AMDockVSRuntime()
    window = None
    opened: list[str] = []
    asked: list[bool] = []
    refreshed: list[bool] = []
    retitled: list[bool] = []
    try:
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()

        def _fake_open_project(project_id: str):
            opened.append(project_id)
            return SimpleNamespace(id=project_id, name="Selected Project")

        monkeypatch.setattr(runtime, "open_project", _fake_open_project)
        monkeypatch.setattr(
            "amdockvs.ui.main_window.QMessageBox.question",
            lambda *args, **kwargs: asked.append(True),
        )
        monkeypatch.setattr(window.monitor_bridge, "request_refresh", lambda: refreshed.append(True))
        monkeypatch.setattr(window, "_sync_window_title", lambda: retitled.append(True))
        # The faked open_project leaves no project_db behind, and the default views build
        # real tables on it. Routing is what this test is about; the views opening for a real
        # project is covered by test_amdock_ui_domain_views_show_docking_summaries.
        monkeypatch.setattr(window, "_open_default_views", lambda: None)
        window._on_application_project_requested("project-123")
        app.processEvents()

        assert opened == ["project-123"]
        assert asked == []
        assert refreshed == [True]
        assert retitled == [True]
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_amdock_ui_domain_views_show_docking_summaries(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    pytest.importorskip("ms_adtools")
    from amdockvs.core.constants import vina_command
    if not shutil.which(vina_command()):
        pytest.skip("the vina program is not installed")
    _patch_fake_home(monkeypatch, tmp_path)

    from test_amdock_runtime import _make_receptor_pdb, _make_smiles_file

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    runtime = AMDockVSRuntime()
    window = None
    try:
        runtime.create_project(name="ui_domain_project", folder=tmp_path / "ui_domain_project", description="ui domain")
        ligands_file = tmp_path / "ui_domain_ligands.smi"
        receptor_file = tmp_path / "ui_domain_receptor.pdb"
        _make_smiles_file(ligands_file, count=4)
        _make_receptor_pdb(receptor_file)

        load_jobs = runtime.loader.load_ligands([ligands_file], batch_size=2, executor_name="thread")
        load_jobs.extend(runtime.loader.load_receptors([receptor_file], batch_size=2, executor_name="thread"))
        runtime.wait_for_jobs(load_jobs, timeout_s=120)
        descriptor_job = runtime.qsar.compute_descriptors(batch_size=2, executor_name="thread")
        runtime.wait_for_jobs([descriptor_job], timeout_s=120)
        receptor = next(runtime.molecules.stream(runtime.molecules.select(role="receptor", limit=1)))
        runtime.docking.set_grid(
            receptor_id=int(receptor.id or 0),
            center=(12.0, 13.0, 10.0),
            size=(20.0, 20.0, 20.0),
        )
        receptor_set = runtime.molecules.create_set(
            runtime.molecules.select(role="receptor"),
            name="ui_receptor_set",
            kind="snapshot",
        )
        gen3d_job = runtime.chemistry.generate_3d_ligands(batch_size=2, executor_name="thread")
        runtime.wait_for_jobs([gen3d_job], timeout_s=120)
        prep_jobs = [
            runtime.docking.prepare_ligands(batch_size=2, executor_name="thread"),
            runtime.docking.prepare_receptors(batch_size=1, executor_name="thread"),
        ]
        runtime.wait_for_jobs(prep_jobs, timeout_s=120)
        docking_job = runtime.docking.run(receptor_set=receptor_set, batch_size=4, exhaustiveness=1,
                                          executor_name="thread", hit_threshold=100.0, hit_cap=4)
        runtime.wait_for_jobs([docking_job], timeout_s=120)

        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()

        results_view = window.open_complex_results()
        activity_view = window.central_widget.open_or_focus_view(LIGAND_ACTIVITY_VIEW_ID)
        docking_view = window.tools.open_tool(DOCKING_VIEW_ID)  # where a user opens it: the tool panel
        app.processEvents()

        # The domain views open with the right widget types; the underlying docking data
        # (4 ligand-receptor results) is verified via the runtime rather than by asserting on
        # volatile per-widget card/table internals.
        # Results is the pivot host now; the hits table is the page it opens on.
        assert isinstance(results_view.current_page(), ComplexWidget)
        assert isinstance(activity_view, LigandActivityWidget)
        assert isinstance(docking_view, DockingStudioWidget)
        # Run Scope must not be collapsible: a collapsible group box re-shows every child on
        # expand, which stuck the busy overlay's "Loading…" on screen for good.
        assert not hasattr(docking_view.req_box, "toggleCollapsed")

        # Split buttons: body = the primary action, arrow = "Save to workflow".
        for button in (docking_view.prepare_ligands_button,
                       docking_view.prepare_receptor_button,
                       docking_view.run_button):
            assert button.popupMode() == QToolButton.MenuButtonPopup
            assert [a.text() for a in button.menu().actions()] == ["Save to workflow…"]
            assert not button.menu().actions()[0].isEnabled()  # workflows can't chain jobs yet
            assert button.minimumHeight() >= 44 and button.font().bold()  # each step's big CTA

        # The auxiliary prep table follows the step's table.
        docking_view.stepper.set_current_index(2)
        assert window.aux.page_for(PREP_STATUS_VIEW_ID).role == "receptor"
        docking_view.stepper.set_current_index(1)
        assert window.aux.page_for(PREP_STATUS_VIEW_ID).role == "ligand"

        # Run Docking while a preparation launched here still runs is held, not submitted.
        warnings = []
        docking_view._warn = lambda *a: warnings.append(a)
        docking_view.receptor_prep_jobs.follow([("Receptor preparation", "job-x")])
        docking_view.ligand_prep_jobs.follow([("Ligand preparation", "job-y")])
        docking_view._run_docking()
        assert not warnings and not docking_view.run_button.isEnabled()
        # Preview only mirrors the preparations: their Cancel stays on their own steps.
        assert not docking_view.run_bar.is_running
        docking_view.ligand_prep_jobs.on_finished("job-y", "completed")
        assert not docking_view.run_button.isEnabled()  # receptors still going
        docking_view.receptor_prep_jobs.on_finished("job-x", "failed")
        assert docking_view.run_button.isEnabled() and warnings  # failed prep: nothing launched

        # A finished preparation lists the molecules the engine couldn't prepare (now excluded).
        from amdockvs.ui.tools.docking import preparation_panel

        monkeypatch.setattr(preparation_panel, "run_async", lambda fn, on_result, *a, **k: on_result(fn()))
        monkeypatch.setattr(docking_view.runtime.molecules, "excluded_ids", lambda: set())
        monkeypatch.setattr(docking_view.runtime.molecules, "excluded_since", lambda since: [
            (1454, "LIG_1454", "Docking preparation (ad4): Gasteiger charges are NaN")])
        docking_view._follow_prep(docking_view.ligand_prep_jobs, {"vina": "job-z"})
        docking_view.ligand_prep_jobs.on_finished("job-z", "completed")
        assert docking_view.failures_dialog.windowTitle() == "Ligand preparation: 1 molecules failed"
        docking_view.failures_dialog.close()

        # Reopened while a docking runs: the first snapshot re-attaches it to Preview (with Cancel).
        from types import SimpleNamespace

        running = SimpleNamespace(job_id="job-d", name="amdock_docking_job", status="running",
                                  is_terminal=False, chunks_done=214, chunks_total=1802,
                                  chunks_running=4, chunks_failed=0)
        docking_view._reopened = False
        docking_view.on_jobs_snapshot(SimpleNamespace(jobs_active=1, jobs=[running]))
        assert docking_view.stepper.current_index == 3 and docking_view.run_bar.is_running
        assert "Docking - 214 / 1" in docking_view.req_pairs_count.text()
        docking_view._pairs_text("No dockings in scope")  # a count refresh must not clobber it
        assert "214" in docking_view.req_pairs_count.text()
        docking_view.docking_jobs.on_finished("job-d", "canceled")
        assert not docking_view.run_bar.is_running
        docking_view.on_jobs_snapshot(SimpleNamespace(jobs_active=0, jobs=[]))  # idle again

        # Live "prepared / total": polls only while a job runs AND the Run step is up, and a
        # repeated snapshot must not restart the countdown (the bridge ticks every 500 ms).
        timer = docking_view._prep_poll_timer
        starts, real_start = [], timer.start
        timer.start = lambda *a: (starts.append(1), real_start(*a))[1]
        docking_view.stepper.set_current_index(3)
        docking_view.on_jobs_snapshot(SimpleNamespace(jobs_active=1))
        docking_view.on_jobs_snapshot(SimpleNamespace(jobs_active=2))
        assert timer.isActive() and len(starts) == 1
        docking_view.on_jobs_snapshot(SimpleNamespace(jobs_active=0))
        assert not timer.isActive()
        docking_view.on_jobs_snapshot(SimpleNamespace(jobs_active=1))
        docking_view.stepper.set_current_index(0)
        assert not timer.isActive()

        # 2D interaction diagram: its own dock under PyMOL, driven by the same pose selection.
        # It draws the saved JSON or builds it (test_diagram_dock); "Build diagram" stays in
        # Selected Result to rebuild it.
        assert window.dockWidgetArea(window.diagram_dock) == Qt.RightDockWidgetArea
        hit = runtime.docking.top_hits(limit=1)[0]
        window.load_hit_in_pymol(hit, 1)
        # A click computes nothing: the dock asks for Build diagram instead.
        assert window.diagram_dock.view._pages.currentIndex() == 1  # its Build diagram call to action
        assert not hasattr(window.diagram_dock, "render_button")
        hits_page = results_view.current_page()
        assert hits_page.build_diagram_btn.text() == "Build diagram"
        # Interactions are a table: picking a row hands that contact to PyMOL.
        from amdockvs.ui.catalog.results import _table_contact

        picked = []
        monkeypatch.setattr(window.viewer, "show_interaction", lambda hit, contact: picked.append(contact))
        hits_page._selected_hit = hit
        hits_page._show_interactions([_table_contact({"interaction_type": "hydrophobic", "residue": "LYS273:A",
                                                      "distance": 3.6, "geometry": {}})])
        assert hits_page.interactions_table.rowCount() == 1
        hits_page.interactions_table.selectRow(0)
        assert [c.residue_key for c in picked] == ["A:273:LYS"]

        # PyMOL for a docking pose: the receptor is loaded once and only the pose is swapped,
        # but a wiped scene (switching tabs runs cmd.delete("all")) must bring it back instead
        # of trusting a remembered "already loaded" flag.
        class _Cmd:
            def __init__(self):
                self.objects: list[str] = []
            def get_names(self, _kind):
                return list(self.objects)
            def delete(self, name):
                self.objects = [] if name == "all" else [o for o in self.objects if o != name]
            def load_raw(self, _data, _format, name, zoom=-1):
                self.objects.append(name)  # a structure read from the project's volumes
            def create(self, name, _source, _source_state=0, _target_state=0):
                self.objects.append(name)  # one pose copied out as a single-state object
            def __getattr__(self, _name):  # zoom/show/set/color/select: don't care
                return lambda *a, **k: None

        def _loaded(*names):  # the structures are read off the GUI thread: let the result arrive
            deadline = time.monotonic() + 10
            while not all(n in window.pymol_dock.cmd.objects for n in names) and time.monotonic() < deadline:
                app.processEvents()
            return window.pymol_dock.cmd.objects

        window.pymol_dock = SimpleNamespace(cmd=_Cmd(), show=lambda: None)
        window.viewer.load_hit(hit, 1)
        assert _loaded("amdock_result_pose") == [f"receptor_{hit.receptor_id}", "amdock_result_pose"]
        window.pymol_dock.cmd.delete("all")
        window.viewer.load_hit(hit, 1)
        assert f"receptor_{hit.receptor_id}" in _loaded(f"receptor_{hit.receptor_id}", "amdock_result_pose")

        # A results row names its ligand by id only: "Show ligand details" opens a window,
        # "Show in Ligands" opens the catalog on that one row (not as the selection).
        window.show_record("ligand", hit.ligand_id)
        details = window.aux._details_window
        assert details.isVisible() and hit.ligand_name in details.windowTitle()
        window.show_record("receptor", hit.receptor_id, reveal=True)
        app.processEvents()
        receptors = window.central_widget.open_or_focus_view(RECEPTOR_VIEW_ID)
        id_filter = next(f for f in receptors.table._builder.active_filters if f.field == "id")
        assert id_filter.value == [hit.receptor_id]
        assert window.selection.get("receptor") is None

        assert len(runtime.docking.list_results()) == 4
        assert runtime.docking.result_stats().completed_results == 4
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_amdock_ui_failure_message_is_summarized():
    assert JobFeedbackController._summarize_failure_message(
        "prepare_ligands requires ligands with 3D conformers. Missing has_3d for 17 ligand(s). "
        "Run runtime.chemistry.generate_ligand_3d(...) before Vina preparation."
    ) == (
        "17 ligand(s) do not have 3D conformers.\n"
        "Generate 3D coordinates before running ligand preparation."
    )


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_amdock_ui_can_create_ligand_set_from_table_selection(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    from test_amdock_runtime import _make_smiles_file

    _patch_fake_home(monkeypatch, tmp_path)
    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="ui_ligand_sets", folder=tmp_path / "ui_ligand_sets", description="ligand set ui")
        ligands_file = tmp_path / "ligand_sets.smi"
        _make_smiles_file(ligands_file, count=3)
        job_ids = runtime.loader.load_ligands([ligands_file], batch_size=2, executor_name="thread")
        runtime.wait_for_jobs(job_ids, timeout_s=120)

        widget = LigandWidget(runtime=runtime)
        widget.show()
        app.processEvents()
        assert widget.table is not None
        _pump_until(app, lambda: widget.table._model.get_raw_object(0) is not None)
        widget.table._table.selectAll()
        app.processEvents()

        shown_messages: list[str] = []
        monkeypatch.setattr(
            "amdockvs.ui.catalog.strata_molecules.QInputDialog.getText",
            lambda *args, **kwargs: ("selected_ligands", True),
        )
        monkeypatch.setattr(
            "amdockvs.ui.catalog.strata_molecules.QMessageBox.information",
            lambda *args, **kwargs: shown_messages.append(str(args[2] if len(args) > 2 else kwargs.get("text", ""))),
        )
        # The table action passes the selected rows straight in (no view-lookup context).
        _create_ligand_set(runtime, widget.table.get_selected_objects())

        _pump_until(app, lambda: shown_messages)
        assert "Created set #" in shown_messages[-1]
    finally:
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_tool_buttons_are_flat_and_keep_result_views_available(tmp_path, monkeypatch):
    """Left bar = one checkable button per tool; result views remain available after close."""
    from ms_components.ms_dockwidget.widget import Region

    _patch_fake_home(monkeypatch, tmp_path)

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    window = None
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="ui_project", folder=tmp_path / "project", description="ui test")
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()

        tool_ids = set(TOOL_VIEW_IDS)
        # left bar names tools, nothing else: every button is a tool view and vice versa.
        assert tool_ids == set(window.tools.action_buttons)
        assert not any(b.menu() for b in window.tools.action_buttons.values())  # no popups
        assert not window.dock_manager.buttons["tools"].isVisible()  # redundant button gone
        # The auxiliary-zone toggle sits on the left bar too, after the tools, and drives it.
        assert window.aux.action is window.dock_manager.action_buttons["aux_panel"]["button"]
        bottom = window.dock_manager.left_toolbar.layout_for_region(Region.BOTTOM_LEFT)
        widgets = [bottom.itemAt(i).widget() for i in range(bottom.count())]
        line = window.dock_manager.action_separators["aux_panel_line"]["button"]
        assert widgets.index(line) == widgets.index(window.aux.action) - 1  # a line after the tools
        window.aux.action.setChecked(True)
        assert window.central_widget.aux_widget.isVisible()
        window.aux.action.setChecked(False)
        assert not window.central_widget.aux_widget.isVisible()

        # Result views outlive the tool that produced them: reachable with every tool closed.
        standing = {v for group in STANDING_DATA_VIEWS for _l, v, _i in group}
        assert COMPLEXES_VIEW_ID in standing
        # Off-target and redocking are pivots of Docking Results, not entries of their own.
        assert not {OFFTARGET_VIEW_ID, REDOCKING_VIEW_ID} & set(window.views.catalog_actions)
        assert standing <= set(window.views.catalog_actions)

        # Prep Status is not a tab any more: it is the child table of Ligands/Receptors, so
        # it occupies the auxiliary zone (closed until toggled) while Docking is open and hands it back on close.
        assert window.aux.TOOL_AUX_VIEWS[DOCKING_VIEW_ID] == PREP_STATUS_VIEW_ID
        assert PREP_STATUS_VIEW_ID not in window.views.catalog_actions
        assert window.aux.occupant == window.aux.AUX_DETAILS

        window.tools.open_tool(DOCKING_VIEW_ID)
        app.processEvents()
        assert window.tools.active_tool == DOCKING_VIEW_ID
        assert window.tools.action_buttons[DOCKING_VIEW_ID].isChecked()
        assert window.aux.occupant == PREP_STATUS_VIEW_ID
        assert PREP_STATUS_VIEW_ID not in window.views.catalog_actions  # never a tab

        window.tools.on_tool_action(DOCKING_VIEW_ID, False)  # unchecking closes the tool
        app.processEvents()
        assert window.tools.active_tool is None
        assert not window.tools.action_buttons[DOCKING_VIEW_ID].isChecked()
        assert window.aux.occupant == window.aux.AUX_DETAILS  # slot handed back
        assert standing <= set(window.views.catalog_actions)  # results survived the tool closing

        # Tools are kept, not rebuilt: switching away and back finds a tool where it was left.
        studio = window.tools.widgets[DOCKING_VIEW_ID]
        studio.stepper.set_current_index(2)
        # ...and the ligands selected for it are the ones Build opens on.
        id_filter = lambda view_id: next(  # noqa: E731
            (f.value for f in window.central_widget.open_view(view_id).table._builder.active_filters
             if f.field == "id"), None)
        window.selection.set("ligand", [1])
        build = window.tools.open_tool(BUILD_ID)
        app.processEvents()
        assert build.isVisible() and not studio.isVisible()
        assert id_filter(MOLECULES_VIEW_ID) == [1] == id_filter(LIGANDS_VIEW_ID)
        for view_id in (MOLECULES_VIEW_ID, LIGANDS_VIEW_ID):  # ...and the ID column says so
            table = window.central_widget.open_view(view_id).table
            columns = [column.field for column in table._config.visible_columns()]
            id_column = columns.index("id") + (1 if table._config.show_row_numbers else 0)
            assert id_column in table._header._active_filters
        assert window.tools.open_tool(DOCKING_VIEW_ID) is studio
        app.processEvents()
        assert studio.isVisible() and studio.stepper.current_index == 2
        # Build opened Molecules, so it leaves with Build; the studio is back on its step's table.
        assert window.central_widget.open_view(MOLECULES_VIEW_ID) is None
        assert window.central_widget.current_view_id() == RECEPTOR_VIEW_ID
        assert id_filter(LIGANDS_VIEW_ID) == [1]

        # The selection is global and only the user drops it: the status bar shows it wherever
        # they are, and its chip clears it everywhere. On its own step the selection obeys the
        # "left to prepare" filter too: a prepared selection lists nothing, so it reads done.
        chip = window._status_bar.selection_indicators["ligand"]
        assert chip.isVisible() and chip.text() == "Ligands: 1 selected ✕"
        assert not window._status_bar.selection_indicators["receptor"].isVisible()
        studio.stepper.set_current_index(1)
        assert studio._unprepared_clause("ligand") is None  # nothing ready yet: no anti-join
        from payload_seed import seed_payload

        from amdockvs.models import LigandPrep, MoleculeRecord
        from strata_seed import strata_add

        project_db = runtime.workspace.project_db
        prepared = seed_payload(project_db, "REMARK\n", "pdbqt")
        ready = strata_add(project_db, MoleculeRecord(name="ready", is_ligand=True))
        strata_add(project_db, LigandPrep(molecule_id=ready.id, payload_id=prepared))
        assert studio._unprepared_clause("ligand") is not None
        chip.clicked.emit()
        assert window.selection.get("ligand") is None and not chip.isVisible()
        assert id_filter(LIGANDS_VIEW_ID) is None
        assert studio._unprepared_clause("ligand") is not None  # back to "what is left to prepare"
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


def _pump_until(app, condition, timeout_s: float = 30.0) -> None:
    deadline = time.monotonic() + timeout_s
    while not condition() and time.monotonic() < deadline:
        app.processEvents()
        time.sleep(0.01)


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_preparing_ligands_without_3d_offers_to_generate_it(tmp_path, monkeypatch):
    """SMILES ligands have no coordinates. Preparation used to stop there with an API hint; it
    now asks, and one answer generates the 3D and prepares behind it."""
    pytest.importorskip("ms_adtools")
    _patch_fake_home(monkeypatch, tmp_path / "home")
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    window = None
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="no3d", folder=tmp_path / "no3d", description="prepare without 3D")
        smiles = tmp_path / "ligands.smi"
        smiles.write_text("CCO a\nCCN b\n", encoding="utf-8")
        runtime.wait_for_jobs(runtime.loader.load_molecules([smiles], primary_role="ligand", molecule_kind="small_molecule",
                                                            batch_size=4, executor_name="thread"), timeout_s=120)
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        studio = window.tools.open_tool(DOCKING_VIEW_ID)
        studio.stepper.set_current_index(1)
        app.processEvents()

        asked = []
        monkeypatch.setattr(studio, "_ask_missing_3d", lambda count: asked.append(count) or "")
        studio._prepare_ligands()  # cancelled: nothing is submitted, the step stays
        _pump_until(app, lambda: asked)  # the submit runs off the GUI thread
        assert asked == [2] and not studio.ligand_prep_jobs.job_ids and studio.stepper.current_index == 1

        monkeypatch.setattr(studio, "_ask_missing_3d", lambda count: "generate")
        studio._prepare_ligands()
        _pump_until(app, lambda: studio.stepper.current_index == 2)
        job_ids = list(studio.ligand_prep_jobs.job_ids)
        assert len(job_ids) == 2  # the 3D job, then the preparation waiting for it
        runtime.wait_for_jobs(job_ids, timeout_s=180)
        assert [str(runtime.get_job_status(job_id).status).lower().rsplit(".", 1)[-1] for job_id in job_ids] == [
            "completed", "completed"]
        scope = studio._prep_ligand_scope()
        state = studio.readiness_service.preparation(scope, role_type="ligand", engine="ad4")
        assert (state.ready, state.failed) == (2, 0)
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_prep_status_role_swaps_the_page_in_place(tmp_path, monkeypatch):
    """Ligand/receptor prep status is one registered view with a page per table
    (`ligand_preps`, `receptor_preps`): the studio step swaps the page."""
    _patch_fake_home(monkeypatch, tmp_path)

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="prep_roles", folder=tmp_path / "project", description="ui test")
        view = PrepStatusView(runtime=runtime)
        app.processEvents()

        def table() -> str:
            return view.currentWidget().table._config.model_class.__tablename__

        assert table() == "amd_ligand_preps"

        view.set_role("receptor")
        app.processEvents()
        assert table() == "amd_receptor_preps"
    finally:
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_ui_is_locked_until_a_project_is_open(tmp_path, monkeypatch):
    """No project -> only welcome/File/Settings; opening one turns everything on."""
    _patch_fake_home(monkeypatch, tmp_path)

    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    window = None
    runtime = AMDockVSRuntime()
    try:
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()

        assert not window.views.catalog_toolbar.isVisible()
        assert not window._status_bar.isVisible()
        assert not window.diagram_dock.isEnabled()
        assert not any(action.isEnabled() for action in window._project_actions)
        assert window.central_widget.isEnabled()  # the welcome screen stays clickable

        window._set_project_ui_enabled(True)
        assert window.views.catalog_toolbar.isVisible() and window.views.catalog_toolbar.isEnabled()
        assert window._status_bar.isVisible()
        assert window.diagram_dock.isEnabled()
        assert all(action.isEnabled() for action in window._project_actions)
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_prepare_ligands_from_table_and_shards(tmp_path, monkeypatch):
    """A project with rows and shards prepares from either store or both, and the Shards
    selection narrows the shard job. The rows are general: shards don't make them reference."""
    from amdockvs.models import ImportBatch
    from catalog_seed import seed_library

    _patch_fake_home(monkeypatch, tmp_path / "home")
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    window = None
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="two_stores", folder=tmp_path / "two_stores", description="rows and shards")
        smiles = tmp_path / "ligands.smi"
        smiles.write_text("CCO a\nCCN b\n", encoding="utf-8")
        runtime.wait_for_jobs(runtime.loader.load_molecules([smiles], primary_role="ligand", molecule_kind="small_molecule",
                                                            batch_size=4, executor_name="thread"), timeout_s=120)
        with runtime.workspace.project_db.get_session() as session:
            batch = ImportBatch(source="library.smi", quick_hash="x", format="smiles", kind="shards")
            session.add(batch)
            session.commit()
            batch_id = int(batch.id)
        file_ids = [seed_library(runtime.workspace.project_db, tmp_path, scope=batch_id, records=10, name=f"s{index}")[0]
                    for index in range(2)]
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        assert window.central_widget.open_view(SHARDS_VIEW_ID) is not None  # a project with shards opens on them too
        studio = window.tools.open_tool(DOCKING_VIEW_ID)
        studio.stepper.set_current_index(1)
        studio.refresh()
        app.processEvents()

        assert not studio.ligand_source_section.isHidden() and studio.ligand_sources.boxes["rows"].isEnabled()
        assert studio._ligand_sources() == {"rows", "shards"}  # both stores by default
        window.selection.set("shard", file_ids[:1])
        deadline = time.monotonic() + 10
        while "1 selected" not in studio.ligand_sources.counts["shards"].text() and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(0.01)
        assert "2 shard(s)" in studio.ligand_sources.counts["shards"].text()
        assert "1 selected" in studio.ligand_sources.counts["shards"].text()
        assert "2 ligand(s)" in studio.ligand_sources.counts["rows"].text()
        headline = studio.ligand_bar.headline.text()  # the bar counts both stores
        assert "2 ligand(s) in the table" in headline and "2 shard(s)" in headline and "20 molecule(s)" in headline

        calls = []
        monkeypatch.setattr(runtime.docking, "prepare_ligand_shards",
                            lambda **kw: calls.append(("shards", kw.get("file_ids"), kw.get("depends_on"))) or "shard-job")
        monkeypatch.setattr(runtime.docking, "prepare_ligands",
                            lambda **kw: calls.append(("rows", None)) or "row-job")
        monkeypatch.setattr(studio.ligand_prep_jobs, "follow", lambda jobs, **_kw: calls.append(("follow", [j[1] for j in jobs])))
        studio._prepare_ligands()
        _pump_until(app, lambda: calls and calls[-1][0] == "follow")
        # The table first, then the shards, waiting on it: one job after the other.
        assert calls == [("rows", None), ("shards", file_ids[:1], None), ("follow", ["row-job", "shard-job"])]

        # Preview & Run counts both stores too: the boxes are the experiment's choice.
        studio.stepper.set_current_index(3)
        deadline = time.monotonic() + 10
        while "shard(s) prepared" not in studio.req_ligands_count.text() and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(0.01)
        assert "0 / 2 shard(s) prepared" in studio.req_ligands_count.text()
        assert "/ 2 prepared" in studio.req_ligands_count.text()  # the table's two ligands

        # A workflow step keeps the same boxes: with only Shards ticked it prepares only shards.
        import amdockvs.ui.tools.workflow_panel as workflow_panel
        saved = []
        monkeypatch.setattr(workflow_panel, "save_to_workflow", lambda *_a, submit, **_kw: saved.append(submit))
        studio.ligand_sources.boxes["rows"].setChecked(False)
        studio._save_prepare_ligands_to_workflow()
        calls.clear()
        assert saved[-1](runtime)[-1] == "shard-job" and calls == [("shards", file_ids[:1], None)]
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


def test_qsar_endpoints_reload_when_the_list_opens():
    from amdockvs.ui.tools.qsar.panels import QSARBuildWidget

    app = QApplication.instance() or QApplication([])
    kinds: dict[str, str] = {}
    widget = QSARBuildWidget(runtime=SimpleNamespace(qsar=SimpleNamespace(endpoint_kinds=lambda: dict(kinds))))
    kinds["pIC50"] = "continuous"  # loaded after the tool was built, e.g. from the Activity view
    widget.train_endpoint.showPopup()
    assert widget.train_endpoint.findText("pIC50") >= 0
    widget.train_endpoint.hidePopup()
    widget.deleteLater()
    app.processEvents()


def test_charts_repaint_their_background_on_theme_change():
    import pyqtgraph as pg
    from ms_components.theme import apply_theme
    from PySide6.QtGui import QPalette
    from amdockvs.ui.common.theme import _repaint_charts

    app = QApplication.instance() or QApplication([])
    apply_theme("dracula", app)
    view = pg.PlotWidget(background=None)
    view.resize(120, 80)
    view.show()
    app.processEvents()
    view.grab()  # fills the background cache with dracula
    apply_theme("catppuccin_latte", app)
    _repaint_charts()
    color = view.grab().toImage().pixelColor(60, 40)
    view.close()
    assert color == app.palette().color(QPalette.Window)


def test_feature_importance_labels_share_the_bar_row_and_hover_splits_value_from_structure(monkeypatch):
    import pyqtgraph as pg
    from PySide6.QtWidgets import QToolTip
    from amdockvs.ui.tools.qsar.chart import QSARChartDockWidget
    from ms_components.ms_dockwidget.widget import DockManager

    app = QApplication.instance() or QApplication([])
    window = QMainWindow()
    dock = QSARChartDockWidget("Chart", DockManager(window), window)
    window.setCentralWidget(dock)
    window.resize(500, 500)
    window.show()
    shown, tips = [], []
    dock.show_hover_structure = shown.append
    monkeypatch.setattr(QToolTip, "showText", lambda _pos, text, *_a: tips.append(text))
    dock.show_hbars("t", ["bit_0001", "bit_0002"], [3.0, 1.0], notes=["CC", "N"], images=[b"top", b"low"])
    app.processEvents()
    plot = dock.chart_plot.getPlotItem()
    assert plot.getAxis("left")._tickLevels == [[(1, "bit_0001"), (0, "bit_0002")]]
    labels = [i for i in plot.items if isinstance(i, pg.TextItem)]
    assert [(i.toPlainText(), i.pos().x(), i.pos().y()) for i in labels] == [("CC", 3.0, 1.0), ("N", 3.0, 0.0)]
    view = plot.getViewBox()
    dock._on_chart_mouse(view.mapViewToScene(pg.Point(0.2, 0.0)))  # bar 1, far from its label
    dock._on_chart_mouse(labels[1].sceneBoundingRect().center())  # label 1, past the bar's end
    dock._on_chart_mouse(labels[0].sceneBoundingRect().center())  # label 0 over its own bar: label wins
    assert tips == ["1"] and shown == [b"low", b"top"]
    dock.show_distribution_bins("x", ["a"], [1])
    assert plot.getAxis("left")._tickLevels is None and dock._bar_values == []
    window.close()


def test_a_picked_member_is_ringed_in_every_model_series():
    from amdockvs.ui.tools.qsar.chart import QSARChartDockWidget
    from ms_components.ms_dockwidget.widget import DockManager

    app = QApplication.instance() or QApplication([])
    window = QMainWindow()
    dock = QSARChartDockWidget("Chart", DockManager(window), window)
    dock.show_scatter_series("fit", [
        {"label": "#1", "points": [(5.0, 5.5), (6.0, 6.1)], "ids": [10, 11]},
        {"label": "#2", "points": [(6.0, 7.0)], "ids": [11]},
    ])
    dock.highlight_molecule(11)
    assert sorted(zip(*dock._highlight.getData())) == [(6.0, 6.1), (6.0, 7.0)]
    ring = dock._highlight.opts
    assert ring["brush"].style() == Qt.NoBrush and ring["pen"].color() == dock.palette().color(dock.palette().ColorRole.WindowText)
    window.close()
