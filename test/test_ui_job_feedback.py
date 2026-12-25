"""Feedback while a job runs: the submit notification + the "fill the viewport once, then only counters"
refresh policy. Lives in its own module because test_amdock_ui.py is currently unimportable
(stale symbol), and it imports amdockvs (pydantic) before PySide6 so shiboken's feature loader
doesn't trip pydantic's lazy migration shim.
"""
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from amdockvs.runtime import AMDockVSRuntime

pytest.importorskip("PySide6")
from ms_components.ms_monitor.models import JobMonitorState
from PySide6.QtWidgets import QApplication

from amdockvs.ui.main_window import AMDockVSMainWindow
from amdockvs.ui.view_ids import LIGANDS_VIEW_ID


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_dialog_on_submit_and_single_row_load_per_job_run(tmp_path, monkeypatch):
    pytest.importorskip("rdkit")
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_amdock_runtime import _make_smiles_file

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    window = None
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="ui_refresh", folder=tmp_path / "ui_refresh", description="refresh policy")
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()

        ligands_file = tmp_path / "toast.smi"
        _make_smiles_file(ligands_file, count=3)
        job_ids = runtime.loader.load_ligands([ligands_file], batch_size=2, executor_name="thread")
        app.processEvents()
        assert job_ids
        # Submit posts to the notification log and raises the menu-bar bell count.
        assert "started" in window.jobs.notifications[-1].title.lower()
        assert window.jobs.notification_bell.text().strip() == "1"
        runtime.wait_for_jobs(job_ids, timeout_s=120)

        view = window.central_widget.open_or_focus_view(LIGANDS_VIEW_ID)
        app.processEvents()
        calls = {"rows": 0, "counts": 0}
        monkeypatch.setattr(
            view, "ensure_viewport_filled",
            lambda force=False: (calls.__setitem__("rows", calls["rows"] + 1), True)[1],
        )
        monkeypatch.setattr(view, "refresh_counts", lambda: (calls.__setitem__("counts", calls["counts"] + 1), True)[1])

        window.jobs.on_project_snapshot_updated(SimpleNamespace(has_project=True, jobs_active=1, jobs=[]))
        assert not window.jobs.release_timer.isActive()
        assert window.jobs.view_refresh_timer.isActive()
        window.pymol_dock = SimpleNamespace(scene_memory=SimpleNamespace(interacting=True))
        window.jobs.refresh_current_view_in_background()
        assert calls == {"rows": 0, "counts": 0}
        window.pymol_dock = None
        for _ in range(4):
            window.jobs.refresh_current_view_in_background()
        # Rows loaded once; every later tick is counters-only.
        assert calls == {"rows": 1, "counts": 3}

        # Job run ends: one final count, timer stopped, and the next run may load rows again.
        window.jobs.on_project_snapshot_updated(SimpleNamespace(has_project=True, jobs_active=0, jobs=[]))
        assert window.jobs.release_timer.isActive()  # the emptied files go in a minute
        assert not window.jobs.view_refresh_timer.isActive()
        assert calls["counts"] == 4

        filter_job = JobMonitorState(job_id="filter", name="amdock_preview_molecule_filter_job", status="running")
        window.jobs.on_project_snapshot_updated(SimpleNamespace(has_project=True, jobs_active=1, jobs=[filter_job]))
        assert not window.jobs.view_refresh_timer.isActive()
        monkeypatch.setattr(window.views, "refresh_open_views_once", lambda: pytest.fail("filter refreshed the catalog"))
        window.jobs.on_job_upserted("filter", filter_job)
        window.jobs.on_job_finished("filter", "completed")
        window.jobs.on_project_snapshot_updated(SimpleNamespace(has_project=True, jobs_active=0, jobs=[]))
        assert calls == {"rows": 1, "counts": 4}

        # A new run starts from scratch, so the view loads rows once again.
        window.jobs.on_project_snapshot_updated(SimpleNamespace(has_project=True, jobs_active=2, jobs=[]))
        assert window.jobs.rows_loaded_views == set()
        window.jobs.refresh_current_view_in_background()
        assert calls["rows"] == 2
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


def test_a_failed_job_shows_its_error_and_keeps_the_traceback_for_the_details():
    from amdockvs.ui.shell.job_feedback import JobFeedbackController

    error = (  # as the process pool gives it: the traceback of the worker, then the one of the parent
        'loky.process_executor._RemoteTraceback: \n"""\nTraceback (most recent call last):\n'
        '  File "process_executor.py", line 490, in _process_worker\n    r = call_item()\n'
        'RuntimeError: QuickVina 2 is not installed.\n"""\n\n'
        "The above exception was the direct cause of the following exception:\n\n"
        'Traceback (most recent call last):\n  File "executors.py", line 359, in _call\n'
        "RuntimeError: QuickVina 2 is not installed. Install it from Settings > External tools."
    )

    def failure(job_error):
        detail = SimpleNamespace(job=SimpleNamespace(error=job_error), failures=[])
        bridge = SimpleNamespace(get_job_detail=lambda job_id, failure_limit=1: detail)
        controller = SimpleNamespace(w=SimpleNamespace(monitor_bridge=bridge),
                                     _summarize_failure_message=JobFeedbackController._summarize_failure_message)
        return JobFeedbackController._job_failure(controller, "job")

    assert failure(error) == (
        "RuntimeError: QuickVina 2 is not installed. Install it from Settings > External tools.", error)
    assert failure("job 3 failed") == ("job 3 failed", "")  # nothing more to say: no details to open


@pytest.mark.filterwarnings("ignore::DeprecationWarning")
def test_opening_a_project_checks_its_storage_off_the_gui_thread_and_reports_to_the_log(tmp_path, monkeypatch):
    import threading
    import time

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    app = QApplication.instance() or QApplication(["amdockvs-ui"])
    window = None
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="ui_storage", folder=tmp_path / "ui_storage", description="storage check")
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        app.processEvents()
        seen = []
        healthy = runtime.check_storage()
        assert healthy[0] == "info"  # a healthy check stays out of the log; a problem gets in
        leftovers = ("warning", "Project storage has leftovers", "2 unused entries can be cleared by a repair.")
        monkeypatch.setattr(runtime, "check_storage", lambda: (seen.append(threading.current_thread()), leftovers)[1])
        assert runtime.library_changes() == []  # took data from no library
        gone = [("warning", "Library 'hits' is gone", "This project took data from /x, which no longer exists.")]
        monkeypatch.setattr(runtime, "library_changes", lambda: gone)
        window.jobs.notifications.clear()
        window.jobs.on_monitor_project_changed(SimpleNamespace(project_id="another-project"))
        deadline = time.monotonic() + 10
        while len(window.jobs.notifications) < 2 and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(0.01)
        assert seen and seen[0] is not threading.main_thread()
        assert {n.title for n in window.jobs.notifications} == {"Project storage has leftovers", "Library 'hits' is gone"}
        assert runtime.compact_storage_if_due() is None  # a new project has nothing dead
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


def test_large_project_opens_tools_on_demand(tmp_path, monkeypatch):
    from amdockvs.project.strata_store import StrataMoleculeStore
    from amdockvs.ui.view_ids import FILTER_ID, LIGANDS_VIEW_ID

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    app = QApplication.instance() or QApplication([])
    runtime = AMDockVSRuntime()
    window = None
    try:
        runtime.create_project(name="large", folder=tmp_path / "project")
        StrataMoleculeStore(runtime.workspace.project_db).append([{"name": "ethanol", "n_atoms": 3}])
        assert runtime.molecules.catalog_count() == 1
        monkeypatch.setattr(runtime.molecules, "catalog_count", lambda: 33_630_149)
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        monkeypatch.setattr(window.tools, "_warm_up_pages", lambda *_: pytest.fail("hidden tools were prebuilt"))

        window._warm_up_tools()
        assert window.central_widget.open_view(LIGANDS_VIEW_ID) is not None
        assert not window.tools.widgets
        window.tools.open_tool(FILTER_ID)
        app.processEvents()
        assert list(window.tools.widgets) == [FILTER_ID]
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


def test_ligand_catalog_builds_a_large_state_index_off_the_gui_thread(tmp_path, monkeypatch, inline_engine):
    from threading import current_thread
    from time import monotonic, sleep

    from amdockvs.project.molecule_pages import MoleculePageIndex
    from amdockvs.project.strata_store import StrataMoleculeStore

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    app = QApplication.instance() or QApplication([])
    runtime = AMDockVSRuntime()
    window = None
    try:
        runtime.create_project(name="catalog-state", folder=tmp_path / "project")
        store = StrataMoleculeStore(runtime.workspace.project_db)
        mid, = store.append([{"name": "ethanol"}])
        store.update([{"id": mid, "n_atoms": 3}])
        opened = []
        build = MoleculePageIndex.open

        def track(*args):
            opened.append(current_thread())
            return build(*args)

        monkeypatch.setattr(MoleculePageIndex, "open", staticmethod(track))
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        view = window.central_widget.open_view(LIGANDS_VIEW_ID)
        deadline = monotonic() + 5
        while not view.table._model.loaded_count and monotonic() < deadline:
            app.processEvents()
            sleep(0.01)
        assert opened and all(thread is not current_thread() for thread in opened)
        assert view.table._model.get_raw_object(0).n_atoms == 3
    finally:
        if window is not None:
            window.close()
        runtime.shutdown()


def test_an_unhandled_gui_exception_lands_in_the_log_with_its_traceback():
    import sys

    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.shell.job_feedback import JobFeedbackController
    from amdockvs.ui.shell.notifications import ERROR

    QApplication.instance() or QApplication([])
    posted = []
    fake = type("Fake", (), {"post_notification": lambda self, *a, **k: posted.append((a, k))})()
    saved = sys.excepthook
    try:
        JobFeedbackController._catch_unhandled_exceptions(fake)
        try:
            raise ValueError("bad cell")
        except ValueError:
            sys.excepthook(*sys.exc_info())
    finally:
        sys.excepthook = saved
    (title, text, level), kwargs = posted[0]
    assert title == "Unexpected error: ValueError" and text == "bad cell" and level == ERROR
    assert "raise ValueError" in kwargs["details"]


def test_a_failure_is_told_once_and_the_jobs_after_it_add_a_line(monkeypatch):
    """A preparation step that fails fails the steps after it a poll later: one modal, not two;
    and a failure while the box is open waits for it to close instead of stacking a second one."""
    from amdockvs.ui.shell import job_feedback as module

    shown: list[str] = []
    feedback = module.JobFeedbackController.__new__(module.JobFeedbackController)
    feedback._failure_box_open = False
    feedback._pending_failure_jobs, feedback._shown_failure_jobs = [], set()
    feedback._persisted_seen_failure_jobs, feedback._monitor_project_id = set(), ""
    feedback.post_notification = lambda *a, **k: None
    feedback.w = SimpleNamespace(open_jobs_monitor=lambda: None)
    feedback.failure_summary_timer = SimpleNamespace(start=lambda: feedback._flush_failure_summary())
    errors = {"prep": "RDKit could not embed 2 ligands",
              "dock": "job prep, which this one comes after, ended as failed",
              "other": "Vina crashed"}
    feedback._job_failure = lambda job_id: (errors[job_id], "")

    class Box:
        def __init__(self, _icon, _title, text, *_args):
            self.text = text

        def setDetailedText(self, _text):
            pass

        def exec(self):
            shown.append(self.text)
            if len(shown) == 1:  # "other" fails while the first box is still open
                feedback._pending_failure_jobs.append("other")
                feedback._flush_failure_summary()

    monkeypatch.setattr(module, "QMessageBox", type("QMessageBox", (Box,), {
        "Icon": SimpleNamespace(Warning=0), "StandardButton": SimpleNamespace(Ok=0)}))

    feedback._pending_failure_jobs[:] = ["prep", "dock"]
    feedback._flush_failure_summary()
    assert shown == ["1. RDKit could not embed 2 ligands\n\n1 job(s) waiting for these did not run.",
                     "1. Vina crashed"]

    feedback._pending_failure_jobs[:] = ["dock2"]  # the dependent alone, a poll later: no modal
    errors["dock2"] = errors["dock"]
    feedback._flush_failure_summary()
    assert len(shown) == 2


def test_a_logged_notice_from_a_worker_thread_lands_in_the_log():
    import logging
    import threading

    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.shell.job_feedback import JobFeedbackController
    from amdockvs.ui.shell.notifications import WARNING

    app = QApplication.instance() or QApplication([])
    posted = []
    fake = type("Fake", (), {"w": None, "post_notification": lambda self, *a, **k: posted.append(a)})()
    root = logging.getLogger("amdockvs")
    JobFeedbackController._forward_logged_notices(fake)
    try:
        log = logging.getLogger("amdockvs.project.strata_store")
        worker = threading.Thread(target=lambda: (log.warning("plain"), log.warning("v %s", 2, extra={"notify": "Changed"})))
        worker.start()
        worker.join()
        app.processEvents()
        assert posted == [("Changed", "v 2", WARNING)]
    finally:
        for handler in [h for h in root.handlers if getattr(h, "amdock_notify", False)]:
            root.removeHandler(handler)
