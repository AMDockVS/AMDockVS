"""Missing receptor structures offer Build without preventing the existing skip path."""
import os
import time
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from amdockvs.runtime import AMDockVSRuntime  # pydantic before PySide6

import pytest
from PySide6.QtCore import QThreadPool, QTimer, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QAbstractButton, QApplication, QRadioButton
from amdockvs.ui.tools.docking.prep_check import PrepCheckDialog
from amdockvs.project.strata_query import strata_pages as db_pages

from amdockvs.docking.preparation.jobs import scope_spec
from amdockvs.models import BindingSite, MoleculeRecord
from amdockvs.ui.main_window import AMDockVSMainWindow
from amdockvs.ui.view_ids import BUILD_ID, DOCKING_VIEW_ID
from payload_seed import seed_payload


@pytest.fixture
def receptor_studio(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("AMDOCK_DISABLE_PYMOL", "1")
    app = QApplication.instance() or QApplication([])
    runtime = AMDockVSRuntime()
    window = None
    try:
        runtime.create_project(name="receptor_3d", folder=tmp_path / "project", description="")
        store = runtime.workspace.project_db
        pdb = "ATOM      1  CA  GLY A   1       0.000   0.000   0.000  1.00 90.00           C\nEND\n"
        payload = seed_payload(store, pdb, "pdb")  # what a preparation holds
        from strata_seed import seed_structure, strata_add

        rows = strata_add(
            store,
            [
                MoleculeRecord(
                    name=name,
                    molecule_type="protein",
                    is_receptor=True,
                    has_3d=has_3d,
                )
                for name, has_3d in [("structured", True), ("sequence", False), ("outside scope", False)]
            ],
        )
        ids = [row.id for row in rows]
        seed_structure(store, ids[0], pdb, "pdb")
        strata_add(
            store,
            BindingSite(
                molecule_id=ids[0],
                is_active=True,
                center_x=0,
                center_y=0,
                center_z=0,
                size_x=20,
                size_y=20,
                size_z=20,
            ),
        )
        window = AMDockVSMainWindow(runtime=runtime)
        window.show()
        window.selection.set("receptor", ids[:2])
        studio = window.tools.open_tool(DOCKING_VIEW_ID)
        studio.stepper.set_current_index(2)
        app.processEvents()
        submitted, followed = [], []

        def submit(_job, *, params, **kwargs):
            # Keep the real API and its preparation scope; don't run an external preparer.
            submitted.append(params)
            return f"prep-{len(submitted)}"

        monkeypatch.setattr(runtime.docking, "_submit_preparation_job", submit)
        monkeypatch.setattr(studio, "_follow_prep", lambda *args, **kwargs: followed.append(args))
        yield SimpleNamespace(app=app, runtime=runtime, window=window, studio=studio,
                              ids=ids, submitted=submitted, followed=followed, pdb=pdb, payload=payload)
    finally:
        if window is not None:
            window.close()
        # The panel reads its scope off the GUI thread. Shutting the runtime down while one of
        # those reads is still in the project database leaves the next test contending with it.
        QThreadPool.globalInstance().waitForDone(10_000)
        runtime.shutdown()
        app.processEvents()


def _button(dialog, text):
    """A button by its text; closing the dialog first, so a wrong text fails instead of leaving
    the modal loop waiting for an answer that never comes."""
    found = next((b for b in dialog.findChildren(QAbstractButton) if b.text() == text), None)
    if found is None:
        dialog.reject()
        raise AssertionError(f"no {text!r} button, only "
                             f"{[b.text() for b in dialog.findChildren(QAbstractButton)]}")
    return found


def _answer_dialog(scene, action, *, screenshot=None):
    """Answer the one preparation-check dialog. `action` is the text of a button (its fix button,
    "Run") or of a choice, which is picked and then run; "escape" cancels."""
    seen = []

    def answer(tries=500):
        dialog = scene.app.activeModalWidget()
        if not isinstance(dialog, PrepCheckDialog) and tries:
            # The dialog opens once the scope check comes back from its thread.
            QTimer.singleShot(10, lambda: answer(tries - 1))
            return
        assert isinstance(dialog, PrepCheckDialog)
        seen.append([(section.headline, section.detail, tuple(choice.label for choice in section.choices))
                     for section in dialog.sections])
        if screenshot is not None:
            dialog.grab().save(str(screenshot))
        if action == "escape":
            QTest.keyClick(dialog, Qt.Key_Escape)
            return
        button = _button(dialog, action)
        button.click()
        if isinstance(button, QRadioButton):  # a choice is not an answer on its own
            _button(dialog, "Run").click()

    QTimer.singleShot(0, answer)
    return seen


def _settle(scene, action):
    """Click through an action whose scope check runs off the GUI thread, until it has answered."""
    action()
    # The scope check, the dialog and the submit are three steps, each handing off to the pool:
    # wait and pump until neither has anything left.
    for _ in range(5):
        QThreadPool.globalInstance().waitForDone(10_000)
        for _ in range(5):
            scene.app.processEvents()


def test_continue_warns_about_only_the_selected_sequence_and_prepares_3d_receptors(receptor_studio):
    scene = receptor_studio
    seen = _answer_dialog(scene, "Run", screenshot="/tmp/amdockvs-receptor-missing-3d.png")
    _settle(scene, scene.studio._prepare_receptors)
    # One dialog, one section: the warning names the receptor it is about (T1), instead of
    # "1 receptor(s)", and offers the fix without a choice to make (it cannot be prepared).
    assert len(seen) == 1 and len(seen[0]) == 1
    headline, detail, choices = seen[0][0]
    assert headline.startswith("sequence has no 3D structure") and "will be skipped" in headline
    assert "Compute → Proteins" in detail and choices == ()
    assert scene.submitted and scene.followed
    for params in scene.submitted:
        fed = [row["id"] for row in db_pages(scene.runtime.workspace.project_db,
                                            scope_spec(params, entity_kind="receptor"))]
        assert fed == [scene.ids[0]]
    assert scene.window.selection.get("receptor") == scene.ids[:2]
    assert scene.studio.stepper.current_index == 3
    for molecule_id in scene.ids:
        assert not scene.runtime.molecules.get(molecule_id).excluded


def test_build_choice_opens_proteins_without_submitting_preparation(receptor_studio):
    scene = receptor_studio
    seen = _answer_dialog(scene, "Open Compute → Proteins…")
    _settle(scene, scene.studio._prepare_receptors)
    assert len(seen) == 1 and not scene.submitted and not scene.followed
    assert scene.window.tools.active_tool == BUILD_ID
    build = scene.window.tools.widgets[BUILD_ID]
    assert build.tabs.currentWidget() is build.proteins_tab
    assert scene.window.selection.get("receptor") == scene.ids[:2]
    assert scene.runtime.molecules.count(build._scope()) == 2


def test_a_fully_structured_scope_does_not_show_an_alert(receptor_studio, monkeypatch):
    scene = receptor_studio
    scene.window.selection.set("receptor", [scene.ids[0]])
    _settle(scene, lambda: None)  # the tables reload off the GUI thread
    monkeypatch.setattr(scene.studio, "_receptor_sections",
                        lambda gaps: pytest.fail("A 3D receptor should not produce an alert")
                        if gaps["no_3d"] else [])
    _settle(scene, scene.studio._prepare_receptors)
    assert scene.submitted and scene.studio.stepper.current_index == 3


def test_escape_cancels_the_run_instead_of_skipping_silently(receptor_studio):
    scene = receptor_studio
    scene.window.selection.set("receptor", [scene.ids[1]])
    _settle(scene, lambda: None)  # the tables reload off the GUI thread
    seen = _answer_dialog(scene, "escape")
    _settle(scene, scene.studio._prepare_receptors)
    # Escape is Cancel now that the check is one dialog: nothing is prepared behind the warning.
    assert len(seen) == 1 and not scene.submitted and not scene.followed
    assert scene.window.selection.get("receptor") == [scene.ids[1]]


@pytest.mark.parametrize("box_state", ["missing", "inactive", "undefined", "active"])
def test_prepared_receptors_stay_selectable_until_their_box_is_ready(receptor_studio, box_state):
    from amdockvs.models import ReceptorPrep
    from amdockvs.project.strata_query import plan_rows
    from amdockvs.project.strata_store import BindingSiteStore, StrataMoleculeStore
    from strata_seed import strata_add

    scene = receptor_studio
    store = scene.runtime.workspace.project_db
    receptor = StrataMoleculeStore(store).get(scene.ids[0])
    strata_add(
        store,
        ReceptorPrep(
            receptor_molecule_id=int(receptor.id),
            family="ad4",
            rigid_payload_id=scene.payload,
        ),
    )
    bs_store = BindingSiteStore(store)
    (site,) = bs_store.list_records(molecule_id=int(receptor.id))
    if box_state == "missing":
        bs_store.delete([int(site.id)])
    elif box_state == "inactive":
        site.is_active = False
        bs_store.upsert([site.model_dump(mode="python")])
    elif box_state == "undefined":
        site.size_x = None
        bs_store.upsert([site.model_dump(mode="python")])
    scene.studio.refresh()
    deadline = time.monotonic() + 5
    while scene.studio._unprepared_clause("receptor") is None and time.monotonic() < deadline:
        scene.app.processEvents()
        time.sleep(0.01)
    clause = scene.studio._unprepared_clause("receptor")
    assert clause is not None
    shown = plan_rows(store, "amd_molecules", where=clause.expr, pk="id", ids_only=True)
    assert (scene.ids[0] in shown) == (box_state != "active")
    assert scene.ids[1] in shown  # an unprepared row remains visible


def test_box_activation_updates_the_visible_grid_count_without_changing_selection(receptor_studio):
    scene = receptor_studio

    def wait_for_grid_count(count):
        deadline = time.monotonic() + 5
        while time.monotonic() < deadline:
            scene.app.processEvents()
            if f"{count} with grid" in scene.studio.receptor_bar.detail.text():
                return
            time.sleep(0.01)  # qWait keeps the GIL: the refresh worker would starve
        pytest.fail(f"Stale box count: {scene.studio.receptor_bar.detail.text()}")

    wait_for_grid_count(1)
    site_id = scene.runtime.binding_sites.active_site_id(scene.ids[0])
    scene.runtime.binding_sites.set_active_site(molecule_id=scene.ids[0], binding_site_id=None)
    scene.studio.on_binding_site_changed(scene.ids[0])
    scene.studio._dispatch_refresh()  # a second request with unchanged selection
    wait_for_grid_count(0)
    scene.runtime.binding_sites.set_active_site(molecule_id=scene.ids[0], binding_site_id=site_id)
    scene.studio.on_binding_site_changed(scene.ids[0])
    wait_for_grid_count(1)
