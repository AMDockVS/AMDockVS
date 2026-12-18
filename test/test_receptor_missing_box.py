"""Search-box alerts offer a fix while retaining preparation and docking skip semantics."""
from types import SimpleNamespace

import pytest
from PySide6.QtCore import Qt
from amdockvs.project.strata_query import strata_pages as db_pages

from amdockvs.docking.preparation.jobs import scope_spec
from amdockvs.models import BindingSite, MoleculeRecord, ReceptorPrep
from amdockvs.ui.tools.binding_sites.box import GridBoxSettingDockWidget
from strata_seed import seed_structure, strata_add
from test_receptor_missing_3d import _answer_dialog, _settle, receptor_studio  # noqa: F401 - shared fixture


def _box_gaps_only(read_gaps):
    def gaps(*args, **kwargs):
        found = read_gaps(*args, **kwargs)
        return {**found, "no_3d": 0, "no_3d_names": ()}

    return gaps


@pytest.fixture
def box_scene(receptor_studio, monkeypatch):
    scene = receptor_studio
    store = scene.runtime.workspace.project_db
    rows = strata_add(
        store,
        [
            MoleculeRecord(
                name=name,
                molecule_type="protein",
                is_receptor=True,
                has_3d=True,
            )
            for name in ("no box", "inactive box", "undefined box", "outside scope")
        ],
    )
    for row in rows:
        seed_structure(store, row.id, scene.pdb, "pdb")
    scene.no_box, scene.inactive, scene.undefined, scene.outside = [row.id for row in rows]
    strata_add(
        store,
        BindingSite(
            molecule_id=scene.inactive,
            name="Saved box",
            is_active=False,
            center_x=0,
            center_y=0,
            center_z=0,
            size_x=20,
            size_y=20,
            size_z=20,
        ),
        BindingSite(molecule_id=scene.undefined, name="Incomplete box", is_active=True),
    )
    scene.selected = [scene.ids[0], scene.ids[1], scene.no_box, scene.inactive, scene.undefined]
    scene.window.selection.set("receptor", scene.selected)
    # The 3D gap is its own section; these tests are about the box one.
    monkeypatch.setattr(scene.studio, "_receptor_gaps", _box_gaps_only(scene.studio._receptor_gaps))
    return scene


def _mark_prepared(scene):
    payload = scene.payload
    strata_add(
        scene.runtime.workspace.project_db,
        [
            ReceptorPrep(receptor_molecule_id=molecule_id, family="ad4", rigid_payload_id=payload)
            for molecule_id in [scene.ids[0], scene.no_box, scene.inactive, scene.undefined]
        ],
    )


def test_continue_counts_missing_inactive_and_undefined_boxes_but_prepares_all_3d(box_scene):
    scene = box_scene
    seen = _answer_dialog(scene, "Prepare them anyway", screenshot="/tmp/amdockvs-receptor-missing-box.png")
    _settle(scene, scene.studio._prepare_receptors)
    # Counted and named (T1): the receptor being dropped can be the target itself.
    assert len(seen) == 1 and len(seen[0]) == 1
    headline, detail, choices = seen[0][0]
    assert headline.startswith("3 receptors have no defined, active search box")
    assert "no box, inactive box and undefined box" in headline
    assert "skipped there" in detail
    # The decision is a choice now, not a default button: preparing or leaving them out.
    assert choices == ("Prepare them anyway", "Leave them out of this run")
    assert scene.submitted and scene.studio.stepper.current_index == 3
    for params in scene.submitted:
        assert {row["id"] for row in db_pages(scene.runtime.workspace.project_db,
                                              scope_spec(params, entity_kind="receptor"))} == {
            scene.ids[0], scene.no_box, scene.inactive, scene.undefined,
        }
    _mark_prepared(scene)
    scope = scene.studio._run_receptor_scope(scene.studio._scope_inputs())
    readiness = scene.studio.readiness_service.receptors(scope, program="vina")
    assert readiness.ready_ids == (scene.ids[0],)
    assert scene.window.selection.get("receptor") == scene.selected
    assert all(not scene.runtime.molecules.get(i).excluded for i in scene.selected)


@pytest.mark.parametrize("existing", [False, True])
def test_fix_opens_box_controls_for_an_affected_receptor_without_activating_it(box_scene, monkeypatch, existing):
    scene = box_scene
    target = scene.inactive if existing else scene.no_box
    scene.window.selection.set("receptor", [scene.ids[0], target])
    grid = GridBoxSettingDockWidget(runtime=scene.runtime, parent=scene.window)
    monkeypatch.setattr(scene.window, "grid_dock", grid)
    opened = []
    monkeypatch.setattr(scene.window, "pymol_dock", SimpleNamespace(
        cmd=None, set_side_panel_visible=lambda visible: (opened.append(visible), grid.setVisible(visible))))
    seen = _answer_dialog(scene, "Define or activate box…")
    _settle(scene, scene.studio._prepare_receptors)
    assert len(seen) == 1 and seen[0][0][0].startswith(f"{scene.runtime.molecules.get(target).name} has no")
    assert not scene.submitted and not scene.followed
    assert scene.studio.stepper.current_index == 2
    assert scene.studio._focused_receptor_id == target
    assert grid._current_molecule.id == target and grid.isVisible() and opened[-1] is True
    assert scene.window.selection.get("receptor") == [scene.ids[0], target]
    assert scene.runtime.binding_sites.active_site_id(target) is None
    if existing:
        assert grid._selected_site().name == "Saved box"
        # Defined but not docked into yet: its checkbox is the way in.
        assert grid.site_tree.currentItem().checkState(0) == Qt.Unchecked


def test_a_defined_active_box_does_not_show_an_alert(box_scene, monkeypatch):
    scene = box_scene
    scene.window.selection.set("receptor", [scene.ids[0]])
    monkeypatch.setattr(scene.studio, "_box_section",
                        lambda *a, **k: pytest.fail("An active, defined box needs no alert"))
    _settle(scene, scene.studio._prepare_receptors)
    assert scene.submitted


def test_escape_cancels_and_the_choice_prepares_when_no_receptor_has_a_box(box_scene):
    scene = box_scene
    scene.window.selection.set("receptor", [scene.no_box, scene.inactive])
    seen = _answer_dialog(scene, "escape")
    _settle(scene, scene.studio._prepare_receptors)
    # Escape is Cancel now that the whole check is one dialog.
    assert len(seen) == 1 and not scene.submitted
    headline = seen[0][0][0]
    assert "2 receptors" in headline and "no box and inactive box" in headline
    # Preparation itself needs no box, so the choice is there: only docking skips them.
    _answer_dialog(scene, "Prepare them anyway")
    _settle(scene, scene.studio._prepare_receptors)
    assert scene.submitted
    _mark_prepared(scene)
    assert scene.studio.readiness_service.receptors(
        scene.studio._run_receptor_scope(scene.studio._scope_inputs()), program="vina").ready_ids == ()


@pytest.mark.parametrize("action,launches", [("Run", True), ("Define or activate box…", False)])
def test_run_checks_boxes_even_when_preparation_is_already_done(box_scene, monkeypatch, action, launches):
    from amdockvs.ui.tools.docking import run_panel

    scene = box_scene
    scene.studio.stepper.set_current_index(3)
    inp = {**scene.studio._scope_inputs(), "sel_rec": scene.selected}
    params = {"run_kind": "docking", "protocols": [{"program": "vina"}], "wait_for_preparation": False}
    monkeypatch.setattr(scene.studio, "_docking_params", lambda: (inp, params))
    monkeypatch.setattr(scene.studio, "_preparing", lambda: [])
    monkeypatch.setattr(scene.studio, "_docking_signature", lambda *_args: "test")
    monkeypatch.setattr(scene.studio, "_check_docking_conflict", lambda *_: ("none", ""))
    submitted = []
    monkeypatch.setattr(scene.studio, "_after_conflict_check", lambda *args: submitted.append(args))
    monkeypatch.setattr(run_panel, "run_async", lambda work, done, **kwargs: done(work()))
    seen = _answer_dialog(scene, action)
    _settle(scene, scene.studio._run_docking)
    assert len(seen) == 1 and bool(submitted) is launches
    assert scene.window.selection.get("receptor") == scene.selected
    assert scene.studio.stepper.current_index == (3 if launches else 2)
