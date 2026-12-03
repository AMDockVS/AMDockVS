from types import SimpleNamespace

import pytest

pytest.importorskip("PySide6")
from PySide6.QtCore import QItemSelectionModel, Qt
from PySide6.QtWidgets import QAbstractButton, QApplication, QHeaderView

from amdockvs.models import BindingSite, MoleculeRecord
from amdockvs.ui.tools.binding_sites.box import (
    ACTIVE_SITE_ROLE,
    SITE_COLOR_ROLE,
    GridBoxSettingDockWidget,
)


class _BindingSitesApi:
    def __init__(self, sites: list[BindingSite]):
        self._sites = sites

    def list_sites(self, *, molecule_id: int) -> list[BindingSite]:
        assert molecule_id == 4
        return list(self._sites)

    references = {4: [(9, "RBQ")]}  # receptor id -> its co-crystal ligands

    def reference_ligands(self, receptor_id: int) -> list[tuple[int, str]]:
        return list(self.references.get(receptor_id, []))


@pytest.fixture
def grid_box_widget():
    app = QApplication.instance() or QApplication(["grid-box-test"])
    sites = [
        BindingSite(
            id=1,
            molecule_id=4,
            name="RBQ site",
            source="ligand",
            center_x=1.0,
            center_y=2.0,
            center_z=3.0,
            size_x=20.0,
            size_y=20.0,
            size_z=20.0,
        ),
        BindingSite(
            id=2,
            molecule_id=4,
            name="P2Rank pocket",
            source="p2rank",
            center_x=4.0,
            center_y=5.0,
            center_z=6.0,
            size_x=22.0,
            size_y=22.0,
            size_z=22.0,
            is_active=True,
        ),
    ]
    widget = GridBoxSettingDockWidget(
        runtime=SimpleNamespace(binding_sites=_BindingSitesApi(sites)),
    )
    widget.set_molecule(
        MoleculeRecord(
            id=4,
            name="4UWG",
            is_receptor=True,
        )
    )
    app.processEvents()
    try:
        yield widget
    finally:
        widget.close()


def test_grid_box_site_list_uses_compact_indicator_and_two_data_columns(grid_box_widget):
    tree = grid_box_widget.site_tree

    assert tree.columnCount() == 3
    assert [tree.headerItem().text(column) for column in range(3)] == ["", "Name", "Source"]
    assert tree.header().stretchLastSection() is False
    assert tree.columnWidth(0) == 24
    assert tree.header().sectionResizeMode(0) == QHeaderView.Fixed
    assert tree.header().sectionResizeMode(1) == QHeaderView.Stretch
    assert tree.header().sectionResizeMode(2) == QHeaderView.ResizeToContents


def test_grid_box_name_cell_carries_color_and_active_state(grid_box_widget):
    tree = grid_box_widget.site_tree
    saved = tree.topLevelItem(0)
    active = tree.topLevelItem(1)

    assert not saved.text(1).startswith("*")
    assert saved.background(1).color().isValid()
    assert saved.data(1, SITE_COLOR_ROLE) == saved.background(1).color().name()
    assert saved.data(0, ACTIVE_SITE_ROLE) is False
    assert active.data(0, ACTIVE_SITE_ROLE) is True
    # A checkbox, not an icon: several sites of a receptor can be docked into at once.
    assert saved.checkState(0) == Qt.Unchecked and active.checkState(0) == Qt.Checked
    assert active.toolTip(0) == "Checked: this site is docked into"


def test_grid_box_unsaved_working_box_uses_asterisk_and_tooltip(grid_box_widget):
    grid_box_widget._working.dirty = True
    grid_box_widget._working.source_site_id = 2
    grid_box_widget._ensure_working_item_present(select_if_created=False)

    working = grid_box_widget.site_tree.topLevelItem(2)
    assert working.text(0) == ""
    assert working.text(1) == "* Working Box"
    assert working.text(2) == "manual"
    assert "temporary from #2" in working.toolTip(1)

    grid_box_widget._working.dirty = False
    grid_box_widget._ensure_working_item_present(select_if_created=False)
    assert grid_box_widget.site_tree.topLevelItemCount() == 2


def test_grid_box_receptor_row_exposes_legend(grid_box_widget):
    tooltip = grid_box_widget.legend_icon.toolTip()

    assert grid_box_widget.receptor_label.text() == "Receptor: 4UWG"
    assert not isinstance(grid_box_widget.legend_icon, QAbstractButton)
    assert grid_box_widget.legend_icon.accessibleName() == "Grid box legend"
    assert "Unsaved working box" in tooltip
    assert "Colored name" in tooltip
    assert "Docked into" in tooltip


def test_grid_box_actions_are_visible_above_the_editor_and_save_without_a_site_saves_as_new(
        grid_box_widget, monkeypatch):
    """No menus: every way to make or keep a box is a button, above "Show working box"."""
    widget = grid_box_widget
    create = [widget.new_button, widget.ligand_button, widget.selection_button, widget.predict_button]
    assert [b.text() for b in create] == ["New", "Ligand", "Selection", "Prediction"]
    assert [b.text() for b in (widget.save_button, widget.save_as_button)] == ["Save", "Save as new"]
    assert all(b.menu() is None for b in create)
    layout = widget.layout()
    assert layout.indexOf(widget.save_row) < layout.indexOf(widget.show_working_box)
    saved_as_new = []
    monkeypatch.setattr(widget, "_save_new_site", lambda: saved_as_new.append(True))
    widget.site_tree.clearSelection()
    widget.site_tree.setCurrentItem(None)
    widget._working.source_site_id = None
    assert widget.save_button.isEnabled()
    widget.save_button.click()
    assert saved_as_new == [True]


def test_only_marked_rows_are_drawn_and_edges_is_the_default_style(grid_box_widget):
    """A box made from a selection doesn't drag the site it was loaded over into the view."""
    widget = grid_box_widget
    drawn = []
    cmd = SimpleNamespace(get_names=lambda kind: [], delete=lambda name: None,
                          draw_box=lambda **kw: drawn.append((kw["obj_name"], kw["show_face"])))
    widget.pymol_dock = SimpleNamespace(cmd=cmd, isVisible=lambda: True)
    widget.show()
    widget.focus_binding_site(widget._current_molecule, site_id=2)  # the active one, loaded
    widget._apply_box_from_selection(cmd, {"center": (9.0, 9.0, 9.0), "points": []})
    drawn.clear()
    widget._refresh_preview(force=True)
    assert drawn == [("amdock_grid_working", False)]
    assert widget._working.source_site_id is None  # Save makes a new site, 2 stays as it was


def test_editing_a_site_keeps_the_original_drawn_as_reference(grid_box_widget):
    widget = grid_box_widget
    drawn = []
    cmd = SimpleNamespace(get_names=lambda kind: [], delete=lambda name: None,
                          draw_box=lambda **kw: drawn.append(kw["obj_name"]))
    widget.pymol_dock = SimpleNamespace(cmd=cmd, isVisible=lambda: True)
    widget.show()
    widget.focus_binding_site(widget._current_molecule, site_id=2)
    widget.cx.setValue(widget.cx.value() + 5.0)  # the edit selects the working row
    drawn.clear()
    widget._refresh_preview(force=True)
    assert sorted(drawn) == ["amdock_grid_bs_2", "amdock_grid_working"]


@pytest.mark.parametrize("key, color", [
    ("highlight", ("hotpink", "hotpink")),
    ("nature", ("red", "gray70")),
])
def test_surface_presets_use_the_current_grid_box(grid_box_widget, monkeypatch, key, color):
    pymol2 = pytest.importorskip("pymol2")
    from pymol.cgo import BEGIN, END, LINES, VERTEX
    from ms_components.ms_pymol import PymolControlBar
    from amdockvs.ui.tools.pymol_ribbon import install_amdock_pymol_presets

    widget = grid_box_widget
    with pymol2.PyMOL() as session, monkeypatch.context() as patch:
        cmd = session.cmd
        # Use PyMOL's actual extents and selections in a separate session from the GUI.
        def draw_box(*, points, obj_name, **_style):
            lo, hi = points
            cmd.load_cgo([BEGIN, LINES, VERTEX, *lo, VERTEX, *hi, END], obj_name)

        cmd.draw_box = draw_box
        patch.setattr(widget, "pymol_dock", SimpleNamespace(cmd=cmd, isVisible=widget.isVisible), raising=False)
        bar = PymolControlBar(cmd)
        install_amdock_pymol_presets(SimpleNamespace(pymol_dock=bar, grid_dock=widget))
        cmd.pseudoatom("receptor", pos=(14, 5, 6), chain="A", resi="1", resn="ASP")
        # The second atom of ASP is outside the box and must come along with its residue.
        cmd.pseudoatom("receptor", pos=(17, 5, 6), chain="A", resi="1", resn="ASP")
        cmd.pseudoatom("receptor", pos=(-8, 5, 6), chain="A", resi="2", resn="LEU")
        cmd.pseudoatom("receptor", pos=(40, 5, 6), chain="A", resi="3", resn="GLY")
        cmd.pseudoatom("ligand", pos=(40, 5, 6))
        bar.set_scene_context("complex", selections={"receptor": "receptor", "ligand": "ligand"})
        widget.show()
        widget.focus_binding_site(widget._current_molecule, site_id=2)
        # The production window restores box CGOs after every preset.
        bar.preset_applied.connect(widget.reshow_boxes)
        region = f"amdock_preset_pocket_{key}"

        def apply_and_check(resi, count, expected_color):
            bar.apply_preset(f"amdockvs.surface_{key}")
            assert cmd.count_atoms(region) == cmd.count_atoms(f"{region} and resi {resi}") == count
            colors = set()
            cmd.iterate(region, "colors.add(color)", space={"colors": colors})
            assert colors == {cmd.get_color_index(expected_color)}

        try:
            apply_and_check("1", 2, color[0])  # Saved box outranks the ligand.
            # Both saved boxes are now visible. Focus moves to the marked alternative.
            alternate = widget.site_tree.topLevelItem(0)
            alternate.setSelected(True)
            widget.site_tree.setCurrentItem(alternate, 0, QItemSelectionModel.SelectionFlag.NoUpdate)
            apply_and_check("2", 1, color[1])
            # An empty working box is authoritative even with the original box still on screen.
            widget.cx.setValue(100)
            assert "amdock_grid_working" in cmd.get_names("objects")
            bar.apply_preset(f"amdockvs.surface_{key}")
            assert region not in cmd.get_names("selections")
            widget.show_working_box.setChecked(False)
            assert "amdock_grid_working" not in cmd.get_names("objects")
            widget.site_tree.setCurrentItem(alternate, 0, QItemSelectionModel.SelectionFlag.NoUpdate)
            apply_and_check("2", 1, color[1])
            widget.hide()
            apply_and_check("3", 1, color[1])  # The ligand fallback still works with no box.
        finally:
            widget.hide()
            bar.close()


class _FakeCmd:
    """count_atoms over a toy receptor: 'sele' = 3 residue atoms, 'lig' = 2 ligand atoms."""

    def __init__(self):
        self.selections: dict[str, str] = {}
        self.user_selections = ["sele"]

    def get_names(self, kind: str) -> list[str]:
        assert kind == "public_selections"
        return self.user_selections + list(self.selections)

    def count_atoms(self, expression: str) -> int:
        if "((" in expression or ")(" in expression:
            raise RuntimeError("Selector-Error")
        name = expression.split(")")[0].strip("( ")
        total = {"sele": 3, "lig": 2, "sele or lig": 5}.get(name, 0)
        if "receptor_4" in expression:
            return {"sele": 3, "sele or lig": 3}.get(name, 0)
        return total

    def select(self, name: str, expression: str, enable: int = 0) -> None:
        self.selections[name] = expression

    def delete(self, name: str) -> None:
        self.selections.pop(name, None)


def test_selection_editor_validates_live_and_builds_on_approval(grid_box_widget, monkeypatch):
    widget = grid_box_widget
    cmd = _FakeCmd()
    shown = [False]
    widget.pymol_dock = SimpleNamespace(cmd=cmd, isVisible=lambda: shown[0])  # widget is its own window()
    built = []
    monkeypatch.setattr(widget, "_box_from_selection", built.append)

    widget._sync_selection_button()
    assert not widget.selection_button.isEnabled()  # PyMOL panel hidden
    shown[0] = True
    cmd.user_selections = []
    widget._sync_selection_button()
    assert not widget.selection_button.isEnabled()  # no selection yet
    cmd.user_selections = ["sele"]
    widget._sync_selection_button()
    assert widget.selection_button.isEnabled()

    widget.selection_button.click()
    assert not widget.selection_row.isHidden() and widget.save_row.isHidden()
    assert widget.selection_button.isChecked()
    assert widget.selection_apply.isEnabled()  # 'sele' = receptor residues only
    assert "amdock_box_selection" in cmd.selections  # drawn while typing

    for text in ("sele or lig", "lig", "nothing", "(("):
        widget.selection_edit.setText(text)
        assert not widget.selection_apply.isEnabled(), text
        assert "amdock_box_selection" not in cmd.selections

    widget.selection_edit.setText("sele")
    widget.selection_apply.click()
    assert built == ["sele"]
    assert widget.selection_row.isHidden() and not widget.save_row.isHidden()
    assert not widget.selection_button.isChecked()
    assert "amdock_box_selection" not in cmd.selections

    widget.selection_button.click()
    shown[0] = False
    widget._sync_selection_button()  # PyMOL hidden under the editor: it closes
    assert widget.selection_row.isHidden() and not widget.selection_button.isEnabled()


def test_checking_a_site_docks_into_it_without_turning_the_others_off(grid_box_widget):
    """Multisite: the docking unit is (receptor, site, ligand), so a receptor may have more than
    one site checked — the checkbox is not a radio button."""
    widget = grid_box_widget
    item = lambda site_id: next(widget.site_tree.topLevelItem(r) for r in range(widget.site_tree.topLevelItemCount())
                                if widget.site_tree.topLevelItem(r).data(0, Qt.UserRole) == ("site", site_id))
    calls = []
    widget.runtime.binding_sites.set_site_active = lambda *, binding_site_id, active: calls.append(
        (binding_site_id, active))

    item(1).setCheckState(0, Qt.Checked)
    assert calls == [(1, True)]
    assert item(2).checkState(0) == Qt.Checked  # the one already docked into stays on

    item(2).setCheckState(0, Qt.Unchecked)
    assert calls[-1] == (2, False)


def test_a_new_working_box_can_be_discarded_back_to_the_active_site(grid_box_widget):
    from PySide6.QtGui import QKeySequence, QShortcut
    from PySide6.QtTest import QTest

    widget = grid_box_widget
    tree = widget.site_tree
    window_shortcut_events = []
    catalog_delete = QShortcut(QKeySequence.StandardKey.Delete, widget)
    catalog_delete.activated.connect(lambda: window_shortcut_events.append("activated"))
    catalog_delete.activatedAmbiguously.connect(lambda: window_shortcut_events.append("ambiguous"))

    widget._new_working_box()
    assert tree.currentItem().data(0, Qt.UserRole) == ("working", None)
    widget.show()
    widget.activateWindow()
    tree.setFocus()
    assert QTest.qWaitForWindowActive(widget)
    assert tree.hasFocus()
    QTest.keyClick(tree, Qt.Key.Key_Delete)
    assert tree.topLevelItemCount() == 2 and not widget._working.dirty
    assert tree.currentItem().data(0, Qt.UserRole) == ("site", 2)
    assert (widget.cx.value(), widget.cy.value(), widget.cz.value()) == (4.0, 5.0, 6.0)

    widget._new_working_box()
    tree.setCurrentItem(tree.topLevelItem(0))
    QTest.keyClick(tree, Qt.Key.Key_Delete)
    assert tree.topLevelItemCount() == 3 and widget._working.dirty
    assert tree.currentItem().data(0, Qt.UserRole) == ("site", 1)
    assert not window_shortcut_events


def test_a_box_from_a_ligand_is_saved_as_that_ligands_site(grid_box_widget, monkeypatch):
    """F3: Grid Box > Ligand used to save "Manual Site"/"manual"; a co-crystal box at import is a
    "ligand" site named after it. Same provenance, one story; a new box is manual again."""
    from amdockvs.ui.tools.binding_sites import box as box_module

    widget = grid_box_widget
    saved = []

    def save_site(**kwargs):
        saved.append(kwargs)
        return BindingSite(id=3, molecule_id=4, name=kwargs["name"], source=kwargs["source"])

    widget.runtime.binding_sites.save_site = save_site
    widget.runtime.binding_sites.suggest_box_from_ligand = lambda *, ligand_id: {
        "center": (1.0, 2.0, 3.0), "size": (18.0, 18.0, 18.0)}
    widget.runtime.binding_sites.references = {4: [(7, "SAR405")]}
    monkeypatch.setattr(box_module.QInputDialog, "getItem", lambda *_args: ("SAR405 (#7)", True))
    monkeypatch.setattr(box_module, "run_async", lambda work, done, **_kwargs: done(work()))

    widget._auto_box_from_ligand()
    working = widget.site_tree.topLevelItem(widget.site_tree.topLevelItemCount() - 1)
    assert (working.text(1), working.text(2)) == ("* Working Box", "ligand")
    widget._save_new_site()
    assert {key: saved[-1][key] for key in ("name", "source", "source_ref")} == {
        "name": "SAR405 site", "source": "ligand", "source_ref": "7"}

    widget._new_working_box()
    widget._save_new_site()
    assert {key: saved[-1][key] for key in ("name", "source", "source_ref")} == {
        "name": "Manual Site", "source": "manual", "source_ref": ""}


def test_set_grid_records_where_the_box_came_from():
    from amdockvs.docking.api import DockingAPI

    saved = []
    runtime = SimpleNamespace(
        _require_active_project=lambda: None,
        binding_sites=SimpleNamespace(save_site=lambda **kwargs: saved.append(kwargs) or BindingSite(
            id=5, molecule_id=4, center_x=0.0, center_y=0.0, center_z=0.0,
            size_x=20.0, size_y=20.0, size_z=20.0, extra_data=kwargs["extra_data"])),
    )
    api = DockingAPI.__new__(DockingAPI)
    api.runtime = runtime

    api.set_grid(receptor_id=4, center=(0.0, 0.0, 0.0), size=(20.0, 20.0, 20.0))
    api.set_grid(receptor_id=4, center=(0.0, 0.0, 0.0), size=(20.0, 20.0, 20.0),
                 name="SAR405 site", source="ligand", source_ref="7")
    assert [(row["name"], row["source"], row["source_ref"]) for row in saved] == [
        ("Manual Site", "manual", ""), ("SAR405 site", "ligand", "7")]


def test_a_loaded_site_brings_its_own_provenance_and_a_hand_edit_makes_it_manual(grid_box_widget, monkeypatch):
    """PR #121 review: ligand box -> load a P2Rank site -> Save as new saved the P2Rank geometry as
    "SAR405 site"/ligand/7. A loaded site's provenance travels with its geometry."""
    from amdockvs.ui.tools.binding_sites import box as box_module

    widget = grid_box_widget
    saved = []
    widget.runtime.binding_sites.save_site = lambda **kwargs: saved.append(kwargs) or BindingSite(id=9, molecule_id=4)
    widget.runtime.binding_sites.suggest_box_from_ligand = lambda *, ligand_id: {
        "center": (1.0, 2.0, 3.0), "size": (18.0, 18.0, 18.0)}
    widget.runtime.binding_sites.references = {4: [(7, "SAR405")]}
    monkeypatch.setattr(box_module.QInputDialog, "getItem", lambda *_args: ("SAR405 (#7)", True))
    monkeypatch.setattr(box_module, "run_async", lambda work, done, **_kwargs: done(work()))
    provenance = lambda: {key: saved[-1][key] for key in ("center", "name", "source", "source_ref")}

    widget._auto_box_from_ligand()
    widget._load_site_into_working(BindingSite(
        id=8, molecule_id=4, name="P2Rank pocket 1", source="p2rank", source_ref="1",
        center_x=40.0, center_y=41.0, center_z=42.0, size_x=15.0, size_y=15.0, size_z=15.0))
    widget._save_new_site()
    assert provenance() == {"center": (40.0, 41.0, 42.0), "name": "P2Rank pocket 1", "source": "p2rank",
                            "source_ref": "1"}

    widget._auto_box_from_ligand()
    widget.cx.setValue(5.0)  # moved by hand: no longer the ligand's box
    widget._save_new_site()
    assert provenance() == {"center": (5.0, 2.0, 3.0), "name": "Manual Site", "source": "manual", "source_ref": ""}


def test_ligand_box_offers_only_the_receptors_reference_ligands(grid_box_widget, monkeypatch):
    """Not the screening library: those ligands have no pose, and there can be 100k of them."""
    import amdockvs.ui.tools.binding_sites.box as box

    widget = grid_box_widget
    offered, told = [], []
    monkeypatch.setattr(box.QInputDialog, "getItem",
                        lambda *args: offered.append(args[3]) or ("", False))  # cancelled
    monkeypatch.setattr(box.QMessageBox, "information", lambda *args: told.append(args[2]))
    monkeypatch.setattr(box.QMessageBox, "warning", lambda *args: told.append(args[2]))

    widget.ligand_button.click()
    assert offered == [["RBQ (#9)"]] and told == []

    monkeypatch.setattr(widget.runtime.binding_sites, "references", {})
    widget.ligand_button.click()
    assert len(offered) == 1  # no list at all...
    assert "no reference ligand" in told[0]  # ...but the reason, and what to do instead

