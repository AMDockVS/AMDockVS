"""Everything that puts a structure on the PyMOL canvas: receptors, molecules, binding
sites, complexes and docking poses, plus the grid-box side panel that travels with them."""

from __future__ import annotations

import contextlib
import logging
import math

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtWidgets import QWidget
from ms_components.ms_pymol import clear_scene, frame, is_additive, prepare_scene, set_additive
from ms_components.ms_table import TableInteraction
from ms_components.ms_table.table_model import COLUMN_DEF_ROLE

from amdockvs.chemistry.structures import prepared_ligand_structures
from amdockvs.core.payloads import has_structure, payload_store
from amdockvs.project.summaries import DockingHitSummary
from amdockvs.ui.common.async_query import run_async
from amdockvs.ui.tools.pymol_ribbon import (
    PLDDT_BANDS,
    apply_ligand_atom_coloring,
    apply_receptor_atom_coloring,
    apply_receptor_ligand_atom_coloring,
    apply_scene_atom_coloring,
    fetch_structures,
    load_structure,
    set_pymol_scene_context,
)

_log = logging.getLogger(__name__)


def load_flexres(cmd, pose: tuple, name: str) -> str | None:
    """The side chains docked with a pose (its SD `flexres` property, a PDB block) as the object
    `name`, drawn beside the ligand; None when the pose was docked into a rigid receptor."""
    data = pose[0].decode("utf-8", "replace") if isinstance(pose[0], bytes) else str(pose[0])
    _, tag, rest = data.partition("> <flexres>\n")
    if not tag:
        return None
    cmd.load_raw(rest.split("\n\n", 1)[0] + "\nEND\n", "pdb", name)
    return name


SWAPS_POSE = "amdock_swaps_pose"  # Qt property of a table view whose rows are docked poses


def _swaps_pose(table) -> bool:
    prop = getattr(table, "property", None)
    return bool(prop(SWAPS_POSE)) if callable(prop) else False



def _molecule_ref(runtime, molecule, *, original: bool = False):
    """A molecule's structure as `_read` takes it: ("molecule", id, original, version), the
    version saying which write it is (`StructureStore.versions`), so an edit or a Build reloads.
    None for one whose structure is its inline record (read by `molecules.structure`)."""
    if molecule is None or getattr(molecule, "id", None) is None or not has_structure(molecule):
        return None
    mid = int(molecule.id)
    original = bool(original and getattr(molecule, "has_stored", False))  # none kept: its working form
    return "molecule", mid, original, runtime.molecules.structure_version(mid)


def _pose_ref(hit):
    """A hit's pose, else its ligand as it was given (a failed docking has no pose)."""
    return hit.pose_payload_id or ("molecule", hit.ligand_id, False, None)


def _fetch(runtime, refs: dict) -> dict:
    """{name: (bytes, kind)} of `refs`: payload ids, or molecules (`_molecule_ref`), read whichever
    form they hold. Blocking: off the GUI thread."""
    payloads = {name: int(ref) for name, ref in refs.items() if not isinstance(ref, tuple)}
    found = fetch_structures(payload_store(runtime), payloads) if payloads else {}
    for name, ref in refs.items():
        if isinstance(ref, tuple) and ref[0] == "prepared":
            if hit := prepared_ligand_structures(runtime, [ref[1]]).get(ref[1]):
                found[name] = hit
        elif isinstance(ref, tuple) and ref[0] == "model":
            data, kind = runtime.molecules.model_structure(ref[1])
            if data is not None:
                found[name] = (data, kind)
        elif isinstance(ref, tuple) and ref[1] is not None:
            # Both flags: the read falls back to the inline record when the store holds nothing.
            data, kind = runtime.molecules.structure({"id": ref[1], "has_stored": True, "has_current": True},
                                                     original=ref[2])
            if data is not None:
                found[name] = (data, kind)
    return found

class MolecularViewerController(QObject):
    catalog_molecule_shown = Signal(object)

    def __init__(self, window):
        super().__init__(window if isinstance(window, QWidget) else None)
        self.w = window
        self.grid_preview_enabled = True
        self._request = 0  # single selection keeps only the latest read; multiple selection keeps all
        self._loaded: dict[str, int | tuple[str, int]] = {}  # object name → stored structure identity
        self._pending_poses: dict[str, object] = {}  # pose object → ticket of its read in flight
        if isinstance(window, QWidget):
            self._table_input = TableInteraction(window)
            self._table_input.pressed.connect(self._on_table_pressed)

    def _on_table_pressed(self, view, index, modifiers) -> None:
        column = index.data(COLUMN_DEF_ROLE)
        if not hasattr(column, "field"):  # any item view in the window reaches here; others reuse the role
            column = None
        if column is None:
            if view.objectName() != "redocking_results":
                return
        elif column.field == "target_score" or column.field.startswith("ddg_"):
            return  # Off-target score cells edit a pose inside the existing comparison.
        # Shift (a range) and Ctrl (one more row) add to the selection, so they add to the scene.
        additive = bool(modifiers & (Qt.ShiftModifier | Qt.ControlModifier))
        if not additive and self._repeat_click(view, index):
            return
        self.select_table_row(view, additive=additive)

    def _repeat_click(self, view, index) -> bool:
        """The row pressed is the one row selected, the scene shows only what that row put there
        and still shows it: nothing will change, so the scene, camera and styles stay."""
        dock = self.w.pymol_dock
        cmd = getattr(dock, "cmd", None)
        if (cmd is None or view is not getattr(dock, "_amdock_selection_table", None)
                or getattr(dock, "_amdock_accumulated", False)):
            return False
        rows = view.selectionModel().selectedRows()
        return len(rows) == 1 and rows[0].row() == index.row() and bool(cmd.get_names("objects"))

    # -- reading structures --------------------------------------------------------

    def _later(self, work, then) -> None:
        """Read off the GUI thread; discard superseded single selections or a cleared scene."""
        if not is_additive(self.w.pymol_dock):
            self._request += 1
        request = self._request

        def done(result) -> None:
            if request == self._request:
                then(result)

        run_async(work, done, lambda error: _log.warning("PyMOL could not read its structures: %s", error))

    def select_table_row(self, table, *, additive: bool = False, restart: bool = False) -> None:
        """A row of `table` takes the scene. `additive` (Ctrl/Shift in the same table) adds to
        it; otherwise the scene starts over and the row's structures load additively. A table
        marked `SWAPS_POSE` keeps one pose on screen instead: a plain row there leaves the scene
        to its loader, which swaps the ligand and keeps the receptor and the camera.
        `restart` starts the scene over even when adding (several rows reloaded at once)."""
        dock = self.w.pymol_dock
        if dock is None:
            return
        current = getattr(dock, "_amdock_selection_table", None)
        additive = additive and (restart or table is current)
        if not additive and _swaps_pose(table):
            if restart or getattr(dock, "_amdock_accumulated", False) or not _swaps_pose(current):
                self.clear_scene()
            dock._amdock_selection_table = table
            dock._amdock_accumulated = False
            set_additive(dock, False)
            return
        if restart or not additive:
            self.clear_scene()
        dock._amdock_selection_table = table
        dock._amdock_accumulated = additive
        set_additive(dock, True)  # Replacement already cleared the scene above.

    def clear_scene(self) -> None:
        self._request += 1
        self._pending_poses.clear()
        dock = self.w.pymol_dock
        if dock is not None:
            dock._amdock_selection_table = None
            set_additive(dock, False)
        if dock is not None and dock.cmd is not None:
            dock._amdock_scene_epoch = getattr(dock, "_amdock_scene_epoch", 0) + 1
            try:
                clear_scene(dock)
            except Exception as error:
                _log.warning("PyMOL could not clear its scene: %s", error)

    def _read(self, wanted: dict, then) -> None:
        """`then({name: (bytes, kind)})` for what `wanted` names and is set: payload ids, or
        molecules (`_molecule_ref`)."""
        refs = {name: ref for name, ref in wanted.items() if ref}
        if not refs:
            if not is_additive(self.w.pymol_dock):
                self._request += 1
            then({})
            return
        runtime = self.w.runtime
        self._later(lambda: _fetch(runtime, refs), then)

    # -- grid box ------------------------------------------------------------------

    def set_grid_preview_enabled(self, enabled: bool) -> None:
        self.grid_preview_enabled = bool(enabled)
        if self.w.grid_dock is not None:
            self.w.grid_dock.set_auto_preview_enabled(self.grid_preview_enabled)
        if not self.grid_preview_enabled:
            self.hide_grid_panel()

    def show_grid_panel(self) -> None:
        if self.w.pymol_dock is not None:
            self.w.pymol_dock.set_side_panel_visible(True)

    def hide_grid_panel(self) -> None:
        if self.w.pymol_dock is not None:
            self.w.pymol_dock.set_side_panel_visible(False)

    # -- receptors -----------------------------------------------------------------

    @staticmethod
    def _receptor_pymol_name(receptor) -> str:
        return f"receptor_{int(getattr(receptor, 'id', 0) or 0)}"

    def focus_receptor_in_pymol(self, receptor) -> None:
        """Load a receptor into PyMOL and draw its active binding-site box.

        Used by Docking Studio when a receptor is marked: structure + grid box show together.
        PyMOL is a hard dependency, so pymol_dock/grid_dock are assumed present.
        """
        if receptor is None or not bool(getattr(receptor, "is_receptor", False)):
            return
        # Details + grid side panel (set_molecule, show_grid_panel).
        self.w.aux.show_catalog_selection_details("receptor", receptor)
        if self.w.pymol_dock is None:  # headless / PyMOL failed to load: details panel is enough
            return
        ref = _molecule_ref(self.w.runtime, receptor)
        if self._already_shown(self._receptor_pymol_name(receptor), ref):
            self._show_receptor(receptor, {})  # loaded already: only the box and its camera
            return
        self._read({"receptor": ref}, lambda found: self._show_receptor(receptor, found, ref))

    def _show_receptor(self, receptor, found: dict, ref=None) -> None:
        cmd = self.w.pymol_dock.cmd
        name = self._receptor_pymol_name(receptor)
        if "receptor" in found:
            try:
                self.w.pymol_dock.show()
                prepare_scene(self.w.pymol_dock, name)
                load_structure(cmd, found["receptor"], name)
                self._loaded[name] = ref
                apply_receptor_atom_coloring(cmd, name)
                cmd.zoom("all", 3)
                cmd.orient(name)
                set_pymol_scene_context(
                    self.w.pymol_dock,
                    "receptor",
                    target=name,
                    selections={"receptor": name},
                    default_preset="amdockvs.receptor",
                )
            except Exception:
                pass
        # Draw the box AFTER loading the structure (delete('all') above would wipe it otherwise).
        active_id = int(self.w.runtime.binding_sites.active_site_id(int(receptor.id or 0)) or 0)
        if active_id > 0:
            self.w.grid_dock.focus_binding_site(receptor, site_id=active_id, ensure_selected=True)
            geometry = self.w.grid_dock.active_box_geometry()
            if geometry is not None:
                self._orient_camera_to_box(cmd, geometry[0], geometry[1])

    @staticmethod
    def _orient_camera_to_box(cmd, center, size, *, axis: str = "x") -> None:
        """Point the camera at the active box down one axis (default +x) so a box face fronts the
        viewer, framed to the box. ponytail: canonical +x view via set_view; if a face lands
        mirrored, flip the sign row here — needs one visual check.

        The distance is the one ms_components `frame()` picks: the box's half extent over
        tan(fov/2), corrected for the panel's aspect, plus its half depth."""
        cx, cy, cz = (float(center[0]), float(center[1]), float(center[2]))
        span = max(1.0, float(max(size)))
        # Rotation looking down +x: world +x -> toward viewer (+z), +y right, +z up.
        rotations = {
            "x": (0.0, 0.0, -1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0),
            "y": (1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 1.0, 0.0),
            "z": (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0),
        }
        rotation = rotations.get(str(axis).lower(), rotations["x"])
        half = [float(value) / 2.0 for value in size]
        # The box's half extent along each camera axis (+ frame()'s 2 Å buffer).
        half_x, half_y, half_z = (
            sum(half[i] * abs(rotation[3 * i + j]) for i in range(3)) + 2.0 for j in range(3)
        )
        width, height = 1, 1
        fov = 20.0  # PyMOL's default
        with contextlib.suppress(Exception):
            width, height = cmd.get_viewport()
            fov = float(cmd.get("field_of_view"))
        tan = math.tan(math.radians(fov / 2.0))
        distance = max(half_y, half_x * height / max(1, width)) / tan + half_z
        view = (
            *rotation,
            0.0, 0.0, -distance,
            cx, cy, cz,
            max(1.0, distance - span), distance + span, 0.0,
        )
        with contextlib.suppress(Exception):
            cmd.set_view(view)

    def highlight_receptor_residue(self, receptor_id: int, chain: str, resnum: int) -> None:
        """Show+color a single residue as sticks on the loaded receptor (flexible-residue pick)."""
        cmd = self.w.pymol_dock.cmd
        selection = f"receptor_{int(receptor_id or 0)}"
        if str(chain or "").strip():
            selection += f" and chain {chain}"
        selection += f" and resi {int(resnum)}"
        try:
            cmd.select("amdock_flex_sel", f"({selection})")
            cmd.show("sticks", "amdock_flex_sel")
            cmd.color("orange", "amdock_flex_sel")
            cmd.zoom("amdock_flex_sel", 5)
        except Exception:
            return

    def show_diagram_residue(self, hit: DockingHitSummary, key: str, diagram) -> None:
        """A residue picked in the 2D diagram: sticks, zoom and its contacts drawn in 3D."""
        from amdockvs.ui.viewers.interactions_3d import show_residue_interactions

        self._on_pose(hit, lambda cmd, receptor_obj, ligand_obj: show_residue_interactions(
            cmd, receptor_obj=receptor_obj, ligand_obj=ligand_obj, key=key, diagram=diagram))

    def show_interaction(self, hit: DockingHitSummary, contact) -> None:
        """One contact picked in Selected Result's interaction table, drawn in its type's colour."""
        from amdockvs.ui.viewers.interactions_3d import show_interaction

        self._on_pose(hit, lambda cmd, receptor_obj, ligand_obj: show_interaction(
            cmd, receptor_obj=receptor_obj, ligand_obj=ligand_obj, contact=contact))

    def _pose_objects(self, hit) -> tuple[str, str]:
        receptor = f"receptor_{hit.receptor_id}"
        ligand = "amdock_result_pose"
        if is_additive(self.w.pymol_dock):
            # Every pose gets its own ligand object, but poses docked into the same prepared
            # receptor share one receptor object: a copy per pose put N identical cartoons on
            # screen and made each added pose cost more than the last.
            if hit.receptor_payload_id:
                receptor += f"_payload_{hit.receptor_payload_id}"
            ligand += f"_{hit.receptor_id}_pose_{hit.pose_payload_id or f'input{hit.ligand_id}'}"
        return receptor, ligand

    def shows_hit(self, hit: DockingHitSummary) -> bool:
        """This pose is on screen already, with its receptor: loading it again would only reset
        the camera and the styles."""
        cmd = getattr(self.w.pymol_dock, "cmd", None)
        receptor_obj, ligand_obj = self._pose_objects(hit)
        return (cmd is not None and self._holds(cmd, receptor_obj) and self._holds(cmd, ligand_obj)
                and self._loaded.get(ligand_obj) == _pose_ref(hit))

    def _on_pose(self, hit: DockingHitSummary, draw) -> None:
        cmd = getattr(self.w.pymol_dock, "cmd", None)
        receptor_obj, ligand_obj = self._pose_objects(hit)
        if cmd is None or not self._holds(cmd, receptor_obj) or not self._holds(cmd, ligand_obj):
            return  # ponytail: docked poses only; a redocking hit loads under other names
        with contextlib.suppress(Exception):
            draw(cmd, receptor_obj, ligand_obj)

    def sync_to_active_view(self, view_id: str | None) -> None:
        """PyMOL follows the active tab: a structural view shows its first row; any other
        view (or an empty table) clears PyMOL so it never keeps showing a stale molecule."""
        if self.w.pymol_dock is None:
            return
        self.clear_scene()
        widget = self.w.central_widget.open_view(view_id) if view_id else None
        hook = getattr(widget, "show_active_in_pymol", None)
        if callable(hook):
            table = getattr(widget, "table", None)
            if table is not None:
                self.select_table_row(table.view)
            hook()
            return

    # -- docking poses -------------------------------------------------------------

    def load_hit(self, hit: DockingHitSummary, pose_rank: int = 1) -> None:
        dock = self.w.pymol_dock
        if dock is None or getattr(dock, "cmd", None) is None:
            return
        if str(getattr(hit, "run_kind", "") or "").strip().lower() == "redocking" and (
            hit.pose_payload_id or hit.reference_ligand_payload_id or hit.ligand_id
        ):
            self._load_redocking_hit(dock, hit)
            return
        self._load_docked_hit(dock, hit)

    def remove_hit(self, hit: DockingHitSummary) -> bool:
        """Take one docked pose out of a scene shared by several (a row left the selection):
        its ligand, side chains and contacts go, the receptor and the other poses stay.
        False for a redocking hit, whose objects are named otherwise: the caller restarts."""
        cmd = getattr(self.w.pymol_dock, "cmd", None)
        if cmd is None or str(getattr(hit, "run_kind", "") or "").strip().lower() == "redocking":
            return False
        from amdockvs.ui.viewers.interactions_3d import clear_pick, interaction_group

        receptor_obj, ligand_obj = self._pose_objects(hit)
        self._pending_poses.pop(ligand_obj, None)  # a read still in flight is dropped on arrival
        with contextlib.suppress(Exception):
            if interaction_group(receptor_obj, ligand_obj) in cmd.get_names("objects"):
                clear_pick(cmd, receptor_obj)  # the picked contact was this pose's
            cmd.delete(ligand_obj)
            cmd.delete(f"{ligand_obj}_flexres")
        self._loaded.pop(ligand_obj, None)
        self._forget_removed_objects()
        return True

    def _forget_removed_objects(self) -> None:
        """Drop deleted objects from the scene context's roles. The next pose added merges the
        roles as PyMOL selections, and one name PyMOL no longer knows fails the whole
        selection: every earlier pose would fall out of the scene's styling and zoom."""
        import re

        dock = self.w.pymol_dock
        context = getattr(dock, "scene_context", None)
        setter = getattr(dock, "set_scene_context", None)
        if context is None or not callable(setter):
            return
        existing = set(dock.cmd.get_names("objects"))
        roles = {}
        for role, selection in dict(context.selections or {}).items():
            names = [n for n in re.split(r"[\s()]+", str(selection)) if n and n.lower() != "or"]
            kept = [n for n in names if n in existing]
            if kept:
                roles[role] = " or ".join(kept)
        objects = list(dict.fromkeys(n for selection in roles.values() for n in selection.split(" or ")))
        with contextlib.suppress(Exception):
            setter(context.kind, target=" or ".join(objects) or "all", selections=roles,
                   default_preset=context.default_preset, grid_labels=dict(context.grid_labels or {}))

    def _load_docked_hit(self, dock, hit: DockingHitSummary, *, with_receptor: bool = False) -> None:
        cmd = dock.cmd
        receptor_obj, ligand_obj = self._pose_objects(hit)
        # Results are grouped by receptor, so load it ONCE: only read and reload it when it
        # changes, then just swap the ligand pose. Ask PyMOL what it actually holds instead of
        # remembering what we loaded: switching tabs runs cmd.delete("all") (sync_to_active_view),
        # and a cached "receptor N is already loaded" flag then hides the receptor for the rest of
        # the session.
        wanted = {"pose": _pose_ref(hit)}  # else the undocked input
        if with_receptor or not self._holds(cmd, receptor_obj):
            wanted["receptor"] = hit.receptor_payload_id or ("molecule", hit.receptor_id, False, None)
        # In a shared scene, remove_hit withdraws the ticket: a read that lands after its row
        # left the selection (a fast drag) must not bring the pose back.
        ticket = object()
        if is_additive(dock):
            self._pending_poses[ligand_obj] = ticket

        def show(found: dict) -> None:
            if is_additive(dock) and self._pending_poses.get(ligand_obj) is not ticket:
                return
            self._pending_poses.pop(ligand_obj, None)
            try:
                dock.show()
                swapped = False
                if not self._holds(cmd, receptor_obj):
                    if "receptor" not in found and not with_receptor:
                        # Cleared while the pose was being read: ask again, receptor included.
                        self._load_docked_hit(dock, hit, with_receptor=True)
                        return
                    prepare_scene(dock, receptor_obj, ligand_obj)
                    if "receptor" in found:
                        load_structure(cmd, found["receptor"], receptor_obj)
                        apply_receptor_atom_coloring(cmd, receptor_obj)
                        cmd.zoom(receptor_obj, 3)
                else:
                    # keep the receptor; replace only the pose. The contact picked for the
                    # previous pose (its residue's sticks and label, its dashes) goes with it.
                    from amdockvs.ui.viewers.interactions_3d import clear_pick, interaction_group
                    clear_pick(cmd, receptor_obj)
                    cmd.delete(ligand_obj)
                    cmd.delete(f"{ligand_obj}_flexres")
                    cmd.delete(interaction_group(receptor_obj, ligand_obj))
                    swapped = True
                if "pose" in found:
                    # each pose is its own payload: one state
                    load_structure(cmd, found["pose"], ligand_obj, zoom=0 if swapped else -1)
                    self._loaded[ligand_obj] = wanted["pose"]
                    try:
                        cmd.show("sticks", ligand_obj)
                        apply_ligand_atom_coloring(cmd, ligand_obj)
                        if not swapped:  # a swapped pose keeps the camera the receptor had
                            cmd.zoom(ligand_obj, 5)
                    except Exception:
                        pass
                selections = {"receptor": receptor_obj}
                flexres = load_flexres(cmd, found["pose"], f"{ligand_obj}_flexres") if "pose" in found else None
                if "pose" in found:
                    selections["ligand"] = f"({ligand_obj} or {flexres})" if flexres else ligand_obj
                set_pymol_scene_context(
                    dock,
                    "docking_pose",
                    target="all",
                    selections=selections,
                    default_preset="amdockvs.complex",
                )
                if flexres:
                    apply_receptor_atom_coloring(cmd, flexres)
            except Exception:
                return

        self._read(wanted, show)

    @staticmethod
    def _holds(cmd, name: str) -> bool:
        try:
            return name in set(cmd.get_names("objects"))
        except Exception:
            return False

    def _load_redocking_hit(self, dock, hit: DockingHitSummary) -> None:
        cmd = dock.cmd
        # The same payload docked and measured against: one receptor on the canvas, not two.
        same_receptor = bool(hit.reference_receptor_payload_id) and (
            hit.reference_receptor_payload_id == hit.receptor_payload_id
        )
        wanted = {
            "pose": hit.pose_payload_id,
            "reference_ligand": hit.reference_ligand_payload_id or ("molecule", hit.ligand_id, True, None),
            "reference_receptor": hit.reference_receptor_payload_id,
            "receptor": hit.receptor_payload_id,
        }

        def show(found: dict) -> None:
            try:
                dock.show()
                suffix = (f"_{hit.pose_payload_id or hit.reference_ligand_payload_id or f'input{hit.ligand_id}'}"
                          if is_additive(dock) else "")
                reference_receptor_obj = f"redock_reference_receptor{suffix}"
                docking_receptor_obj = f"redock_docking_receptor{suffix}"
                reference_ligand_obj = f"redock_reference_ligand{suffix}"
                docked_pose_obj = f"redock_docked_pose{suffix}"
                prepare_scene(dock, reference_receptor_obj, docking_receptor_obj,
                                    reference_ligand_obj, docked_pose_obj)
                receptor_objs: list[str] = []
                if "reference_receptor" in found:
                    load_structure(cmd, found["reference_receptor"], reference_receptor_obj)
                    apply_receptor_atom_coloring(cmd, reference_receptor_obj)
                    receptor_objs.append(reference_receptor_obj)
                if "receptor" in found and not same_receptor:
                    if "reference_receptor" in found:
                        load_structure(cmd, found["receptor"], docking_receptor_obj)
                        apply_receptor_atom_coloring(cmd, docking_receptor_obj)
                        receptor_objs.append(docking_receptor_obj)
                        with contextlib.suppress(Exception):
                            cmd.align(docking_receptor_obj, reference_receptor_obj)
                    else:
                        load_structure(cmd, found["receptor"], reference_receptor_obj)
                        apply_receptor_atom_coloring(cmd, reference_receptor_obj)
                        receptor_objs.append(reference_receptor_obj)
                ligand_objs: list[str] = []
                if "reference_ligand" in found:
                    load_structure(cmd, found["reference_ligand"], reference_ligand_obj)
                    ligand_objs.append(reference_ligand_obj)
                if "pose" in found:
                    load_structure(cmd, found["pose"], docked_pose_obj)  # each pose is its own payload: one state
                    ligand_objs.append(docked_pose_obj)
                for obj in ligand_objs:
                    with contextlib.suppress(Exception):
                        cmd.show("sticks", obj)
                        # Reference ligand takes the receptor's coloring so it reads as "the known
                        # answer in context" and the docked pose (ligand coloring) is the one that
                        # stands out. ponytail: exact palette TBD — reusing the two existing schemes.
                        if obj == reference_ligand_obj:
                            apply_receptor_atom_coloring(cmd, obj)
                        else:
                            apply_ligand_atom_coloring(cmd, obj)
                # Orient on the ligand zone but pull back (generous buffer) so the pose sits in
                # context, not literally in the viewer's face.
                if ligand_objs:
                    ligand_sel = " or ".join(ligand_objs)
                    with contextlib.suppress(Exception):
                        cmd.orient(ligand_sel)
                        cmd.zoom(ligand_sel, 8.0)
                else:
                    with contextlib.suppress(Exception):
                        cmd.zoom("all", 3)
                set_pymol_scene_context(
                    dock,
                    "redocking",
                    target="all",
                    selections={
                        "receptor": " or ".join(receptor_objs) or "polymer.protein",
                        "ligand": " or ".join(ligand_objs),
                    },
                    default_preset="amdockvs.complex",
                    # Every complex loads under the same object names, so a remembered camera
                    # belongs to whichever complex was shown before, in its own frame.
                    restore_view=False,
                )
            except Exception:
                return

        self._read(wanted, show)

    # -- shown from the Details panel ----------------------------------------------

    def show_payload(self, payload_id: int, object_name: str) -> None:
        """One stored structure, alone on the canvas."""
        dock = self.w.pymol_dock
        if dock is None or getattr(dock, "cmd", None) is None or not payload_id:
            return
        self.clear_scene()
        loaded_object = str(object_name or "selected_file")

        def show(found: dict) -> None:
            if "structure" not in found:
                return
            cmd = dock.cmd
            try:
                dock.show()
                prepare_scene(dock, loaded_object)
                load_structure(cmd, found["structure"], loaded_object)
                apply_scene_atom_coloring(self.w)
                cmd.zoom("all", 3)
                set_pymol_scene_context(
                    dock,
                    "generic",
                    target=loaded_object,
                    selections={"molecule": loaded_object},
                )
            except Exception:
                return

        self._read({"structure": payload_id}, show)

    def show_catalog_molecule(
        self,
        molecule,
        *,
        source: str,
        object_prefix: str,
        details_kind: str,
        orient: bool,
    ) -> None:
        """Show a catalog row while preserving its established object name policy."""
        self.w.aux.show_catalog_selection_details(details_kind, molecule)
        self._show_molecule(
            molecule,
            source=source,
            object_prefix=object_prefix,
            orient=orient,
            then=self.catalog_molecule_shown.emit,
        )

    def show_molecule(self, molecule, mode: str) -> None:
        self._show_molecule(
            molecule,
            source="current" if str(mode or "").strip().lower() == "current" else "stored",
            object_prefix=self._displayed_molecule_prefix(molecule),
            orient=True,
        )

    def show_plddt(self, molecule, model_id: int | None = None) -> None:
        if molecule is None:
            return
        prefix = self._displayed_molecule_prefix(molecule)
        ref = ("model", int(model_id)) if model_id is not None else None
        self._show_molecule(molecule, source="current", object_prefix=prefix, orient=True, ref=ref,
                            then=lambda row: self._color_plddt(row, object_prefix=prefix))

    def _displayed_molecule_prefix(self, molecule) -> str:
        """Details actions reuse the catalog object's name instead of overlaying a copy."""
        cmd = getattr(self.w.pymol_dock, "cmd", None)
        if cmd is not None:
            for prefix in ("receptor", "molecule"):
                if self._holds(cmd, f"{prefix}_{getattr(molecule, 'id', 'selected')}"):
                    return prefix
        return "molecule"

    def _color_plddt(self, molecule, *, object_prefix: str = "molecule") -> None:
        cmd = getattr(self.w.pymol_dock, "cmd", None)
        if cmd is None:
            return
        name = f"{object_prefix}_{getattr(molecule, 'id', 'selected')}"
        for color_name, rgb, condition, _legend in PLDDT_BANDS:
            cmd.set_color(color_name, [value / 255 for value in rgb])
            cmd.color(color_name, f"{name} and {condition}")

    def _already_shown(self, object_name: str, payload_id) -> bool:
        """The same structure under the same name is still shown: a repeat click reloads nothing
        and keeps the camera and representation the user left."""
        cmd = self.w.pymol_dock.cmd
        try:
            enabled = set(cmd.get_names("objects", enabled_only=1))
        except Exception:
            return False
        return self._loaded.get(object_name) == payload_id and object_name in enabled

    def _structure_id(self, molecule, source: str):
        """What a molecule shows for `source` (`_molecule_ref`): "stored" is the input as imported
        when the molecule kept it, anything else its working form."""
        return _molecule_ref(self.w.runtime, molecule, original=source == "stored")

    def _show_molecule(
        self,
        molecule,
        *,
        source: str,
        object_prefix: str,
        orient: bool,
        then=None,
        ref=None,  # a structure ref (`_fetch`); default the molecule's
        structure: tuple[bytes, str] | None = None,
    ) -> None:
        if structure is None and not ref and not has_structure(molecule):
            data, kind = self.w.runtime.molecules.structure(molecule)  # its inline record
            structure = (data, kind) if data else None
            if (structure is None and source != "stored" and getattr(molecule, "id", None) is not None
                    and (getattr(molecule, "is_ligand", False) or getattr(molecule, "is_reference", False))):
                ref = ("prepared", int(molecule.id))
        identity = ((getattr(molecule, "preview_key", None) or ("record", getattr(molecule, "id", None)))
                    if structure is not None
                    else ref or self._structure_id(molecule, str(source or "").strip().lower()))
        if not identity:
            log = _log.warning if getattr(molecule, "has_3d", False) else _log.debug
            log("Molecule %s has no %s structure stored", getattr(molecule, "id", None), source)
            return
        dock = self.w.pymol_dock
        if dock is None or getattr(dock, "cmd", None) is None:
            return
        object_name = f"{object_prefix}_{getattr(molecule, 'id', 'selected')}"
        if self._already_shown(object_name, identity):
            dock.show()
            if then is not None:
                then(molecule)
            return

        def show(found: dict) -> None:
            # An overlapping refresh may have finished reading and shown the same payload.
            if self._already_shown(object_name, identity):
                return
            cmd = dock.cmd
            try:
                dock.show()
                prepare_scene(dock, object_name)
                load_structure(cmd, found["structure"], object_name)
                self._loaded[object_name] = identity
                if bool(getattr(molecule, "is_ligand", False)):
                    context_kind = "ligand"
                    context_role = "ligand"
                    default_preset = "amdockvs.ligand"
                    try:
                        cmd.show("sticks", object_name)
                        apply_ligand_atom_coloring(cmd, object_name)
                    except Exception:
                        pass
                elif bool(getattr(molecule, "is_receptor", False)):
                    context_kind = "receptor"
                    context_role = "receptor"
                    default_preset = "amdockvs.receptor"
                    apply_receptor_atom_coloring(cmd, object_name)
                else:
                    context_kind = "generic"
                    context_role = "molecule"
                    default_preset = ""
                    apply_scene_atom_coloring(self.w)
                cmd.zoom(object_name, 3)
                if orient:
                    try:
                        # orient keeps the axis signs nearest the current view: after the turn
                        # below, a second click would land on the mirror solution (180° flip).
                        cmd.reset()
                        cmd.orient(object_name)
                        width, height = cmd.get_viewport()
                        if height > width:
                            cmd.turn("z", 90)  # orient lays the long axis across; a tall panel wants it upright
                    except Exception:
                        pass
                frame(cmd, object_name)
                set_pymol_scene_context(
                    dock,
                    context_kind,
                    target=object_name,
                    selections={context_role: object_name},
                    default_preset=default_preset,
                    # Oriented means framed whole: a view remembered from a zoom (or from Docking
                    # Studio's box camera, same object name) must not replace it.
                    restore_view=not orient,
                )
            except Exception:
                _log.exception("PyMOL could not show %s", object_name)
                return
            # delete("all") above wiped the box: a receptor brings its active site back with it.
            is_receptor = bool(getattr(molecule, "is_receptor", False)) and getattr(self.w, "grid_dock", None)
            active_id = int(self.w.runtime.binding_sites.active_site_id(int(molecule.id or 0)) or 0) if is_receptor else 0
            if active_id:
                self.w.grid_dock.focus_binding_site(molecule, site_id=active_id, ensure_selected=True)
            if then is not None:
                then(molecule)

        if structure is not None:
            show({"structure": structure})
        else:
            def show_if_found(found: dict) -> None:
                if "structure" in found:
                    show(found)
                elif identity[0] == "prepared":
                    _log.debug("Molecule %s has no stored coordinates or docking preparation", molecule.id)

            self._read({"structure": identity}, show_if_found)

    def show_binding_site(self, molecule, site) -> None:
        dock = self.w.pymol_dock
        if dock is None or getattr(dock, "cmd", None) is None:
            return
        receptor_name = f"receptor_{getattr(molecule, 'id', 'selected')}"

        def show(found: dict) -> None:
            cmd = dock.cmd
            if "receptor" not in found:
                return
            try:
                dock.show()
                prepare_scene(dock, receptor_name)
                load_structure(cmd, found["receptor"], receptor_name)
                apply_receptor_atom_coloring(cmd, receptor_name)
                cmd.zoom(receptor_name, 3)
                set_pymol_scene_context(
                    dock,
                    "receptor",
                    target=receptor_name,
                    selections={"receptor": receptor_name},
                    default_preset="amdockvs.receptor",
                )
            except Exception:
                return
            if self.w.grid_dock is not None:
                try:
                    self.w.grid_dock.focus_binding_site(
                        molecule,
                        site_id=int(getattr(site, "id", 0) or 0),
                        ensure_selected=True,
                    )
                    self.show_grid_panel()
                except Exception:
                    pass

        self._read({"receptor": _molecule_ref(self.w.runtime, molecule)}, show)

    def show_complex(self, pair) -> bool:
        """Start showing a pair; True when PyMOL took the request (it draws once the bytes are read)."""
        dock = self.w.pymol_dock
        if dock is None or getattr(dock, "cmd", None) is None:
            return False
        runtime = self.w.runtime
        molecules = runtime.molecules
        pair_id = int(getattr(pair, "id", 0) or 0)

        def work():
            # The pair's snapshots, else the molecules' own forms: all read here, off the GUI thread.
            ligand = molecules.get(int(getattr(pair, "ligand_molecule_id", 0) or 0))
            receptor = molecules.get(int(getattr(pair, "receptor_molecule_id", 0) or 0))
            wanted = {
                "receptor": getattr(pair, "reference_receptor_payload_id", None)
                or (("molecule", int(receptor.id), False, None) if receptor is not None else None),
                "ligand": getattr(pair, "reference_ligand_payload_id", None)
                or (("molecule", int(ligand.id), True, None) if ligand is not None else None),
            }
            return _fetch(runtime, {name: ref for name, ref in wanted.items() if ref}), receptor

        def show(result) -> None:
            found, receptor = result
            if "receptor" not in found:
                return
            cmd = dock.cmd
            try:
                dock.show()
                receptor_obj = f"complex_receptor_{pair_id}"
                ligand_obj = f"complex_ligand_{pair_id}"
                prepare_scene(dock, receptor_obj, ligand_obj)
                load_structure(cmd, found["receptor"], receptor_obj)
                if "ligand" in found:
                    load_structure(cmd, found["ligand"], ligand_obj)
                    try:
                        cmd.show("sticks", ligand_obj)
                        apply_receptor_ligand_atom_coloring(
                            cmd,
                            receptor_selection=receptor_obj,
                            ligand_selections=[ligand_obj],
                        )
                        cmd.orient(ligand_obj)
                    except Exception:
                        pass
                else:
                    apply_receptor_atom_coloring(cmd, receptor_obj)
                cmd.zoom("all", 3)
                selections = {"receptor": receptor_obj}
                if "ligand" in found:
                    selections["ligand"] = ligand_obj
                set_pymol_scene_context(
                    dock,
                    "complex",
                    target="all",
                    selections=selections,
                    default_preset="amdockvs.complex",
                )
            except Exception:
                return
            if receptor is not None and self.w.grid_dock is not None:
                try:
                    self.w.grid_dock.focus_binding_site(
                        receptor,
                        site_id=int(getattr(pair, "binding_site_id", 0) or 0),
                        ensure_selected=True,
                    )
                    self.show_grid_panel()
                except Exception:
                    pass

        self._later(work, show)
        return True
