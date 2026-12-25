from __future__ import annotations

from dataclasses import replace
from typing import Any
from html import escape
from weakref import ref

from PySide6.QtCore import QSize, Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QScrollArea,
    QSpinBox,
    QStackedWidget,
    QWidget,
)
from ms_flow.strata import IdSet
from amdockvs.chemistry.conformers import DEFAULT_EMBED_TIMEOUT_S
from amdockvs.ui.common.async_query import run_async
from amdockvs.ui.common.failures import recover_with, show_failures
from amdockvs.ui.common.job_follower import JobFollower
from amdockvs.ui.common.naming import NAMED, about
from amdockvs.ui.common.widgets import add_run_on, gate_workflow_save, split_button
from ms_components.tool_panel import ToolPanel
from amdockvs.ui.catalog.common import BoundTableWidget
from amdockvs.binding_sites.repository import site_name_expr
from amdockvs.docking.api import MissingLigand3DError
from amdockvs.docking.engines.programs import list_docking_programs
from amdockvs.models import prep_table
from ms_components.ms_table import (
    AlignHint,
    ColumnDef,
    ColumnKind,
    FilterOperator,
    FilterSpec,
    SortSpec,
    TableConfig,
    TableLoadMode,
)
from amdockvs.ui.view_ids import BUILD_ID, LIGANDS_VIEW_ID, RECEPTOR_VIEW_ID
from amdockvs.ui.tools.docking.prep_check import Choice, Section, ask_checks
from amdockvs.ui.tools.docking.protocol_editor import NO_PROGRAM_SELECTED

# Why "Flexible residues" is off before any receptor is picked (see _set_flex_available).
_FLEX_NEEDS_RECEPTOR = "Select a receptor in the table to set its flexible residues."


def _clone_combo(source: QComboBox, parent: QWidget) -> QComboBox:
    """The same options and selection as `source`, in a combo of its own."""
    combo = QComboBox(parent)
    for index in range(source.count()):
        combo.addItem(source.itemText(index), source.itemData(index))
    combo.setCurrentIndex(source.currentIndex())
    return combo


def _first_warning(value) -> str:
    """The first of a row's warnings (one per line), saying when there are more: the tooltip
    has them all."""
    lines = str(value or "").splitlines()
    if not lines:
        return "—"
    return lines[0] + (f" (+{len(lines) - 1} more)" if len(lines) > 1 else "")


class _FitHeightScroll(QScrollArea):
    """A scroll area that asks for the height its page needs at the width it is given, so the
    page shows whole and only scrolls when the step itself has no room left. A wrapped note
    grows the page: with a fixed floor it pushed the last options below a fold of their own."""

    def minimumSizeHint(self) -> QSize:  # noqa: N802 - Qt override
        hint = super().minimumSizeHint()
        page = self.widget()
        if page is None:
            return hint
        width = self.viewport().width()
        need = page.heightForWidth(width) if page.hasHeightForWidth() else -1
        return QSize(hint.width(), max(hint.height(), need if need > 0 else page.sizeHint().height()))

    def resizeEvent(self, event) -> None:  # noqa: N802 - Qt override
        super().resizeEvent(event)
        if event.size().width() != event.oldSize().width():
            self.updateGeometry()  # narrower wraps the note onto more lines: ask again


def _cofactor_summary(found: dict[int, tuple[str, tuple[str, ...]]], total: int) -> tuple[str, bool]:
    """(one line of rich text, whether it speaks of more than one cofactor). Counts, not lists:
    a proteome in scope can have thousands of receptors with a cofactor, and a note that named
    them would be the whole page. One receptor is named, as it is all there is to say."""
    tally: dict[str, int] = {}
    for _name, codes in found.values():
        for code in codes:
            tally[code] = tally.get(code, 0) + 1
    common = sorted(tally, key=lambda code: (-tally[code], code))
    codes = ", ".join(common[:3]) + (f", +{len(common) - 3} more" if len(common) > 3 else "")
    if len(found) == 1:
        (name, _codes), = found.values()
        return f"{escape(name)} carries <b>{codes}</b>", len(common) > 1
    of = f" of {total:,}" if total > len(found) else ""
    return f"{len(found):,}{of} receptors carry a cofactor (<b>{codes}</b>)", True


def _prep_table_config(*, role_type: str) -> TableConfig:
    """Per-(molecule, family) preparation status, from `ligand_preps` or `receptor_preps`."""
    model, molecule_column, payload_column = prep_table(role_type)
    model_fields = getattr(model, "model_fields", {})
    # Receptors only: a ready receptor can still carry a residue ms_adtools could not type or
    # charged to a fraction, and the PDBQT itself cannot say so.
    warnings_column = [
        ColumnDef(
            "warnings",
            label="Warnings",
            width=360,
            filterable=False,
            formatter=_first_warning,
            tooltip=lambda row: row.get("warnings") or None,
        ),
    ] if "warnings" in model_fields else []
    # Receptors only: one is prepared once per site with flexible side chains (carving them
    # rewrites the rigid file), so the same molecule shows up in several rows.
    site_column = [
        ColumnDef("binding_site_id", label="Site", width=90, filterable=False, expr=site_name_expr(model),
                  formatter=lambda value: str(value or "") or "rigid"),
    ] if "binding_site_id" in model_fields else []
    return TableConfig(
        model_class=model,
        columns=[
            ColumnDef(molecule_column, label="Molecule", width=90, sortable=True, filterable=True,
                      align=AlignHint.RIGHT),
            *site_column,
            # Known families derived from the program registry — no static list to fall out of sync.
            ColumnDef("family", label="Family", width=120, sortable=True, filterable=True,
                      kind=ColumnKind.CHOICE,
                      choices=tuple(sorted({spec.preparation_engine for spec in list_docking_programs()}))),
            ColumnDef(
                payload_column,
                label="Prepared",
                width=90,
                filterable=False,
                align=AlignHint.CENTER,
                formatter=lambda value: "✓" if value else "✗",
            ),
            ColumnDef(
                "error",
                label="Message",
                width=360,
                filterable=False,
                formatter=lambda value: str(value or "") or "—",
                tooltip=lambda row: row.get("error") or None,
            ),
            *warnings_column,
        ],
        default_sort=[SortSpec(molecule_column, descending=True)],
        page_size=20,
        page_size_options=[10, 20, 50, 100],
        load_mode=TableLoadMode.INFINITE,
        show_row_numbers=False,
        show_vertical_header=True,
        multi_select=False,
        empty_message="No preparation records yet for this role",
    )


# One class per table: BoundTableWidget keys its saved column prefs by class.
class _LigandPrepTable(BoundTableWidget):
    pass


class _ReceptorPrepTable(BoundTableWidget):
    pass


class PrepStatusView(QStackedWidget):
    """Prepared/not per (molecule, family): one page per role, each over
    its own table. The Docking Studio step and the tab on screen pick the role (`set_role`);
    one population shows at a time."""

    def __init__(self, *, runtime, role_type: str = "ligand", parent=None):
        super().__init__(parent)
        empty = "Open or create a project to inspect preparation status."
        self.pages = {
            role: table(runtime=runtime, config=_prep_table_config(role_type=role), empty_text=empty, parent=self)
            for role, table in (("ligand", _LigandPrepTable), ("receptor", _ReceptorPrepTable))
        }
        for page in self.pages.values():
            self.addWidget(page)
        self.role = ""
        self.set_role(role_type)

    def set_role(self, role: str) -> None:
        self.role = role
        self.setCurrentWidget(self.pages[role])

    def refresh(self) -> None:
        self.currentWidget().refresh()


def _spinbox(*, minimum: int, maximum: int, value: int) -> QSpinBox:
    widget = QSpinBox()
    widget.setRange(minimum, maximum)
    widget.setValue(value)
    return widget


class PreparationPanel:
    """Ligand/receptor preparation component and preparation-status view."""

    def _build_ligands_tab(self) -> QWidget:
        # No scope selector and no ligand table here: the catalog Ligands tab IS both. This
        # step prepares exactly the rows that table is showing, and _sync_ligand_table_filter
        # keeps the experiment combination (type + usage class) on it. Per-engine prep status
        # is its own tab (PREP_STATUS_VIEW_ID) — only the counts stay, on the action bar.
        panel = ToolPanel(self)
        self._prep_started: dict[str, IdSet] = {}  # follower noun -> the ids excluded before its run
        self.failures_dialog = None

        # Preparation area (image-3 design): a vertical target list on the left drives a
        # QStackedWidget of option pages — row 0 = General Options (force re-prepare), then
        # ONE page per preparation *family*, not per program: Vina,
        # gnina and AutoDock-GPU all write a single preparation row with family="ad4", so
        # listing them separately showed three targets for one job. Families not implied by
        # the Programs step are disabled in the list.
        prep_section = panel.add_section("Ligand preparation")
        prep_box = QWidget(prep_section.body)
        prep_h = QHBoxLayout(prep_box)
        prep_h.setContentsMargins(0, 0, 0, 0)

        self.prep_target_list = QListWidget(prep_box)
        self.prep_target_list.setMaximumWidth(170)
        self.prep_stack = QStackedWidget(prep_box)

        general_item = QListWidgetItem("General Options")
        general_item.setData(Qt.UserRole, None)
        self.prep_target_list.addItem(general_item)
        self.prep_stack.addWidget(self._build_general_prep_page())
        for engine, specs in self._prep_families().items():
            item = QListWidgetItem(self._prep_family_label(engine, specs))
            # UserRole keeps a representative *program* key: prepare_ligands() takes a program
            # and resolves the engine itself, so the launch path is unchanged.
            item.setData(Qt.UserRole, specs[0].key)
            item.setData(Qt.UserRole + 1, engine)
            item.setToolTip(self._family_tooltip(specs))
            self.prep_target_list.addItem(item)
            self.prep_stack.addWidget(self._build_family_prep_page(engine, specs))
        self.prep_target_list.setCurrentRow(0)
        self.prep_target_list.currentRowChanged.connect(self.prep_stack.setCurrentIndex)
        prep_h.addWidget(self.prep_target_list)
        prep_h.addWidget(self.prep_stack, 1)

        # Floor for the options pane: its pages are scroll areas (no real minimum), so without
        # this the layout can crush the box until the controls are unreachable.
        prep_box.setMinimumHeight(200)
        prep_section.add_row(prep_box)

        advanced = panel.advanced
        self._add_build_methods(advanced)
        self.ligand_prep_destination = add_run_on(advanced, self.runtime)

        # The launch button acts on the whole step, not on the option page that happens to be
        # selected, so it lives on the action bar.
        self.ligand_bar = panel.action_bar
        self.prepare_ligands_button = split_button("Prepare Ligands", self.ligand_bar, on_click=self._prepare_ligands, primary=True)
        gate_workflow_save(self.prepare_ligands_button.menu().addAction(
            "Save to workflow…", self._save_prepare_ligands_to_workflow
        ))
        self.ligand_bar.add_action(self.prepare_ligands_button)
        self.ligand_bar.set_summary("Ligand scope unresolved.")
        self.ligand_prep_jobs = JobFollower(self, self.ligand_bar, noun="Ligand preparation")
        self.ligand_prep_jobs.finished.connect(lambda _status: self._report_prep_failures(self.ligand_prep_jobs))
        return panel

    def _prep_families(self, role: str = "ligand") -> dict[str, list]:
        """preparation_engine -> the programs that share it, for programs needing ligand prep.

        The family is what preparation rows are keyed by, so it — not the program — is the unit of
        preparation, of status counting and of the "hide already prepared" filter.
        """
        families: dict[str, list] = {}
        for spec in list_docking_programs():
            if not bool(getattr(spec, f"requires_{role}_preparation")):
                continue
            families.setdefault(str(spec.preparation_engine), []).append(spec)
        return families

    @staticmethod
    def _prep_family_label(engine: str, specs: list) -> str:
        if len(specs) == 1:
            return str(specs[0].label)
        return f"{engine.upper()} family"

    def _refresh_prep_targets(self) -> None:
        # Enable a family when ANY of the programs sharing its engine is selected; hide it
        # when none of them is even available for this experiment configuration.
        if not hasattr(self, "prep_target_list"):
            return
        selected = set(self._selected_programs())
        available = {spec.key for spec in self._available_program_specs()}
        families = self._prep_families()
        for index in range(self.prep_target_list.count()):
            item = self.prep_target_list.item(index)
            engine = item.data(Qt.UserRole + 1)
            keys = {spec.key for spec in families.get(engine, [])} if engine else set()
            if engine is not None:
                item.setHidden(not (keys & available))
            enabled = engine is None or bool(keys & selected & available)
            flags = item.flags()
            item.setFlags(flags | Qt.ItemIsEnabled if enabled else flags & ~Qt.ItemIsEnabled)
        current = self.prep_target_list.currentItem()
        if current is None or current.isHidden() or not (current.flags() & Qt.ItemIsEnabled):
            self.prep_target_list.setCurrentRow(0)

    def _selected_prep_engines(self) -> list[str]:
        """Distinct preparation engines implied by the selected programs (usually just one)."""
        selected = set(self._selected_programs())
        return [
            engine
            for engine, specs in self._prep_families().items()
            if selected & {spec.key for spec in specs}
        ]

    def _set_prep_family_counts(self, by_engine: dict[str, int], total: int, *, role: str = "ligand") -> None:
        # "N / total" per family, right on the row that selects it — one scope, K statuses.
        families = self._prep_families(role)
        target_list = self.prep_target_list if role == "ligand" else self.receptor_prep_target_list
        for index in range(target_list.count()):
            item = target_list.item(index)
            engine = item.data(Qt.UserRole + 1)
            if engine is None:
                continue
            specs = families.get(engine, [])
            name = self._prep_family_label(engine, specs)
            prepared = by_engine.get(engine)
            # One line: on a second line the count read as a list item of its own.
            item.setText(name if prepared is None else f"{name} · {prepared} / {total}")
            item.setToolTip(self._family_tooltip(
                specs, "" if prepared is None else f"{prepared} of {total} {role}(s) in scope prepared"))

    @staticmethod
    def _family_tooltip(specs: list, count: str = "") -> str:
        return "\n".join(filter(None, ("Shared by: " + ", ".join(spec.label for spec in specs), count)))

    def _selected_prep_target(self) -> str | None:
        item = self.prep_target_list.currentItem()
        return item.data(Qt.UserRole) if item is not None else None

    def _build_general_prep_page(self) -> QWidget:
        # Options common to every preparation method.
        # Batch size and Run on live in the step's Advanced section.
        page = QWidget(self)
        form = QFormLayout(page)
        self.force_prepare_ligands = QCheckBox("Force re-prepare", page)
        # The Ligands table shows exactly what this step will process, so it follows this box.
        self.force_prepare_ligands.toggled.connect(lambda _=False: self._sync_ligand_table_filter())
        self.force_prepare_ligands.toggled.connect(lambda _=False: self._dispatch_refresh())  # counts follow it too
        form.addRow(self.force_prepare_ligands)
        # The steps before the engine's, in the same job: a ligand ends prepared or excluded.
        self.build_3d_ligands = QCheckBox("Generate missing 3D", page)
        self.add_hs_ligands = QCheckBox("Add missing hydrogens", page)
        for box in (self.build_3d_ligands, self.add_hs_ligands):
            box.setToolTip("The method it runs is in this step's Advanced section.")
        for box in (self.build_3d_ligands, self.add_hs_ligands):
            box.setChecked(True)
            form.addRow(box)
        return self._in_scroll(page)

    def _add_build_methods(self, advanced) -> None:
        """How the build steps run, for a ligand that needs them: the same methods Compute
        offers, with its defaults. Their own settings (pKasso's model, embedding attempts) stay
        in Compute — this is the choice a preparation needs, not a second Build tool."""
        self.prep_protonation_method = QComboBox(advanced)
        for label, key in (("Explicit Hs (RDKit)", "explicit_hs"), ("Dimorphite-DL", "dimorphite"),
                           ("OpenBabel", "openbabel"), ("pKasso", "pkasso")):
            self.prep_protonation_method.addItem(label, key)
        self.prep_protonation_ph = QDoubleSpinBox(advanced)
        self.prep_protonation_ph.setRange(0.0, 14.0)
        self.prep_protonation_ph.setSingleStep(0.1)
        self.prep_protonation_ph.setDecimals(1)
        self.prep_protonation_ph.setValue(7.4)
        self.prep_embed_method = QComboBox(advanced)
        self.prep_embed_method.addItem("ETKDGv3", "etkdgv3")
        self.prep_embed_method.addItem("srETKDGv3 (small rings)", "sretkdgv3")
        self.prep_embed_timeout = _spinbox(minimum=0, maximum=3600, value=DEFAULT_EMBED_TIMEOUT_S)
        self.prep_embed_timeout.setSuffix(" s")
        self.prep_embed_timeout.setSpecialValueText("Unlimited")
        advanced.add_row("Protonation", self.prep_protonation_method)
        advanced.add_row("pH", self.prep_protonation_ph)
        advanced.add_row("3D method", self.prep_embed_method)
        advanced.add_row("3D time limit per ligand", self.prep_embed_timeout)
        # Explicit Hs predicts no states: its pH would mean nothing.
        def ph_row() -> None:
            advanced.form.setRowVisible(
                self.prep_protonation_ph, str(self.prep_protonation_method.currentData()) != "explicit_hs")

        self.prep_protonation_method.currentIndexChanged.connect(lambda _index: ph_row())
        ph_row()

    def _build_methods(self) -> dict:
        """The build settings of a launch: what prepare_ligands passes to its chemistry steps."""
        return dict(
            protonation={"method": str(self.prep_protonation_method.currentData() or "explicit_hs"),
                         "ph": float(self.prep_protonation_ph.value())},
            embedding={"method": str(self.prep_embed_method.currentData() or "etkdgv3"),
                       "timeout_s": self.prep_embed_timeout.value()},
        )

    def _build_family_prep_page(self, engine: str, specs: list) -> QWidget:
        # Family-specific prep options (Meeko / AutoDockTools for the AD4 family). Placeholder
        # until the prep backend accepts per-engine options; uniform QFormLayout so every
        # page matches.
        page = QWidget(self)
        form = QFormLayout(page)
        note = QLabel(
            f"Ligand preparation for engine «{engine}», shared by "
            f"{', '.join(spec.label for spec in specs)}.\n"
            "Meeko / AutoDockTools options will be configurable here; engine defaults for now.",
            page,
        )
        note.setWordWrap(True)
        form.addRow(note)
        return self._in_scroll(page)

    def _build_receptors_tab(self) -> QWidget:
        # No receptor table here either: the catalog Receptors tab IS the table (same deal as
        # the Ligands step), kept in sync by _sync_receptor_table_filter. Flexible residues
        # follow the row you click there; the scope counts ride on the action bar.
        panel = ToolPanel(self)

        # Flexible residues only make sense once the focused receptor has an active site, so
        # the section stays disabled until it does. No "Active Site" box: which BS is active
        # and its center/size are already on the PyMOL Grid Box panel.
        self.flex_box = panel.add_section(
            "Flexible residues", checkable=True, checked=False, collapse_when_unchecked=True
        )
        self.flex_box.add_row(self._build_flex_residues_box(self.flex_box.body))
        self._set_flex_available(_FLEX_NEEDS_RECEPTOR)

        # Preparation comes AFTER the binding site: flexible residues chosen above feed into the
        # prepared receptor. Vertical target list (General Options + one page per program that
        # requires receptor prep) driving a stacked widget.
        prep_section = panel.add_section("Receptor preparation")
        prep_box = QWidget(prep_section.body)
        prep_h = QHBoxLayout(prep_box)
        prep_h.setContentsMargins(0, 0, 0, 0)

        self.receptor_prep_target_list = QListWidget(prep_box)
        self.receptor_prep_target_list.setMaximumWidth(170)
        self.receptor_prep_stack = QStackedWidget(prep_box)

        general_item = QListWidgetItem("General Options")
        general_item.setData(Qt.UserRole, None)
        self.receptor_prep_target_list.addItem(general_item)
        self.receptor_prep_stack.addWidget(self._build_receptor_general_prep_page())
        for engine, specs in self._prep_families("receptor").items():
            item = QListWidgetItem(self._prep_family_label(engine, specs))
            item.setData(Qt.UserRole, specs[0].key)
            item.setData(Qt.UserRole + 1, engine)
            item.setToolTip(self._family_tooltip(specs))
            self.receptor_prep_target_list.addItem(item)
            self.receptor_prep_stack.addWidget(self._build_receptor_program_prep_page(specs[0]))
        self.receptor_prep_target_list.setCurrentRow(0)
        self.receptor_prep_target_list.currentRowChanged.connect(self.receptor_prep_stack.setCurrentIndex)
        prep_h.addWidget(self.receptor_prep_target_list)
        prep_h.addWidget(self.receptor_prep_stack, 1)

        # Splitter instead of stacked boxes: the step then fits any height on its own, which
        # is what lets it drop the scroll area (and its scrollbar inside the table's).
        prep_box.setMinimumHeight(200)  # same reason as the Ligands step
        prep_section.add_row(prep_box)

        advanced = panel.advanced
        self.prepare_receptor_batch_size = _spinbox(minimum=1, maximum=256, value=8)
        advanced.add_row("Batch size", self.prepare_receptor_batch_size)
        self.receptor_prep_destination = add_run_on(advanced, self.runtime)

        # On the action bar — same reason as the Ligands step.
        self.receptor_bar = panel.action_bar
        self.prepare_receptor_button = split_button(
            "Prepare Receptors", self.receptor_bar, on_click=self._prepare_receptors, primary=True
        )
        gate_workflow_save(self.prepare_receptor_button.menu().addAction(
            "Save to workflow…", self._save_prepare_receptors_to_workflow
        ))
        self.receptor_bar.add_action(self.prepare_receptor_button)
        self.receptor_bar.set_summary("Receptor scope unresolved.")
        self.receptor_prep_jobs = JobFollower(self, self.receptor_bar, noun="Receptor preparation")
        self.receptor_prep_jobs.finished.connect(lambda _status: self._report_prep_failures(self.receptor_prep_jobs))
        return panel

    def _build_receptor_general_prep_page(self) -> QWidget:
        # Options common to every receptor preparation method.
        # Batch size and Run on live in the step's Advanced section.
        page = QWidget(self)
        form = QFormLayout(page)
        self.force_prepare_receptors = QCheckBox("Force re-prepare", page)
        # The Receptors table shows exactly what this step will process, so it follows this box.
        self.force_prepare_receptors.toggled.connect(lambda _=False: self._sync_receptor_table_filter())
        # What import kept (structural waters, cofactors, coordination metals) is in the receptor
        # file; these decide what reaches the PDBQT. Metals always go in — they are part of the
        # site, and Vina types them. The prepared file has one name per receptor+engine, so
        # changing these on an already-prepared receptor needs "Force re-prepare".
        self.keep_waters_receptors = QCheckBox("Include structural waters", page)
        self.keep_waters_receptors.setToolTip(
            "Dock against the structural waters kept at import (Meeko writes them as OA/HD with "
            "TIP3P charges). Off = dry receptor, the usual default."
        )
        self.keep_cofactors_receptors = QCheckBox("Include cofactors", page)
        self.keep_cofactors_receptors.setToolTip(
            "Keep cofactors (FMN, HEM, NAD, FAD, ...) in the receptor PDBQT, typed and charged "
            "at pH 7 from their chemical component. Off leaves an empty cofactor pocket the "
            "ligand can dock into — wrong whenever the cofactor walls the site."
        )
        self.ion_charges_receptors = QCheckBox("Charge metal ions", page)
        self.ion_charges_receptors.setToolTip(
            "Give bare Mg, Mn, Ca, Fe and Cu ions their formal charge instead of 0 (zinc stays 0, "
            "as AutoDock4Zn expects). Only the electrostatics change: a point charge has no "
            "coordination geometry, and AD4's terms were calibrated with ions at 0. Vina ignores "
            "charges, so this matters for AutoDock4 and AutoDock-GPU only."
        )
        form.addRow(self.force_prepare_receptors)
        form.addRow(self.keep_waters_receptors)
        form.addRow(self.keep_cofactors_receptors)
        # Import shows the cofactors it found; this box is where they are kept or dropped, and it
        # starts off. Say so here when a receptor in scope has one, so it is not dropped unseen.
        self.cofactor_notice = QLabel(page)
        self.cofactor_notice.setWordWrap(True)  # wraps to the dock: never widens it
        form.addRow(self.cofactor_notice)
        self._cofactor_receptors: dict[int, tuple[str, tuple[str, ...]]] = {}
        self._cofactor_total = 0  # receptors in the scope that was read
        self.keep_cofactors_receptors.toggled.connect(lambda _on: self._show_cofactor_notice())
        form.addRow(self.ion_charges_receptors)
        # "Include structural waters" stays hidden: a kept water still reaches the PDBQT as
        # ms_adtools types it, and the TIP3P charges the tooltip promises are not implemented.
        # Cofactors are finished (ms_adtools types them from their component: aromaticity,
        # formal charges, ionized acids), so that one is offered.
        form.setRowVisible(self.keep_waters_receptors, False)
        self._cofactor_form = form
        form.setRowVisible(self.cofactor_notice, False)
        self._receptor_options_scroll = scroll = _FitHeightScroll(self)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        scroll.setWidget(page)
        return scroll

    def _refresh_cofactor_notice(self) -> None:
        """Find the cofactors in the receptors of this step's scope (their structures are read,
        so off the GUI thread), then show or hide the note under "Include cofactors"."""
        if not hasattr(self, "cofactor_notice"):
            return
        inputs = self._scope_inputs()
        self._cofactor_reads = getattr(self, "_cofactor_reads", 0) + 1
        read = self._cofactor_reads

        def apply(answer) -> None:
            if read == self._cofactor_reads:  # a later scope's answer is the one that counts
                self._cofactor_receptors, self._cofactor_total = answer
                self._show_cofactor_notice()

        def work():
            return self.runtime.docking.receptor_cofactor_summary(self._run_receptor_scope(inputs))

        run_async(work, apply,
                  on_error=lambda _exc: None, owner=self)

    def _show_cofactor_notice(self) -> None:
        found, total = self._cofactor_receptors, self._cofactor_total
        show = bool(found) and not self.keep_cofactors_receptors.isChecked()
        if show:
            what, many = _cofactor_summary(found, total)
            self.cofactor_notice.setText(
                f"{what}. Preparation leaves {'them' if many or len(found) > 1 else 'it'} out unless "
                "<i>Include cofactors</i> is ticked.")
            self.cofactor_notice.setToolTip(
                "Detected while parsing the structures. An empty cofactor pocket is a site the "
                "ligand can wrongly dock into. Ticking the box changes only the receptors that "
                "carry one: the others are prepared the same either way.")
        self._cofactor_form.setRowVisible(self.cofactor_notice, show)
        self._receptor_options_scroll.updateGeometry()  # the page grew or shrank by the note

    def _build_receptor_program_prep_page(self, spec) -> QWidget:
        page = QWidget(self)
        form = QFormLayout(page)
        note = QLabel(
            f"{spec.label} receptor preparation (engine: {spec.preparation_engine}).\n"
            "AutoDockTools options will be configurable here; engine defaults for now.",
            page,
        )
        note.setWordWrap(True)
        form.addRow(note)
        return self._in_scroll(page)

    def _selected_receptor_prep_target(self) -> str | None:
        item = self.receptor_prep_target_list.currentItem()
        return item.data(Qt.UserRole) if item is not None else None

    def _refresh_receptor_prep_targets(self) -> None:
        if not hasattr(self, "receptor_prep_target_list"):
            return
        selected = set(self._selected_programs())
        available = {spec.key for spec in self._available_program_specs()}
        families = self._prep_families("receptor")
        for index in range(self.receptor_prep_target_list.count()):
            item = self.receptor_prep_target_list.item(index)
            key = item.data(Qt.UserRole)
            engine = item.data(Qt.UserRole + 1)
            keys = {spec.key for spec in families.get(engine, [])} if engine else set()
            if key is not None and hasattr(item, "setHidden"):
                item.setHidden(not (keys & available))
            enabled = key is None or bool(keys & selected & available)
            flags = item.flags()
            item.setFlags(flags | Qt.ItemIsEnabled if enabled else flags & ~Qt.ItemIsEnabled)
        current = self.receptor_prep_target_list.currentItem()
        if current is None or current.isHidden() or not (current.flags() & Qt.ItemIsEnabled):
            self.receptor_prep_target_list.setCurrentRow(0)

    def _count_failed_preparations(self, scope, *, role_type: str, engine: str = "ad4") -> int:
        return self.readiness_service.preparation(
            scope,
            role_type=role_type,
            engine=engine,
        ).failed

    def _catalog_ligand_widget(self):
        """The catalog tab holding this step's ligands, if it is open.

        Which tab that is depends on the experiment and on where the library lives — see
        `_ligand_view_id`. Only ``open_view`` (never open_or_focus_view): syncing runs on
        every refresh and must not pop a tab the user closed.
        """
        central = getattr(self.window(), "central_widget", None)
        if central is None:
            return None
        try:
            return central.open_view(self._ligand_view_id())
        except Exception:  # noqa: BLE001 - a missing/failed view must not break refresh
            return None

    def _scope_usage_class(self) -> str:
        return self._ligand_usage_class(self._run_kind())

    def _sync_ligand_table_filter(self) -> None:
        """Push the experiment combination (ligand type + usage class) onto the catalog
        Ligands table as this step's scope, so its rows are exactly what the step works on
        and the table total matches the scope count.

        These override the user's own Usage/Type column filters while the step is mounted —
        base filters share the field-keyed store — and pop_scope restores the catalog's
        defaults when the step is hidden.
        """
        widget = self._catalog_ligand_widget()
        if widget is None:
            return
        if not self.isVisible():
            return  # hideEvent hands the table back; built hidden (warm_up), there is no hide
        usage_class = self._scope_usage_class()
        clause = self._unprepared_clause("ligand")
        widget.push_scope(
            self._SCOPE_KEY,
            filters=[
                FilterSpec("molecule_type", FilterOperator.EQ, self._ligand_type(), label="ligand_type"),
                FilterSpec("usage_class", FilterOperator.EQ, usage_class, label=usage_class),
            ],
            clause=clause,
            # With the clause on, an empty table means "nothing left to prepare", not "no
            # ligands imported" — and Import Ligands… doesn't fix it.
            empty_message="Every ligand in this scope is already prepared" if clause is not None else None,
            show_action=clause is None,
        )
        self._bind_ligand_table_signals(widget)

    # This tool's scope key on any table it borrows (see BoundTableWidget.push_scope).
    _SCOPE_KEY = "docking"

    # Which step owns each role's table filter — the clause is only applied while that step
    # is the current one; the other steps work on the whole scope.
    _PREP_STEP = {"ligand": 1, "receptor": 2}

    def _prep_clause_request(self, role: str):
        """Capture the preparation view's filter without reading the project."""
        force = getattr(self, f"force_prepare_{role}s", None)
        if force is None or force.isChecked() or self.stepper.current_index != self._PREP_STEP[role]:
            return None
        engines = tuple(self._selected_prep_engines())
        if not engines:
            return None
        return role, engines, role == "receptor" and self._needs_search_box(self._selected_programs())

    def _read_prep_clause(self, request):
        role, engines, needs_box = request
        if needs_box:
            return self.runtime.docking.receptor_setup_clause(engines=engines)
        return self.runtime.docking.unprepared_molecules_clause(role_type=role, engines=engines)

    def _unprepared_clause(self, role: str):
        cached = getattr(self, "_prep_clause", None)
        request = self._prep_clause_request(role)
        return cached[1] if cached is not None and request == cached[0] else None

    def _bind_ligand_table_signals(self, widget) -> None:
        # The catalog tab outlives this step and can be closed/reopened, so bind per widget
        # instance and only once.
        table = getattr(widget, "table", None)
        if table is None or (self._bound_ligand_table is not None and self._bound_ligand_table() is table):
            return
        table.query_changed.connect(self._req_preview_timer.start)
        table.refresh_clicked.connect(self.refresh)
        self._bound_ligand_table = ref(table)

    def _release_ligand_table(self) -> None:
        """Hand the catalog Ligands table back, so closing the step doesn't leave it
        silently filtered. By view id, not by `_ligand_view_id()`: the run kind may have
        changed since the scope was pushed, and the table that holds it is the one to free."""
        central = getattr(self.window(), "central_widget", None)
        if central is None:
            return
        try:
            widget = central.open_view(LIGANDS_VIEW_ID)
        except Exception:  # noqa: BLE001 - a missing/failed view must not break teardown
            return
        if widget is not None:
            widget.pop_scope(self._SCOPE_KEY)

    def _catalog_receptor_widget(self):
        """The catalog Receptors tab, if it is open — this step's receptor table."""
        central = getattr(self.window(), "central_widget", None)
        if central is None:
            return None
        try:
            return central.open_view(RECEPTOR_VIEW_ID)
        except Exception:  # noqa: BLE001 - a missing/failed view must not break refresh
            return None

    def _sync_receptor_table_filter(self) -> None:
        """Same contract as _sync_ligand_table_filter, on the catalog Receptors tab."""
        widget = self._catalog_receptor_widget()
        if widget is None or not self.isVisible():
            return  # hideEvent hands the table back; built hidden (warm_up), there is no hide
        self._push_receptor_scope(widget)
        if self.stepper.current_index != self._PREP_STEP["receptor"]:
            return
        self._refresh_cofactor_notice()  # the scope may have changed: so may its cofactors
        # Receptors whose box does not fit the method are hidden; reading their structures
        # happens off the GUI thread, then the scope is pushed again if the set changed.
        method = self._method()
        if method == getattr(self, "_misfit_pending", None):
            return
        self._misfit_pending = method

        def apply(ids: list[int]) -> None:
            if self._misfit_pending == method:
                self._misfit_pending = None
            if not self.isVisible() or self.stepper.current_index != self._PREP_STEP["receptor"]:
                return  # closed while the structures were read
            if method == self._method() and (method, ids) != getattr(self, "_misfit_receptors", None):
                self._misfit_receptors = (method, ids)
                self._push_receptor_scope(widget)

        def failed(_exc):
            if self._misfit_pending == method:
                self._misfit_pending = None

        run_async(lambda: self.runtime.docking.method_misfit_receptor_ids(method=method), apply,
                  on_error=failed, owner=self)

    def _push_receptor_scope(self, widget) -> None:
        clause = self._unprepared_clause("receptor")
        filters = [FilterSpec("molecule_type", FilterOperator.EQ, self._receptor_type(), label="receptor_type")]
        widget.push_scope(
            self._SCOPE_KEY,
            filters=filters,
            clause=clause,
            empty_message="Every receptor in this scope is ready" if clause is not None else None,
            show_action=clause is None,
        )
        method, misfits = getattr(self, "_misfit_receptors", (None, []))
        table = widget.table
        scope_key = f"{self._SCOPE_KEY}-method"
        hidden = ([FilterSpec("id", FilterOperator.NOT_IN, misfits, label=f"method={method}")]
                  if method == self._method() and misfits else [])
        if table._builder._external.get(scope_key, []) != hidden:
            table.set_external_filters(scope_key, hidden)
        self._bind_receptor_table_signals(widget)

    def _bind_receptor_table_signals(self, widget) -> None:
        # Flexible residues follow the row clicked in the catalog table, exactly as they did
        # with the table this step used to embed.
        table = getattr(widget, "table", None)
        if table is None or (self._bound_receptor_table is not None and self._bound_receptor_table() is table):
            return
        table.row_clicked.connect(self._on_receptor_clicked)
        table.selection_changed.connect(self._on_receptor_selection_changed)
        table.query_changed.connect(self._req_preview_timer.start)
        table.refresh_clicked.connect(self.refresh)
        self._bound_receptor_table = ref(table)

    def _release_receptor_table(self) -> None:
        self._reset_receptor_focus()
        widget = self._catalog_receptor_widget()
        if widget is not None:
            widget.pop_scope(self._SCOPE_KEY)
            if widget.table._builder._external.get(f"{self._SCOPE_KEY}-method"):
                widget.table.clear_external_filters(f"{self._SCOPE_KEY}-method")

    def _reset_receptor_focus(self) -> None:
        """Leaving the step drops the focused receptor: its binding site and the residues
        loaded from its box belong to that receptor, and showing them next to a different one
        (or none) is worse than showing nothing."""
        self._focused_receptor_id = None
        self._clear_flex_panel()
        self._set_flex_available(_FLEX_NEEDS_RECEPTOR)

    def _set_flex_available(self, reason: str) -> None:
        """Enable "Flexible residues", or disable it and say why in its tooltip."""
        self.flex_box.setEnabled(not reason)
        self.flex_box.setToolTip(reason)

    def _prepare_ligands(self) -> None:
        if not self._selected_programs():
            self._warn("Prepare Ligands", NO_PROGRAM_SELECTED)
            return
        # The prep-target list picks scope: "General" → all selected engines, else just one.
        target = self._selected_prep_target()
        programs = self._distinct_prep_programs() if target is None else [target]
        inputs = self._scope_inputs()
        force = self.force_prepare_ligands.isChecked()
        engines = tuple({self.runtime.docking.get_program_spec(p).preparation_engine for p in programs})

        def gaps_of_run() -> tuple:
            scope = self._resolve_ligand_scope(inputs["sel_lig"], run_kind=inputs["run_kind"],
                                               molecule_kind=inputs["ligand_type"])
            return scope, self._ligand_gaps(scope, engine=engines[0] if engines else "ad4", force=force)

        def checked(result: tuple) -> None:
            self.prepare_ligands_button.setEnabled(True)
            self._prepare_ligands_checked(programs, *result)

        def gaps_failed(exc: Exception) -> None:
            self.prepare_ligands_button.setEnabled(True)
            self._error("Prepare Ligands", exc)

        self.prepare_ligands_button.setEnabled(False)
        # A scope can hold a whole library: count what the build steps would have to make off
        # the GUI thread, then ask once about all of it.
        run_async(gaps_of_run, checked, on_error=gaps_failed, owner=self)

    def _ligand_gaps(self, scope, *, engine: str, force: bool) -> dict:
        """What the ligands this run would prepare are missing, counted, with the first few
        names: the build steps run on exactly these."""
        molecules = self.runtime.molecules
        pending = scope if force else molecules.filter(
            scope, filters={"prepared": False, "prepared_engine_key": engine})
        gaps: dict[str, tuple[int, tuple[str, ...]]] = {}
        for key, flag in (("hs", "has_hs"), ("3d", "has_3d")):
            missing = molecules.filter(pending, filters={flag: False}, order=("id",))
            count = molecules.count(missing)
            gaps[key] = (count, self._first_names(missing) if count else ())
        return gaps

    def _prepare_ligands_checked(self, programs: list[str], ligand_scope, gaps: dict) -> None:
        sections, apply_methods = self._ligand_sections(gaps)
        run, decisions, _fix = ask_checks(self, "Prepare Ligands", sections)
        if not run:
            return
        for apply_method in apply_methods:  # the dialog's settings become the step's settings
            apply_method()
        # What was decided is what the step shows from now on, and what the options below read.
        if "hs" in decisions:
            self.add_hs_ligands.setChecked(decisions["hs"] == "add")
        if "3d" in decisions:
            self.build_3d_ligands.setChecked(decisions["3d"] == "generate")
        if decisions.get("3d") == "leave_out":
            # A ligand with no 3D cannot be prepared at all: out of the run, not failed in it.
            ligand_scope = self.runtime.molecules.filter(ligand_scope, filters={"has_3d": True})
        job_ids: dict[str, str] = {}
        options = dict(
            force=self.force_prepare_ligands.isChecked(),
            executor_name=self.ligand_prep_destination.executor_name(),
            build_3d=self.build_3d_ligands.isChecked(),
            add_hs=self.add_hs_ligands.isChecked(),
            **self._build_methods(),
        )
        excluded_before = None

        def submit() -> None:
            nonlocal excluded_before
            excluded_before = self.runtime.molecules.excluded_ids()
            for program in programs:
                if program not in job_ids:
                    job_id = self.runtime.docking.prepare_ligands(
                        program=program, ligand_set=ligand_scope, skip_empty=True, **options)
                    if job_id:
                        job_ids[program] = job_id

        def failed(exc: Exception) -> None:
            self.prepare_ligands_button.setEnabled(True)
            self._follow_prep(self.ligand_prep_jobs, job_ids, excluded_before)
            if isinstance(exc, MissingLigand3DError):
                self._warn("Prepare Ligands", f"{exc.count} ligand(s) have no 3D coordinates: check "
                           "\"Generate missing 3D\", or build them in Compute.")
                return
            self._error("Prepare Ligands", exc)

        def submitted(_result) -> None:
            self.prepare_ligands_button.setEnabled(True)
            self._follow_prep(self.ligand_prep_jobs, job_ids, excluded_before)
            self.stepper.set_current_index(2)

        self.prepare_ligands_button.setEnabled(False)
        run_async(submit, submitted, on_error=failed, owner=self)

    def _ligand_sections(self, gaps: dict) -> tuple[list[Section], list]:
        """The ligand pre-checks: hydrogens first, 3D below it, each carrying the settings its
        step would run with. Returns the sections and what to call to keep those settings.

        The default choice is the one that keeps every ligand in the run and changes nothing
        else: prepare them as they are, and build the 3D they cannot be prepared without."""
        sections: list[Section] = []
        applies: list = []
        # Only what the run still has to decide: a step already asked for (its box ticked in
        # General Options) needs no confirmation, and its settings stay in Advanced.
        hs_count, hs_names = gaps["hs"]
        if hs_count and not self.add_hs_ligands.isChecked():
            extra, apply_hs = self._methods_extra("hs")
            applies.append(apply_hs)
            sections.append(Section(
                key="hs",
                headline=about(hs_count, hs_names, "ligand", "has no hydrogens", sep=":\n"),
                detail="Protonation runs inside this job, on these ligands only.",
                choices=(Choice("add", "Add missing hydrogens"),
                         Choice("leave", "Prepare them as they are")),
                default="leave",
                extra=extra,
            ))
        count_3d, names_3d = gaps["3d"]
        if count_3d and not self.build_3d_ligands.isChecked():
            extra, apply_3d = self._methods_extra("3d")
            applies.append(apply_3d)
            sections.append(Section(
                key="3d",
                headline=about(count_3d, names_3d, "ligand", "has no 3D coordinates", sep=":\n"),
                detail="Embedding runs inside this job; without it these ligands cannot be prepared.",
                choices=(Choice("generate", "Generate missing 3D"),
                         Choice("leave_out", "Leave them out of this run")),
                default="generate",
                extra=extra,
            ))
        return sections, applies

    def _methods_extra(self, kind: str) -> tuple[QWidget, Any]:
        """A step's settings as the check shows them, seeded from this step's Advanced section:
        ephemeral until the run starts, when `apply` writes them back there."""
        page = QWidget(self)
        form = QFormLayout(page)
        if kind == "hs":
            method = _clone_combo(self.prep_protonation_method, page)
            ph = QDoubleSpinBox(page)
            ph.setRange(0.0, 14.0)
            ph.setSingleStep(0.1)
            ph.setDecimals(1)
            ph.setValue(self.prep_protonation_ph.value())
            form.addRow("Protonation", method)
            form.addRow("pH", ph)
            method.currentIndexChanged.connect(
                lambda _i: form.setRowVisible(ph, str(method.currentData()) != "explicit_hs"))
            form.setRowVisible(ph, str(method.currentData()) != "explicit_hs")

            def apply_hs() -> None:
                self.prep_protonation_method.setCurrentIndex(method.currentIndex())
                self.prep_protonation_ph.setValue(ph.value())

            return page, apply_hs
        embed = _clone_combo(self.prep_embed_method, page)
        timeout = _spinbox(minimum=0, maximum=3600, value=self.prep_embed_timeout.value())
        timeout.setSuffix(" s")
        timeout.setSpecialValueText("Unlimited")
        form.addRow("3D method", embed)
        form.addRow("Time limit per ligand", timeout)

        def apply_3d() -> None:
            self.prep_embed_method.setCurrentIndex(embed.currentIndex())
            self.prep_embed_timeout.setValue(timeout.value())

        return page, apply_3d

    def _follow_prep(self, follower, job_ids: dict[str, str], excluded_before) -> None:
        # ponytail: one entry per program; they run side by side, so "step i of n" only
        # means "job i". Fine while every selected program shares one prep family (K=1).
        if job_ids:
            # What the engine can't prepare gets excluded: the failures are the ids excluded since now.
            self._prep_started[follower.noun] = excluded_before
            # The noun says ligand/receptor; the program is noise (families share one prep).
            follower.follow([(follower.noun, job_id) for job_id in job_ids.values()], unit="batches")

    def _report_prep_failures(self, follower) -> None:
        since = self._prep_started.pop(follower.noun, None)
        if since is not None:
            role = "receptor" if follower.noun.lower().startswith("receptor") else "ligand"
            run_async(lambda: self.runtime.molecules.excluded_since(since, role=role),
                      lambda rows: self._show_prep_failures(follower.noun, rows), owner=self)

    def _show_prep_failures(self, noun: str, rows: list[tuple[int, str, str]]) -> None:
        self.failures_dialog = show_failures(
            self, noun, rows, recover_with(self.runtime, self.refresh),
        ) or self.failures_dialog

    def _prepare_receptors(self) -> None:
        if not self._selected_programs():
            self._warn("Prepare Receptors", NO_PROGRAM_SELECTED)
            return
        target = self._selected_receptor_prep_target()
        programs = self._distinct_prep_programs(role="receptor") if target is None else [target]
        try:
            inputs = self._scope_inputs()
            needs_box = self._needs_search_box(programs)
        except Exception as exc:
            self._error("Prepare Receptor", exc)
            return
        self.prepare_receptor_button.setEnabled(False)
        # Read on the GUI thread, used off it: which cofactors this run would leave out.
        ask_cofactors = not self.keep_cofactors_receptors.isChecked()
        engines = () if self.force_prepare_receptors.isChecked() else tuple(
            {self.runtime.docking.get_program_spec(p).preparation_engine for p in programs})

        def gaps_of_run() -> tuple:
            receptor_scope = self._run_receptor_scope(inputs)
            gaps = self._receptor_gaps(receptor_scope, needs_3d=True, needs_box=needs_box)
            gaps["cofactors"] = (self.runtime.docking.receptor_cofactors(receptor_scope, unprepared_for=engines)
                                 if ask_cofactors else {})
            gaps["receptors"] = self.runtime.molecules.count(receptor_scope) if gaps["cofactors"] else 0
            return receptor_scope, gaps

        def checked(result: tuple) -> None:
            self.prepare_receptor_button.setEnabled(True)
            receptor_scope, gaps = result
            self._prepare_receptors_checked(programs, receptor_scope, gaps)

        def failed(exc: Exception) -> None:
            self.prepare_receptor_button.setEnabled(True)
            self._error("Prepare Receptor", exc)

        # Two counts over a scope that can hold a whole proteome: off the GUI thread.
        run_async(gaps_of_run, checked, on_error=failed, owner=self)

    def _prepare_receptors_checked(self, programs: list[str], receptor_scope, gaps: dict) -> None:
        run, decisions, fix = ask_checks(self, "Prepare Receptors", self._receptor_sections(gaps))
        if fix == "build_3d":
            build = self.window().tools.open_tool(BUILD_ID)
            build.tabs.setCurrentWidget(build.proteins_tab)
            return
        if fix == "box":
            self._open_box_for(gaps.get("first_no_box"))
            return
        if not run:
            return
        if decisions.get("cofactors") == "include":
            self.keep_cofactors_receptors.setChecked(True)  # the options below read the box
        if decisions.get("no_box") == "leave_out":
            # Out of this run, not skipped later: the job's scope and its total shrink together.
            receptor_scope = self.runtime.molecules.filter(receptor_scope, filters={"has_search_box": True})
        job_ids: dict[str, str] = {}
        options = dict(
            receptor_set=receptor_scope,
            batch_size=max(1, int(self.prepare_receptor_batch_size.value())),
            force=self.force_prepare_receptors.isChecked(),
            keep_waters=self.keep_waters_receptors.isChecked(),
            keep_cofactors=self.keep_cofactors_receptors.isChecked(),
            ion_charges=self.ion_charges_receptors.isChecked(),
            executor_name=self.receptor_prep_destination.executor_name(),
        )
        excluded_before = None

        def submit() -> None:  # off the GUI thread: each submit is a round trip to the engine
            nonlocal excluded_before
            excluded_before = self.runtime.molecules.excluded_ids()
            for program in programs:
                job_id = self.runtime.docking.prepare_receptors(program=program, skip_empty=True, **options)
                if job_id:
                    job_ids[program] = job_id

        def done(exc: Exception | None) -> None:
            self.prepare_receptor_button.setEnabled(True)
            self._follow_prep(self.receptor_prep_jobs, job_ids, excluded_before)
            if isinstance(exc, ValueError):
                self._warn("Prepare Receptor", str(exc))
            elif exc is not None:
                self._error("Prepare Receptor", exc)
            else:
                self.stepper.set_current_index(3)

        self.prepare_receptor_button.setEnabled(False)
        run_async(submit, lambda _r: done(None), on_error=done, owner=self)

    def _receptor_sections(self, gaps: dict) -> list[Section]:
        """What the receptor pre-checks found, one section each: only the ones that hit."""
        sections: list[Section] = []
        if gaps["no_3d"]:
            sections.append(Section(
                key="no_3d",
                headline=about(gaps["no_3d"], gaps["no_3d_names"], "receptor",
                               "has no 3D structure and will be skipped if you continue", sep=":\n"),
                detail="Open Compute \u2192 Proteins to predict structures from their sequences, "
                       "or continue preparing the receptors that already have 3D coordinates.",
                fix=("Open Compute \u2192 Proteins\u2026", "build_3d"),
            ))
        if gaps["no_box"]:
            sections.append(self._box_section(gaps, choices=(
                Choice("prepare", "Prepare them anyway", "The box can still be defined before docking."),
                Choice("leave_out", "Leave them out of this run",
                       "Only the receptors with an active box are prepared."))))
        if gaps.get("cofactors"):
            what, many = _cofactor_summary(gaps["cofactors"], gaps.get("receptors", 0))
            them = "them" if many or len(gaps["cofactors"]) > 1 else "it"
            sections.append(Section(
                key="cofactors",
                headline=f"{what}.",
                detail=f"<i>Include cofactors</i> is off, so preparation leaves {them} out, and an "
                       f"empty cofactor pocket is a site the ligand can wrongly dock into. "
                       f"Including {them} changes only the receptors that carry one.",
                choices=(Choice("include", "Include cofactors"),
                         Choice("leave_out", "Leave out")),
            ))
        return sections

    def _box_section(self, gaps: dict, *, choices: tuple = ()) -> Section:
        """The search-box check: the same section for preparation and for docking's Run, where
        the only answer is going to define one (a receptor without a box is skipped)."""
        return Section(
            key="no_box",
            headline=about(gaps["no_box"], gaps["no_box_names"], "receptor",
                           "has no defined, active search box", sep=":\n"),
            detail="Preparation itself needs no box \u2014 only docking does, and a receptor "
                   "without one is skipped there.",
            choices=choices,
            fix=("Define or activate box\u2026", "box"),
        )

    def _confirm_receptor_search_boxes(self, gaps: dict, *, title: str) -> bool:
        """The box check on its own, as docking's Run shows it: False when the user left to
        define a box, or cancelled."""
        if not gaps["no_box"]:
            return True
        run, _decisions, fix = ask_checks(self, title, [self._box_section(gaps)])
        if fix == "box":
            self._open_box_for(gaps.get("first_no_box"))
            return False
        return run

    def _open_box_for(self, receptor_id) -> None:
        """Go where the box is set, on the first receptor missing one."""
        receptor = self.runtime.molecules.get(int(receptor_id)) if receptor_id else None
        if receptor is None:
            return
        self.stepper.set_current_index(2)
        self._on_receptor_clicked(receptor)
        window = self.window()
        grid = window.grid_dock
        if grid is not None and not self.runtime.binding_sites.active_site_id(int(receptor.id)):
            # Select an existing box for review; activation remains the user's choice.
            site = next((site for site in self.runtime.binding_sites.list_sites(molecule_id=int(receptor.id))
                         if site.is_defined), None)
            if site is not None:
                grid.focus_binding_site(receptor, site_id=int(site.id), ensure_selected=True)
        window.viewer.show_grid_panel()

    def _needs_search_box(self, programs) -> bool:
        """Whether any of the programs docks inside a box. The box belongs to the receptor, not to
        a program, so one check answers for all of them."""
        return any(self.runtime.docking.get_program_spec(program).requires_binding_site for program in programs)

    def _receptor_gaps(self, scope, *, needs_3d: bool, needs_box: bool) -> dict:
        """What a receptor scope lacks, counted by the database, and the first few names so the
        warning can say which ones: a scope holding a whole proteome still brings in NAMED rows."""
        molecules = self.runtime.molecules
        gaps = {"no_3d": 0, "no_3d_names": (), "no_box": 0, "no_box_names": (), "first_no_box": None}
        if needs_3d:
            flat = molecules.filter(scope, filters={"has_3d": False}, order=("id",))
            gaps["no_3d"] = molecules.count(flat)
            if gaps["no_3d"]:
                gaps["no_3d_names"] = self._first_names(flat)
        if needs_box:
            # A receptor with no structure was already counted above: one reason per receptor.
            without = molecules.filter(scope, filters={"excluded": False, "has_3d": True, "has_search_box": False},
                                       order=("id",))
            gaps["no_box"] = molecules.count(without)
            if gaps["no_box"]:
                first = list(molecules.stream(replace(without.scope, limit=NAMED)))
                gaps["first_no_box"] = int(first[0].id) if first else None
                gaps["no_box_names"] = tuple(self._receptor_label(row) for row in first)
        return gaps

    def _first_names(self, selection) -> tuple[str, ...]:
        """The names of this selection's first NAMED receptors, for a warning that names them."""
        return tuple(self._receptor_label(row)
                     for row in self.runtime.molecules.stream(replace(selection.scope, limit=NAMED)))

    @staticmethod
    def _receptor_label(row) -> str:
        return str(getattr(row, "name", "") or f"#{int(getattr(row, 'id', 0) or 0)}")

    def _save_prepare_ligands_to_workflow(self) -> None:
        from amdockvs.ui.tools.workflow_panel import save_to_workflow

        # Capture current config now (widget-free submit). check_required=False: in a workflow this
        # waits for the 3D step, so the submit-time has_3d gate would always fail.
        inputs = self._scope_inputs()
        target = self._selected_prep_target()
        programs = self._distinct_prep_programs() if target is None else [target]
        force = self.force_prepare_ligands.isChecked()
        # Captured now, not at run time: a workflow step keeps the destination it was saved with.
        executor = self.ligand_prep_destination.executor_name()
        build = dict(build_3d=self.build_3d_ligands.isChecked(), add_hs=self.add_hs_ligands.isChecked(),
                     **self._build_methods())

        def submit(rt, programs=programs, force=force, executor=executor, build=build):
            scope = self._resolve_ligand_scope(inputs["sel_lig"], run_kind=inputs["run_kind"],
                                               molecule_kind=inputs["ligand_type"])
            return [rt.docking.prepare_ligands(program=p, ligand_set=scope, force=force,
                                               executor_name=executor, check_required=False, **build)
                    for p in programs]

        save_to_workflow(self.window(), kind="prepare_ligands", name="Prepare ligands", category="prepare", submit=submit)

    def _save_prepare_receptors_to_workflow(self) -> None:
        from amdockvs.ui.tools.workflow_panel import save_to_workflow

        inputs = self._scope_inputs()
        target = self._selected_receptor_prep_target()
        programs = self._distinct_prep_programs(role="receptor") if target is None else [target]
        batch = max(1, int(self.prepare_receptor_batch_size.value()))
        force = self.force_prepare_receptors.isChecked()
        waters = self.keep_waters_receptors.isChecked()
        cofactors = self.keep_cofactors_receptors.isChecked()
        ions = self.ion_charges_receptors.isChecked()
        executor = self.receptor_prep_destination.executor_name()

        def submit(rt, programs=programs, batch=batch, force=force, executor=executor,
                   waters=waters, cofactors=cofactors, ions=ions):
            scope = self._run_receptor_scope(inputs)
            return [
                rt.docking.prepare_receptors(
                    program=p, receptor_set=scope, batch_size=batch, force=force, executor_name=executor,
                    keep_waters=waters, keep_cofactors=cofactors, ion_charges=ions,
                )
                for p in programs
            ]

        save_to_workflow(self.window(), kind="prepare_receptors", name="Prepare receptors", category="prepare", submit=submit)
