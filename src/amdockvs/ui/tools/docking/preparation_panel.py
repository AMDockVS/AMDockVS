from __future__ import annotations

from dataclasses import replace
from html import escape

from PySide6.QtCore import QSize, Qt
from PySide6.QtWidgets import (
    QCheckBox,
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
from amdockvs.ui.common.async_query import run_async
from amdockvs.ui.common.failures import recover_with, show_failures
from amdockvs.ui.common.job_follower import JobFollower
from amdockvs.ui.common.naming import NAMED, about
from amdockvs.ui.common.widgets import LigandSources, add_run_on, gate_workflow_save, split_button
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
from amdockvs.ui.view_ids import BUILD_ID, LIGANDS_VIEW_ID, PREP_STATUS_VIEW_ID, RECEPTOR_VIEW_ID, SHARDS_VIEW_ID
from amdockvs.ui.tools.docking.protocol_editor import NO_PROGRAM_SELECTED

# Why "Flexible residues" is off before any receptor is picked (see _set_flex_available).
_FLEX_NEEDS_RECEPTOR = "Select a receptor in the table to set its flexible residues."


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
    ] if hasattr(model, "warnings") else []
    # Receptors only: one is prepared once per site with flexible side chains (carving them
    # rewrites the rigid file), so the same molecule shows up in several rows.
    site_column = [
        ColumnDef("binding_site_id", label="Site", width=90, filterable=False, expr=site_name_expr(model),
                  formatter=lambda value: str(value or "") or "rigid"),
    ] if hasattr(model, "binding_site_id") else []
    return TableConfig(
        model_class=model,
        columns=[
            ColumnDef(molecule_column.key, label="Molecule", width=90, sortable=True, filterable=True,
                      align=AlignHint.RIGHT),
            *site_column,
            # Known families derived from the program registry — no static list to fall out of sync.
            ColumnDef("family", label="Family", width=120, sortable=True, filterable=True,
                      kind=ColumnKind.CHOICE,
                      choices=tuple(sorted({spec.preparation_engine for spec in list_docking_programs()}))),
            ColumnDef(
                payload_column.key,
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
        default_sort=[SortSpec(molecule_column.key, descending=True)],
        page_size=20,
        page_size_options=[10, 20, 50, 100],
        load_mode=TableLoadMode.INFINITE,
        show_row_numbers=False,
        show_vertical_header=True,
        multi_select=False,
        empty_message="No preparation records yet for this role",
    )


def _shard_prep_table_config() -> TableConfig:
    """The prepared files (catalog role `prepared:<family>`): a shard in one is prepared. A file
    holds many shards; what failed in them is in the Shards view's details."""
    from ms_flow.core.database.project_models import CatalogFile

    return TableConfig(
        model_class=CatalogFile,
        columns=[
            ColumnDef("id", label="File", width=70, sortable=True, align=AlignHint.RIGHT, kind=ColumnKind.INTEGER),
            ColumnDef("role", label="Family", width=130, sortable=True, filterable=True),
            ColumnDef("n_shards", label="Shards", width=90, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER),
            ColumnDef("n_records", label="Prepared", width=90, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER),
            ColumnDef("path", label="Path", width=320, sortable=True),
            ColumnDef("generation_id", label="Generation", width=90, sortable=True, align=AlignHint.RIGHT,
                      kind=ColumnKind.INTEGER, visible=False),
        ],
        default_filters=[FilterSpec("role", FilterOperator.LIKE, "prepared:%", label="prepared")],
        default_sort=[SortSpec("id", descending=False)],
        page_size=20,
        page_size_options=[10, 20, 50, 100],
        load_mode=TableLoadMode.INFINITE,
        show_row_numbers=False,
        show_vertical_header=True,
        multi_select=False,
        empty_message="No shard prepared yet",
    )


# One class per table: BoundTableWidget keys its saved column prefs by class.
class _LigandPrepTable(BoundTableWidget):
    pass


class _ShardPrepTable(BoundTableWidget):
    pass


class _ReceptorPrepTable(BoundTableWidget):
    pass


class PrepStatusView(QStackedWidget):
    """Prepared/not per (molecule, family), or per (shard, family): one page per role, each over
    its own table. The Docking Studio step and the tab on screen pick the role (`set_role`);
    one population shows at a time."""

    def __init__(self, *, runtime, role_type: str = "ligand", parent=None):
        super().__init__(parent)
        empty = "Open or create a project to inspect preparation status."
        self.pages = {
            role: table(runtime=runtime, config=_prep_table_config(role_type=role), empty_text=empty, parent=self)
            for role, table in (("ligand", _LigandPrepTable), ("receptor", _ReceptorPrepTable))
        }
        self.pages["shard"] = _ShardPrepTable(runtime=runtime, config=_shard_prep_table_config(),
                                              empty_text=empty, parent=self)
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
        self._prep_started: dict[str, set[int]] = {}  # follower noun -> the ids excluded before its run
        self.failures_dialog = None

        # Preparation area (image-3 design): a vertical target list on the left drives a
        # QStackedWidget of option pages — row 0 = General Options (force re-prepare), then
        # ONE page per preparation *family*, not per program: Vina,
        # gnina and AutoDock-GPU all write a single preparation row with family="ad4", so
        # listing them separately showed three targets for one job. Families not implied by
        # the Programs step are disabled in the list.
        # Rows and shards are two stores of ligands, not two protocols: prepare from either or
        # both. Shown once the project has shards (see _sync_ligand_source_choice); each count
        # links to its table, so no tab has to be frozen on this step.
        self.ligand_source_section = panel.add_section("Ligands from")
        # Both ticked: one click prepares everything; the sync unticks the table while it is empty.
        self.ligand_sources = LigandSources(self.ligand_source_section.body)
        self.ligand_sources.changed.connect(self._on_prep_sources_changed)
        self.ligand_sources.show_requested.connect(
            lambda source: self._open_catalog_view(SHARDS_VIEW_ID if source == "shards" else LIGANDS_VIEW_ID))
        self.ligand_source_section.add_row(self.ligand_sources)
        self.ligand_source_section.setVisible(False)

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
        self.prepare_ligand_batch_size = _spinbox(minimum=1, maximum=2048, value=64)
        self.prepare_ligand_batch_label = QLabel("Batch size", advanced)
        advanced.add_row(self.prepare_ligand_batch_label, self.prepare_ligand_batch_size)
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

    def _on_prep_sources_changed(self) -> None:
        self.prepare_ligands_button.setEnabled(bool(self._ligand_sources()))
        self._sync_ligand_table_filter()
        self._focus_ligand_view()
        self._dispatch_refresh()

    def _open_catalog_view(self, view_id: str) -> None:
        opener = getattr(self.window(), "open_or_focus_view", None)
        if callable(opener):
            opener(view_id)

    def _selected_file_ids(self) -> list[int] | None:
        """The files picked in the Shards table (right-click > Select); None = every file."""
        store = getattr(self.window(), "selection", None)
        return store.get("shard") if store is not None else None

    def _set_prep_source_counts(self, data: dict) -> None:
        """Each store's count beside its box, from whatever the last refresh computed."""
        rows = f"{int(data['ligands_total']):,} ligand(s)" if "ligands_total" in data else "Ligand rows"
        if "shards_total" in data:
            shards = (f"{int(data['shards_total']):,} shard(s) · {int(data['shard_records']):,} molecule(s) · "
                      f"{int(data['shards_prepared']):,} prepared")
            if data.get("shards_selected"):
                shards += f" · {int(data['shards_selected']):,} selected"
        else:
            shards = "Screening library"
        self.ligand_sources.set_counts(rows, shards)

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
        return self._in_scroll(page)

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
        try:
            scope = self._selected_receptor_scope()
        except Exception:  # noqa: BLE001 - no scope yet (no project, nothing selected): no note
            return
        self._cofactor_reads = getattr(self, "_cofactor_reads", 0) + 1
        read = self._cofactor_reads

        def apply(result) -> None:
            if read == self._cofactor_reads:  # a later scope's answer is the one that counts
                self._cofactor_receptors, self._cofactor_total = result
                self._show_cofactor_notice()

        def work():
            found = self.runtime.docking.receptor_cofactors(scope)
            return found, (self.runtime.molecules.count(scope) if found else 0)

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
        self._set_sharded_prep_mode(self._ligand_scope_is_sharded())
        if self._ligand_scope_is_sharded():
            # The shards table is the scope, whole: there is no molecule column to narrow on
            # and no per-molecule preparation to hide rows for. Free the Ligands table on the
            # way out — switching away from redocking is how we get here.
            self._release_ligand_table()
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

    def _unprepared_clause(self, role: str):
        """On its own step the table shows what preparation will actually touch: with
        `Force re-prepare` off that's only the rows still missing preparation. Receptors
        also stay visible while their selected programs need a defined, active search box.

        One NOT EXISTS per family, OR-ed: a row is worth showing while ANY selected family
        still lacks it. With K=1 (today) that's a single anti-join on the unique
        (molecule_id, role_type, engine) index — ~1 index probe per candidate row.

        A selection obeys it too: once every picked row is prepared the table is empty and
        says so. The selection is dropped from its status-bar chip, not from the table.
        """
        force = getattr(self, f"force_prepare_{role}s", None)
        if force is None or force.isChecked() or self.stepper.current_index != self._PREP_STEP[role]:
            return None
        engines = self._selected_prep_engines()
        if not engines:
            return None
        if role == "receptor" and self._needs_search_box(self._selected_programs()):
            # A prepared receptor still needs to be selectable to define or activate its box.
            return self.runtime.docking.receptor_setup_clause(engines=engines)
        return self.runtime.docking.unprepared_molecules_clause(
            role_type=role,
            engines=engines,
        )

    def _bind_ligand_table_signals(self, widget) -> None:
        # The catalog tab outlives this step and can be closed/reopened, so bind per widget
        # instance and only once.
        table = getattr(widget, "table", None)
        if table is None or table is self._bound_ligand_table:
            return
        table.selection_changed.connect(self._on_ligand_selection_changed)
        table.refresh_clicked.connect(self.refresh)
        self._bound_ligand_table = table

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
        self._refresh_cofactor_notice()  # the scope may have changed: so may its cofactors
        # Receptors whose box does not fit the method are hidden; reading their structures
        # happens off the GUI thread, then the scope is pushed again if the set changed.
        method = self._method()

        def apply(ids: list[int]) -> None:
            if not self.isVisible():
                return  # closed while the structures were read
            if method == self._method() and (method, ids) != getattr(self, "_misfit_receptors", None):
                self._misfit_receptors = (method, ids)
                self._push_receptor_scope(widget)

        run_async(lambda: self.runtime.docking.method_misfit_receptor_ids(method=method), apply,
                  on_error=lambda _exc: None, owner=self)

    def _push_receptor_scope(self, widget) -> None:
        clause = self._unprepared_clause("receptor")
        filters = [FilterSpec("molecule_type", FilterOperator.EQ, self._receptor_type(), label="receptor_type")]
        method, misfits = getattr(self, "_misfit_receptors", (None, []))
        if method == self._method() and misfits:
            filters.append(FilterSpec("id", FilterOperator.NOT_IN, misfits, label=f"method={method}"))
        widget.push_scope(
            self._SCOPE_KEY,
            filters=filters,
            clause=clause,
            empty_message="Every receptor in this scope is ready" if clause is not None else None,
            show_action=clause is None,
        )
        self._bind_receptor_table_signals(widget)

    def _bind_receptor_table_signals(self, widget) -> None:
        # Flexible residues follow the row clicked in the catalog table, exactly as they did
        # with the table this step used to embed.
        table = getattr(widget, "table", None)
        if table is None or table is self._bound_receptor_table:
            return
        table.row_clicked.connect(self._on_receptor_clicked)
        table.selection_changed.connect(self._on_receptor_selection_changed)
        table.refresh_clicked.connect(self.refresh)
        self._bound_receptor_table = table

    def _release_receptor_table(self) -> None:
        self._reset_receptor_focus()
        widget = self._catalog_receptor_widget()
        if widget is not None:
            widget.pop_scope(self._SCOPE_KEY)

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

    def _on_ligand_selection_changed(self, objects: list[object]) -> None:
        # Highlighting rows does not change the scope - narrowing the table does (right-click > Select).
        # This only keeps the preview honest while the user works in the table.
        self._req_preview_timer.start()

    def _prepare_ligands(self) -> None:
        if not self._selected_programs():
            self._warn("Prepare Ligands", NO_PROGRAM_SELECTED)
            return
        sources = self._ligand_sources()
        # The prep-target list picks scope: "General" → all selected engines, else just one.
        target = self._selected_prep_target()
        programs = self._distinct_prep_programs() if target is None else [target]
        job_ids: dict[str, str] = {}
        before: list[tuple[str, str]] = []  # jobs that run ahead of the row preparation (3D)
        if "rows" not in sources:
            self._prepare_ligand_shards(programs, [])
            return
        ligand_scope = self._prep_ligand_scope()
        # Read on the GUI thread; the submits run off it (each is a round trip to the engine).
        options = dict(
            batch_size=max(1, int(self.prepare_ligand_batch_size.value())),
            force=self.force_prepare_ligands.isChecked(),
            executor_name=self.ligand_prep_destination.executor_name(),
        )

        def submit(**deferred) -> None:
            for program in programs:
                if program not in job_ids:
                    job_ids[program] = self.runtime.docking.prepare_ligands(
                        program=program, ligand_set=ligand_scope, **options, **deferred)

        def generate_3d_then_submit() -> None:
            job_3d = self.runtime.chemistry.generate_3d_ligands(
                ligands=self.runtime.molecules.filter(ligand_scope, filters={"has_3d": False}),
                executor_name=options["executor_name"],
            )
            before.append(("3D generation", str(job_3d)))
            # Submitted now, runs after: the preparation resolves its ligands once the 3D job
            # is done, so the submit-time 3D check would refuse what is about to exist.
            submit(depends_on=[str(job_3d)], check_required=False)

        def failed(exc: Exception) -> None:
            self.prepare_ligands_button.setEnabled(True)
            if isinstance(exc, MissingLigand3DError):
                # The fix is one job away, so offer it here instead of sending the user off.
                choice = self._ask_missing_3d(exc.count)
                if choice == "generate":
                    self.prepare_ligands_button.setEnabled(False)
                    run_async(generate_3d_then_submit, submitted, on_error=failed, owner=self)
                    return
                self._follow_prep(self.ligand_prep_jobs, job_ids, before=before)
                if choice == "build":
                    self.window().tools.open_tool(BUILD_ID)
                return
            self._follow_prep(self.ligand_prep_jobs, job_ids, before=before)
            self._error("Prepare Ligands", exc)

        def submitted(_result) -> None:
            self.prepare_ligands_button.setEnabled(True)
            rows = [*before, *((self.ligand_prep_jobs.noun, job_id) for job_id in job_ids.values())]
            if "shards" in sources:
                # Side by side: the shard jobs run at a lower priority, so the table's take the
                # workers they can use and the shards get the rest.
                self._prepare_ligand_shards(programs, rows)
                return
            self._follow_prep(self.ligand_prep_jobs, job_ids, before=before)
            self.stepper.set_current_index(2)

        self.prepare_ligands_button.setEnabled(False)
        run_async(submit, submitted, on_error=failed, owner=self)

    def _ask_missing_3d(self, count: int) -> str:
        """What to do about ligands with no 3D coordinates: "generate", "build" or "" (cancel)."""
        box = QMessageBox(
            QMessageBox.Warning, "Prepare Ligands",
            f"{int(count)} ligand(s) have no 3D coordinates, and this preparation needs them.",
            parent=self,
        )
        box.setInformativeText(
            "Generate them now with the default settings and prepare as soon as they are ready, "
            "or open Build to choose protonation, the 3D method and minimization yourself."
        )
        generate = box.addButton("Generate 3D and prepare", QMessageBox.AcceptRole)
        build = box.addButton("Open Build…", QMessageBox.ActionRole)
        box.addButton(QMessageBox.Cancel)
        box.exec()
        return {generate: "generate", build: "build"}.get(box.clickedButton(), "")

    def _follow_prep(self, follower, job_ids: dict[str, str], unit: str = "batches", before=()) -> None:
        # ponytail: one entry per program; they run side by side, so "step i of n" only
        # means "job i". Fine while every selected program shares one prep family (K=1).
        if job_ids or before:
            # What the engine can't prepare gets excluded: the failures are the ids excluded since now.
            self._prep_started[follower.noun] = self.runtime.molecules.excluded_ids()
            # The noun says ligand/receptor; the program is noise (families share one prep).
            follower.follow([*before, *((follower.noun, job_id) for job_id in job_ids.values())], unit=unit)

    def _report_prep_failures(self, follower) -> None:
        since = self._prep_started.pop(follower.noun, None)
        if since is not None:
            run_async(lambda: self.runtime.molecules.excluded_since(since),
                      lambda rows: self._show_prep_failures(follower.noun, rows), owner=self)

    def _show_prep_failures(self, noun: str, rows: list[tuple[int, str, str]]) -> None:
        self.failures_dialog = show_failures(
            self, noun, rows, recover_with(self.runtime, self.refresh),
        ) or self.failures_dialog

    def _set_sharded_prep_mode(self, sharded: bool) -> None:
        """A physical shard is already the HTP task, so no second batch control applies."""
        self.prepare_ligand_batch_label.setVisible(not sharded)
        self.prepare_ligand_batch_size.setVisible(not sharded)

    def _prepare_ligand_shards(self, programs: list[str], before: list[tuple[str, str]]) -> None:
        """Same button, same programs, shard-sized work: no batch — one shard is one task.

        The Shards selection narrows it; "Force re-prepare" still means what it says. `before`
        are the row jobs already submitted, followed ahead of the shard jobs.
        """
        jobs: list[tuple[str, str, str]] = []
        options = dict(
            force=self.force_prepare_ligands.isChecked(),
            file_ids=self._selected_file_ids(),
            executor_name=self.ligand_prep_destination.executor_name(),
        )

        def submit() -> None:
            for program in programs:
                jobs.append(("Shard preparation",
                             self.runtime.docking.prepare_ligand_shards(program=program, **options), "shards"))

        def done(exc: Exception | None) -> None:
            self.prepare_ligands_button.setEnabled(True)
            self._follow_prep(self.ligand_prep_jobs, {}, before=[*before, *jobs])
            if exc is not None:
                self._error("Prepare Ligands", exc)
                return
            self.stepper.set_current_index(2)

        self.prepare_ligands_button.setEnabled(False)
        run_async(submit, lambda _r: done(None), on_error=done, owner=self)

    def _prepare_receptors(self) -> None:
        if not self._selected_programs():
            self._warn("Prepare Receptors", NO_PROGRAM_SELECTED)
            return
        target = self._selected_receptor_prep_target()
        programs = self._distinct_prep_programs(role="receptor") if target is None else [target]
        try:
            receptor_scope = self._selected_receptor_scope()
            needs_box = self._needs_search_box(programs)
        except Exception as exc:
            self._error("Prepare Receptor", exc)
            return
        self.prepare_receptor_button.setEnabled(False)
        # Read on the GUI thread, used off it: which cofactors this run would leave out.
        ask_cofactors = not self.keep_cofactors_receptors.isChecked()
        engines = () if self.force_prepare_receptors.isChecked() else tuple(
            {self.runtime.docking.get_program_spec(p).preparation_engine for p in programs})

        def gaps_of_run() -> dict:
            gaps = self._receptor_gaps(receptor_scope, needs_3d=True, needs_box=needs_box)
            gaps["cofactors"] = (self.runtime.docking.receptor_cofactors(receptor_scope, unprepared_for=engines)
                                 if ask_cofactors else {})
            gaps["receptors"] = self.runtime.molecules.count(receptor_scope) if gaps["cofactors"] else 0
            return gaps

        def checked(gaps: dict) -> None:
            self.prepare_receptor_button.setEnabled(True)
            self._prepare_receptors_checked(programs, receptor_scope, gaps)

        def failed(exc: Exception) -> None:
            self.prepare_receptor_button.setEnabled(True)
            self._error("Prepare Receptor", exc)

        # Two counts over a scope that can hold a whole proteome: off the GUI thread.
        run_async(gaps_of_run, checked, on_error=failed, owner=self)

    def _prepare_receptors_checked(self, programs: list[str], receptor_scope, gaps: dict) -> None:
        if gaps["no_3d"] and self._ask_missing_receptor_3d(gaps["no_3d"], gaps["no_3d_names"]) == "build":
            build = self.window().tools.open_tool(BUILD_ID)
            build.tabs.setCurrentWidget(build.proteins_tab)
            return
        if not self._confirm_receptor_search_boxes(gaps, title="Prepare Receptors"):
            return
        if gaps.get("cofactors") and not self._confirm_cofactors(gaps["cofactors"], gaps.get("receptors", 0)):
            return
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

        def submit() -> None:  # off the GUI thread: each submit is a round trip to the engine
            for program in programs:
                job_ids[program] = self.runtime.docking.prepare_receptors(program=program, **options)

        def done(exc: Exception | None) -> None:
            self.prepare_receptor_button.setEnabled(True)
            self._follow_prep(self.receptor_prep_jobs, job_ids)
            if isinstance(exc, ValueError):
                self._warn("Prepare Receptor", str(exc))
            elif exc is not None:
                self._error("Prepare Receptor", exc)
            else:
                self.stepper.set_current_index(3)

        self.prepare_receptor_button.setEnabled(False)
        run_async(submit, lambda _r: done(None), on_error=done, owner=self)

    def _ask_missing_receptor_3d(self, count: int, names=()) -> str:
        """Offer structure prediction, or keep preparing while skipping sequence-only rows."""
        box = QMessageBox(
            QMessageBox.Warning, "Prepare Receptors",
            about(count, names, "receptor", "has no 3D structure and will be skipped if you continue",
                  sep=":\n"),
            parent=self,
        )
        box.setInformativeText(
            "Open Build → Proteins to predict structures from their sequences, "
            "or continue preparing the receptors that already have 3D coordinates."
        )
        build = box.addButton("Open Build → Proteins…", QMessageBox.ActionRole)
        proceed = box.addButton("Continue and skip", QMessageBox.AcceptRole)
        box.setDefaultButton(proceed)
        box.setEscapeButton(proceed)
        box.exec()
        return "build" if box.clickedButton() is build else "continue"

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

    def _confirm_cofactors(self, found: dict, total: int) -> bool:
        """Receptors this run prepares carry a cofactor and "Include cofactors" is off: keep
        them (the box is ticked), leave them out, or go back. False only for going back."""
        what, many = _cofactor_summary(found, total)
        them = "them" if many or len(found) > 1 else "it"
        box = QMessageBox(QMessageBox.Icon.Question, "Prepare Receptors", f"{what}.", parent=self)
        box.setInformativeText(
            f"<i>Include cofactors</i> is off, so preparation leaves {them} out, and an empty "
            f"cofactor pocket is a site the ligand can wrongly dock into. Including {them} changes "
            "only the receptors that carry one.")
        include = box.addButton("Include cofactors", QMessageBox.ButtonRole.AcceptRole)
        leave = box.addButton("Leave out", QMessageBox.ButtonRole.DestructiveRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(include)
        box.exec()
        if box.clickedButton() is include:
            self.keep_cofactors_receptors.setChecked(True)  # the options below read the box
            return True
        return box.clickedButton() is leave

    def _first_names(self, selection) -> tuple[str, ...]:
        """The names of this selection's first NAMED receptors, for a warning that names them."""
        return tuple(self._receptor_label(row)
                     for row in self.runtime.molecules.stream(replace(selection.scope, limit=NAMED)))

    @staticmethod
    def _receptor_label(row) -> str:
        return str(getattr(row, "name", "") or f"#{int(getattr(row, 'id', 0) or 0)}")

    def _confirm_receptor_search_boxes(self, gaps: dict, *, title: str) -> bool:
        if not gaps["no_box"] or self._ask_missing_receptor_box(
                gaps["no_box"], gaps["no_box_names"], title=title) != "box":
            return True
        receptor = self.runtime.molecules.get(int(gaps["first_no_box"])) if gaps["first_no_box"] else None
        if receptor is not None:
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
        return False

    def _ask_missing_receptor_box(self, count: int, names=(), *, title: str) -> str:
        box = QMessageBox(
            QMessageBox.Warning, title,
            about(count, names, "receptor",
                  "has no defined, active search box and will be skipped during docking", sep=":\n"),
            parent=self,
        )
        box.setInformativeText(
            "Define and activate a search box, or select an existing box and activate it. "
            "Receptor preparation can still proceed without a box."
        )
        define = box.addButton("Define or activate box…", QMessageBox.ActionRole)
        proceed = box.addButton("Continue and skip", QMessageBox.AcceptRole)
        # Defining the box is the default: skipping a receptor silently is the destructive
        # choice, so Enter no longer takes it. Escape still continues, because preparation
        # itself needs no box — only docking does.
        box.setDefaultButton(define)
        box.setEscapeButton(proceed)
        box.exec()
        return "box" if box.clickedButton() is define else "continue"

    def _save_prepare_ligands_to_workflow(self) -> None:
        from amdockvs.ui.tools.workflow_panel import save_to_workflow

        # Capture current config now (widget-free submit). check_required=False: in a workflow this
        # waits for the 3D step, so the submit-time has_3d gate would always fail.
        # The "Ligands from" boxes too: a step saved with only Shards ticked prepares only shards.
        sources = self._ligand_sources()
        scope = self._prep_ligand_scope() if "rows" in sources else None
        file_ids = self._selected_file_ids() if "shards" in sources else None
        target = self._selected_prep_target()
        programs = self._distinct_prep_programs() if target is None else [target]
        batch = max(1, int(self.prepare_ligand_batch_size.value()))
        force = self.force_prepare_ligands.isChecked()
        # Captured now, not at run time: a workflow step keeps the destination it was saved with.
        executor = self.ligand_prep_destination.executor_name()

        def submit(rt, programs=programs, sources=sources, scope=scope, file_ids=file_ids,
                   batch=batch, force=force, executor=executor):
            jobs = []
            if "rows" in sources:
                jobs += [
                    rt.docking.prepare_ligands(
                        program=p, ligand_set=scope, batch_size=batch, force=force,
                        executor_name=executor, check_required=False,
                    )
                    for p in programs
                ]
            if "shards" in sources:  # beside the table's, at a lower priority, as from the button
                jobs += [
                    rt.docking.prepare_ligand_shards(program=p, force=force, file_ids=file_ids,
                                                     executor_name=executor)
                    for p in programs
                ]
            return jobs

        save_to_workflow(self.window(), kind="prepare_ligands", name="Prepare ligands", category="prepare", submit=submit)

    def _save_prepare_receptors_to_workflow(self) -> None:
        from amdockvs.ui.tools.workflow_panel import save_to_workflow

        scope = self._selected_receptor_scope()
        target = self._selected_receptor_prep_target()
        programs = self._distinct_prep_programs(role="receptor") if target is None else [target]
        batch = max(1, int(self.prepare_receptor_batch_size.value()))
        force = self.force_prepare_receptors.isChecked()
        waters = self.keep_waters_receptors.isChecked()
        cofactors = self.keep_cofactors_receptors.isChecked()
        ions = self.ion_charges_receptors.isChecked()
        executor = self.receptor_prep_destination.executor_name()

        def submit(rt, programs=programs, scope=scope, batch=batch, force=force, executor=executor,
                   waters=waters, cofactors=cofactors, ions=ions):
            return [
                rt.docking.prepare_receptors(
                    program=p, receptor_set=scope, batch_size=batch, force=force, executor_name=executor,
                    keep_waters=waters, keep_cofactors=cofactors, ion_charges=ions,
                )
                for p in programs
            ]

        save_to_workflow(self.window(), kind="prepare_receptors", name="Prepare receptors", category="prepare", submit=submit)
