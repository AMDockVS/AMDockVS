from __future__ import annotations

from typing import Any

from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QStackedWidget,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)
from amdockvs.chemistry.filtering import (
    SMALL_MOLECULE_FIELD_SPECS,
    SmallMoleculeFilterCriteria,
    SmallMoleculeFilterOperator,
    SmallMoleculeFilterRule,
)
from amdockvs.models.molecules import MoleculeType, MoleculeUsageClass
from amdockvs.ui.common.async_query import run_async
from amdockvs.ui.view_ids import FILTER_ID, LIGANDS_VIEW_ID


# Exclusions written by this tool carry this reason prefix so Recover can tell "excluded by the
# filter" from exclusions owned by other tools (manual, diversity, ...) and never touch those.
FILTER_REASON_PREFIX = "ui.moltools.filter"


def _cut_reason(action: str, criteria: SmallMoleculeFilterCriteria) -> str:
    """The reason an Apply writes: its own, so the Cuts list can tell two filter runs apart."""
    from datetime import datetime

    rules = ", ".join(f"{rule.field} {_operator_label(rule.operator)} {rule.value}" for rule in criteria.rules)
    return f"{FILTER_REASON_PREFIX}:{action} {datetime.now():%Y-%m-%d %H:%M:%S} ({rules or 'no rules'})"


def _operator_label(operator: str) -> str:
    return {
        SmallMoleculeFilterOperator.LT: "<",
        SmallMoleculeFilterOperator.LTE: "<=",
        SmallMoleculeFilterOperator.GT: ">",
        SmallMoleculeFilterOperator.GTE: ">=",
        SmallMoleculeFilterOperator.EQ: "=",
        SmallMoleculeFilterOperator.HAS_ANY: "has any",
        SmallMoleculeFilterOperator.IS_EMPTY: "is empty",
    }.get(str(operator or ""), str(operator or ""))


class SmallMoleculeFilterRuleRow(QWidget):
    changed = Signal()

    def __init__(self, *, on_remove, parent=None):
        super().__init__(parent)
        self._on_remove = on_remove
        layout = QHBoxLayout(self)
        # layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)

        self.field_combo = QComboBox(self)
        for field_name, spec in SMALL_MOLECULE_FIELD_SPECS.items():
            self.field_combo.addItem(str(spec.get("label") or field_name), field_name)
        self.operator_combo = QComboBox(self)
        self.int_value = QSpinBox(self)
        self.int_value.setRange(-1_000_000, 1_000_000)
        self.double_value = QDoubleSpinBox(self)
        self.double_value.setRange(-1_000_000.0, 1_000_000.0)
        self.double_value.setDecimals(4)
        self.double_value.setSingleStep(0.1)
        self.remove_button = QPushButton("Remove", self)

        self.field_combo.currentIndexChanged.connect(self._sync_from_field)
        self.remove_button.clicked.connect(self._on_remove)

        layout.addWidget(self.field_combo, 3)
        layout.addWidget(self.operator_combo, 2)
        layout.addWidget(self.int_value, 2)
        layout.addWidget(self.double_value, 2)
        layout.addWidget(self.remove_button, 1)

        self._sync_from_field()
        self.field_combo.currentIndexChanged.connect(self.changed)
        self.operator_combo.currentIndexChanged.connect(self.changed)
        self.int_value.valueChanged.connect(self.changed)
        self.double_value.valueChanged.connect(self.changed)

    def _sync_from_field(self) -> None:
        field_name = str(self.field_combo.currentData() or "")
        spec = SMALL_MOLECULE_FIELD_SPECS.get(field_name, {})
        operators = tuple(spec.get("operators") or ())
        previous = str(self.operator_combo.currentData() or "")
        self.operator_combo.blockSignals(True)
        self.operator_combo.clear()
        for operator in operators:
            self.operator_combo.addItem(_operator_label(operator), operator)
        index = self.operator_combo.findData(previous)
        self.operator_combo.setCurrentIndex(index if index >= 0 else 0)
        self.operator_combo.blockSignals(False)

        kind = str(spec.get("kind") or "")
        self.int_value.setVisible(kind == "int")
        self.double_value.setVisible(kind == "float")

    def to_rule(self) -> SmallMoleculeFilterRule | None:
        field_name = str(self.field_combo.currentData() or "")
        operator = str(self.operator_combo.currentData() or "")
        spec = SMALL_MOLECULE_FIELD_SPECS.get(field_name)
        if spec is None or not operator:
            return None
        kind = str(spec.get("kind") or "")
        value: float | int | None = None
        if kind == "int":
            value = int(self.int_value.value())
        elif kind == "float":
            value = float(self.double_value.value())
        return SmallMoleculeFilterRule(field=field_name, operator=operator, value=value)


class SmallMoleculeFilterRulesWidget(QWidget):
    changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        # layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        self._rows_layout = QVBoxLayout()
        # self._rows_layout.setContentsMargins(0, 0, 0, 0)
        self._rows_layout.setSpacing(6)
        controls = QHBoxLayout()
        self.add_rule_button = QPushButton("Add Rule", self)
        self.add_rule_button.clicked.connect(self.add_rule)
        controls.addWidget(self.add_rule_button)
        controls.addStretch(1)
        layout.addLayout(self._rows_layout)
        layout.addLayout(controls)

    def add_rule(self) -> None:
        row = SmallMoleculeFilterRuleRow(on_remove=lambda: self._remove_row(row), parent=self)
        row.changed.connect(self.changed)
        self._rows_layout.addWidget(row)
        self.changed.emit()

    def _remove_row(self, row: SmallMoleculeFilterRuleRow) -> None:
        self._rows_layout.removeWidget(row)
        row.deleteLater()
        self.changed.emit()

    def criteria(self) -> SmallMoleculeFilterCriteria:
        rules: list[SmallMoleculeFilterRule] = []
        for index in range(self._rows_layout.count()):
            item = self._rows_layout.itemAt(index)
            widget = item.widget() if item is not None else None
            if isinstance(widget, SmallMoleculeFilterRuleRow):
                rule = widget.to_rule()
                if rule is not None:
                    rules.append(rule)
        return SmallMoleculeFilterCriteria(rules=tuple(rules))


class MoleculeTypePlaceholderWidget(QWidget):
    def __init__(self, message: str, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        # layout.setContentsMargins(0, 0, 0, 0)
        label = QLabel(message, self)
        label.setWordWrap(True)
        layout.addWidget(label)
        layout.addStretch(1)


class MoleculeFilterWidget(QWidget):
    def __init__(self, *, runtime, parent=None):
        super().__init__(parent)
        self.runtime = runtime
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

        outer = QVBoxLayout(self)
        # outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(8)

        # if getattr(runtime, "active_context", None) is None:
        #     label = QLabel("Open or create a project to filter molecules.", self)
        #     label.setAlignment(Qt.AlignCenter)
        #     outer.addWidget(label)
        #     return

        toolbar = QHBoxLayout()
        self.refresh_button = QPushButton("Refresh", self)
        self.refresh_button.clicked.connect(self.refresh)
        toolbar.addWidget(self.refresh_button)
        self.open_ligands_button = QPushButton("Open Ligands", self)
        self.open_ligands_button.clicked.connect(self._open_ligands)
        toolbar.addWidget(self.open_ligands_button)
        toolbar.addStretch(1)
        outer.addLayout(toolbar)

        scroll = QScrollArea(self)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        outer.addWidget(scroll, 1)

        body = QWidget(scroll)
        body.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)
        self._body_layout = QVBoxLayout(body)
        # self._body_layout.setContentsMargins(0, 0, 0, 0)
        self._body_layout.setSpacing(8)
        scroll.setWidget(body)

        self.scope_box = QGroupBox("Source", self)
        scope_layout = QFormLayout(self.scope_box)
        self.molecule_type_combo = QComboBox(self.scope_box)
        self.molecule_type_combo.addItem("Small Molecules", MoleculeType.SMALL_MOLECULE)
        self.molecule_type_combo.addItem("Proteins", MoleculeType.PROTEIN)
        self.molecule_type_combo.addItem("Peptides", MoleculeType.PEPTIDE)
        self.molecule_type_combo.addItem("Nucleotides", MoleculeType.NUCLEOTIDE)
        self.molecule_type_combo.addItem("Polymers", MoleculeType.POLYMER)
        self.molecule_type_combo.currentIndexChanged.connect(self._sync_filter_stack)
        self.target_scope_combo = QComboBox(self.scope_box)
        self.target_scope_combo.addItem("Outside Sets", "outside_sets")
        self.target_scope_combo.addItem("Inside Sets", "inside_sets")
        self.target_scope_combo.addItem("All Molecules", "all_molecules")
        self.target_scope_combo.addItem("Specific Set", "specific_set")
        self.target_scope_combo.currentIndexChanged.connect(self._sync_scope_controls)
        self.set_combo = QComboBox(self.scope_box)
        self.usage_scope_combo = QComboBox(self.scope_box)
        self.usage_scope_combo.addItem("General", MoleculeUsageClass.GENERAL)
        self.usage_scope_combo.addItem("Reference", MoleculeUsageClass.REFERENCE)
        self.usage_scope_combo.addItem("Derived", MoleculeUsageClass.DERIVED)
        self.usage_scope_combo.addItem("General + Reference", (MoleculeUsageClass.GENERAL, MoleculeUsageClass.REFERENCE))
        self.usage_scope_combo.addItem("All", None)
        # The action implies the state scope + what Apply does — one direction only, so no run
        # ever flips a side it doesn't own (see FILTER_REASON_PREFIX).
        self.action_combo = QComboBox(self.scope_box)
        self.action_combo.addItem("Enrich - exclude failing molecules", "enrich")
        self.action_combo.addItem("Recover - re-include filter-excluded that now pass", "recover")
        self.action_combo.addItem("Tag matches to a set (no state change)", "tag")
        self.action_combo.currentIndexChanged.connect(self._sync_action_controls)
        self.set_name_edit = QLineEdit(self.scope_box)
        self.set_name_edit.setPlaceholderText("New set name")
        scope_layout.addRow("Molecule Type", self.molecule_type_combo)
        scope_layout.addRow("Action", self.action_combo)
        scope_layout.addRow("Target", self.target_scope_combo)
        scope_layout.addRow("Set", self.set_combo)
        scope_layout.addRow("Usage", self.usage_scope_combo)
        self.set_name_row_label = QLabel("Tag into set", self.scope_box)
        scope_layout.addRow(self.set_name_row_label, self.set_name_edit)
        self._body_layout.addWidget(self.scope_box)

        self.filter_box = QGroupBox("Filters", self)
        filter_layout = QVBoxLayout(self.filter_box)
        self.filter_stack = QStackedWidget(self.filter_box)
        self.small_molecule_rules_widget = SmallMoleculeFilterRulesWidget(self.filter_box)
        self.protein_placeholder = MoleculeTypePlaceholderWidget(
            "Protein filters are not defined yet for this workspace. Select Small Molecules to configure criteria.",
            self.filter_box,
        )
        self.peptide_placeholder = MoleculeTypePlaceholderWidget(
            "Peptide filters are not defined yet for this workspace. Select Small Molecules to configure criteria.",
            self.filter_box,
        )
        self.nucleotide_placeholder = MoleculeTypePlaceholderWidget(
            "Nucleotide filters are not defined yet for this workspace. Select Small Molecules to configure criteria.",
            self.filter_box,
        )
        self.polymer_placeholder = MoleculeTypePlaceholderWidget(
            "Polymer filters are not defined yet for this workspace. Select Small Molecules to configure criteria.",
            self.filter_box,
        )
        self.filter_stack.addWidget(self.small_molecule_rules_widget)
        self.filter_stack.addWidget(self.protein_placeholder)
        self.filter_stack.addWidget(self.peptide_placeholder)
        self.filter_stack.addWidget(self.nucleotide_placeholder)
        self.filter_stack.addWidget(self.polymer_placeholder)
        filter_layout.addWidget(self.filter_stack)
        self._body_layout.addWidget(self.filter_box)

        actions = QHBoxLayout()
        self.preview_button = QPushButton("Preview Filter", self)
        self.preview_button.clicked.connect(self._request_preview)
        self.apply_filter_button = QPushButton("Apply Preview", self)
        self.apply_filter_button.setEnabled(False)
        self.apply_filter_button.clicked.connect(self._apply_preview)
        actions.addWidget(self.preview_button)
        actions.addWidget(self.apply_filter_button)
        actions.addStretch(1)
        self._body_layout.addLayout(actions)

        self.persist_descriptors = QCheckBox("Persist descriptors", self)
        self.persist_descriptors.setChecked(True)
        self.persist_descriptors.setToolTip("Save properties calculated during the preview to the molecule records.")
        self._body_layout.addWidget(self.persist_descriptors)
        self.progress_bar = QProgressBar(self)
        self.progress_bar.hide()
        self._body_layout.addWidget(self.progress_bar)
        self._progress_timer = QTimer(self, interval=250)
        self._progress_timer.timeout.connect(self._update_progress)
        self._progress_preview = None
        self._displayed_preview = None
        self.summary_label = QLabel("Ready.", self)
        self.summary_label.setWordWrap(True)
        self._body_layout.addWidget(self.summary_label)

        # Every exclusion grouped by its reason: each filter Apply, diversity pick or failed
        # preparation is one cut, undone as a whole.
        self.cuts_box = QGroupBox("Cuts", self)
        cuts_layout = QVBoxLayout(self.cuts_box)
        self.cuts_tree = QTreeWidget(self.cuts_box)
        self.cuts_tree.setHeaderLabels(["Excluded because", "Molecules"])
        self.cuts_tree.setRootIsDecorated(False)
        self.cuts_tree.setMinimumHeight(120)
        self.cuts_tree.itemSelectionChanged.connect(
            lambda: self.undo_cut_button.setEnabled(bool(self.cuts_tree.selectedItems())))
        cuts_layout.addWidget(self.cuts_tree)
        cut_actions = QHBoxLayout()
        self.undo_cut_button = QPushButton("Re-include", self.cuts_box)
        self.undo_cut_button.setToolTip("Re-include every molecule of the selected cut.")
        self.undo_cut_button.setEnabled(False)
        self.undo_cut_button.clicked.connect(self._undo_cut)
        cut_actions.addWidget(self.undo_cut_button)
        cut_actions.addStretch(1)
        cuts_layout.addLayout(cut_actions)
        self._body_layout.addWidget(self.cuts_box)

        self._body_layout.addStretch(1)
        for combo in (self.action_combo, self.molecule_type_combo, self.target_scope_combo,
                      self.set_combo, self.usage_scope_combo):
            combo.currentIndexChanged.connect(self._clear_displayed_preview)
        self.set_name_edit.textChanged.connect(self._clear_displayed_preview)
        self.persist_descriptors.toggled.connect(self._clear_displayed_preview)
        self.small_molecule_rules_widget.changed.connect(self._clear_displayed_preview)
        self.refresh()

    def _list_molecule_sets(self):
        return self.runtime.molecules.list_sets()

    def _selected_set_ref(self):
        data = self.set_combo.currentData()
        return self.runtime.molecules.resolve_set(int(data)) if data not in (None, "") else None

    def _selected_target_scope(self) -> str:
        return str(self.target_scope_combo.currentData() or "outside_sets").strip().lower() or "outside_sets"

    def _sync_scope_controls(self) -> None:
        self.set_combo.setEnabled(self._selected_target_scope() == "specific_set")

    def _selected_molecule_type(self) -> str:
        return str(self.molecule_type_combo.currentData() or MoleculeType.SMALL_MOLECULE)

    def _sync_filter_stack(self) -> None:
        molecule_type = self._selected_molecule_type()
        mapping = {
            MoleculeType.SMALL_MOLECULE: 0,
            MoleculeType.PROTEIN: 1,
            MoleculeType.PEPTIDE: 2,
            MoleculeType.NUCLEOTIDE: 3,
            MoleculeType.POLYMER: 4,
        }
        self.filter_stack.setCurrentIndex(mapping.get(molecule_type, 0))
        title_map = {
            MoleculeType.SMALL_MOLECULE: "Small Molecule Filters",
            MoleculeType.PROTEIN: "Protein Filters",
            MoleculeType.PEPTIDE: "Peptide Filters",
            MoleculeType.NUCLEOTIDE: "Nucleotide Filters",
            MoleculeType.POLYMER: "Polymer Filters",
        }
        self.filter_box.setTitle(title_map.get(molecule_type, "Filters"))

    def _populate_scope_combo(self) -> None:
        selected = self.set_combo.currentData()
        self.set_combo.blockSignals(True)
        self.set_combo.clear()
        self.set_combo.addItem("Select a set", None)
        for record in self._list_molecule_sets():
            label = f"#{int(record.id or 0)}  {record.name or 'unnamed_set'}"
            purpose = str(getattr(record, "purpose", "") or "").strip()
            if purpose:
                label = f"{label} [{purpose}]"
            self.set_combo.addItem(label, int(record.id or 0))
        index = self.set_combo.findData(selected)
        self.set_combo.setCurrentIndex(index if index >= 0 else 0)
        self.set_combo.blockSignals(False)

    def _selected_action(self) -> str:
        return str(self.action_combo.currentData() or "enrich").strip().lower() or "enrich"

    def _sync_action_controls(self) -> None:
        # The action owns the state scope, so the only extra control it drives is the set name,
        # relevant to Tag alone.
        is_tag = self._selected_action() == "tag"
        self.set_name_edit.setVisible(is_tag)
        self.set_name_row_label.setVisible(is_tag)
        self.preview_button.setText("Preview Tag to Set" if is_tag else "Preview Filter")

    def _action_excluded_value(self) -> bool:
        # Enrich/Tag scan active molecules; Recover scans the ones the filter excluded.
        return self._selected_action() == "recover"

    def _source_label(self) -> str:
        action = self._selected_action()
        target_scope = self._selected_target_scope()
        selected_set = self._selected_set_ref()
        usage_label = self.usage_scope_combo.currentText().strip().lower()
        where = {
            "specific_set": f"set #{selected_set.id if selected_set is not None else ''}",
            "inside_sets": "inside sets",
            "all_molecules": "all molecules",
        }.get(target_scope, "outside sets")
        return f"{where}, action={action}, usage={usage_label}"

    def _selected_usage_scope(self):
        return self.usage_scope_combo.currentData()

    def _capture_scope(self):
        # Reads widgets → must run on the GUI thread. Returns a scope the worker can stream from.
        target_scope = self._selected_target_scope()
        selected_set = self._selected_set_ref() if target_scope == "specific_set" else None
        if target_scope == "specific_set" and selected_set is None:
            raise ValueError("Select a set before applying a set-scoped filter.")
        in_set: bool | None = None
        if target_scope == "outside_sets":
            in_set = False
        elif target_scope == "inside_sets":
            in_set = True
        return self.runtime.molecules.select(
            source=selected_set,
            molecule_type=self._selected_molecule_type(),
            excluded=self._action_excluded_value(),
            in_set=in_set,
            usage_class=self._selected_usage_scope(),
        )

    def _filter_plan(self) -> dict[str, Any]:
        # GUI thread: capture widgets into domain values; workers never touch Qt objects.
        if self._selected_molecule_type() != MoleculeType.SMALL_MOLECULE:
            raise NotImplementedError("Filter criteria are only implemented for small molecules right now.")
        action = self._selected_action()
        set_name = self.set_name_edit.text().strip()
        if action == "tag" and not set_name:
            raise ValueError("Enter a set name to tag matches into.")
        return {
            "action": action,
            "criteria": self.small_molecule_rules_widget.criteria(),
            "scope": self._capture_scope(),
            # Recover only re-includes exclusions this filter owns — never manual/diversity ones.
            "exclusion_reason_prefix": FILTER_REASON_PREFIX if action == "recover" else "",
            "set_name": set_name,
            "source_label": self._source_label(),
        }

    def _update_summary(self, action: str, counts: dict[str, int], source_label: str) -> None:
        scanned = counts["scanned"]
        matched, nonmatched, skipped = counts["matched"], counts["nonmatched"], counts["skipped"]
        if action == "recover":
            outcome = f"Will re-activate {matched} that now pass; {nonmatched} stay excluded."
        elif action == "tag":
            outcome = f"Will tag {matched} match(es) into a set."
        else:
            outcome = f"Will exclude {nonmatched} that fail; {matched} pass and stay active."
        text = f"Scope: {source_label}. Scanned {scanned:,} molecule(s)."
        if counts["evaluable"]:
            text += f" Matched {matched}. {outcome}"
        if skipped:
            text += f"\nSkipped {skipped:,} molecule(s) with properties that could not be evaluated."
        if counts.get("computed"):
            text += f"\nCalculated properties for {counts['computed']:,} molecule(s). Saved {counts['persisted']:,}."
        self.summary_label.setText(text)

    def _open_ligands(self) -> None:
        main_window = self.window()
        if hasattr(main_window, "open_or_focus_view"):
            main_window.open_or_focus_view(LIGANDS_VIEW_ID)

    def _clear_displayed_preview(self) -> None:
        self._displayed_preview = None
        self.apply_filter_button.setEnabled(False)
        self.summary_label.setText("Ready.")

    def _set_running(self, running: bool) -> None:
        for widget in (self.preview_button, self.scope_box, self.filter_box, self.persist_descriptors, self.cuts_box):
            widget.setEnabled(not running)
        self.apply_filter_button.setEnabled(not running and self._displayed_preview is not None)

    def _on_evaluation_error(self, exc: Exception) -> None:
        self.summary_label.setText("Filter operation failed.")
        QMessageBox.critical(self, "Molecule Filter", str(exc))

    def _update_progress(self) -> None:
        if self._progress_preview is None:
            return
        state = self._progress_preview.progress()
        total = state["total"]
        self.progress_bar.setRange(0, 100 if total else 0)
        if total:
            self.progress_bar.setValue(int(state["percent"]))
            self.progress_bar.setFormat(f"{state['stage']} · {state['done']:,}/{total:,} molecules · %p%")
        else:
            self.progress_bar.setFormat(state["stage"])

    def _request_preview(self) -> None:
        try:
            plan = self._filter_plan()
            preview, job_id = self.runtime.molecules.submit_filter_preview(
                plan["scope"], plan["criteria"], exclusion_reason_prefix=plan["exclusion_reason_prefix"],
                persist_descriptors=self.persist_descriptors.isChecked(),
            )
        except Exception as exc:
            self._on_evaluation_error(exc)
            return
        self._clear_displayed_preview()
        if job_id is None:
            self._show_preview(plan, preview, preview.summary())
            return
        self._set_running(True)
        self.summary_label.setText("Building filter preview.")
        self._track_progress(preview)
        self._wait_for_filter_job(job_id, preview.summary, lambda counts: self._show_preview(plan, preview, counts))

    def _track_progress(self, preview) -> None:
        self._progress_preview = preview
        self.progress_bar.show()
        self._update_progress()
        self._progress_timer.start()

    def _wait_for_filter_job(self, job_id, read_result, on_result) -> None:
        def work():
            status = self.runtime.wait_for_job(job_id)
            if status.status == "canceled":
                return None
            if status.status != "completed":
                raise RuntimeError(status.error or "The filter job failed. See Jobs for details.")
            return read_result()

        def restore():
            self._progress_timer.stop()
            self._progress_preview = None
            self.progress_bar.hide()
            self._set_running(False)

        def done(result):
            restore()
            if result is None:
                self.summary_label.setText("Filter job cancelled.")
            else:
                on_result(result)

        def failed(exc):
            restore()
            self._on_evaluation_error(exc)

        run_async(work, done, on_error=failed, owner=self)

    def _show_preview(self, plan, preview, counts) -> None:
        self._update_summary(plan["action"], counts, plan["source_label"])
        affected = counts["nonmatched"] if plan["action"] == "enrich" else counts["matched"]
        self._displayed_preview = (plan, preview, counts) if affected else None
        self.apply_filter_button.setEnabled(bool(affected))

    def _apply_preview(self) -> None:
        if self._displayed_preview is None:
            return
        plan, preview, counts = self._displayed_preview
        action = plan["action"]
        question = {
            "enrich": f"Exclude the {counts['nonmatched']:,} molecules that failed?",
            "recover": f"Re-include the {counts['matched']:,} molecules that passed?",
            "tag": f"Save the {counts['matched']:,} passing molecules to the set?",
        }[action]
        confirm = QMessageBox.question(
            self, "Apply Molecule Filter", question, QMessageBox.Yes | QMessageBox.Cancel, QMessageBox.Cancel,
        )
        if confirm != QMessageBox.Yes:
            return
        try:
            job_id = self.runtime.molecules.submit_filter_application(
                preview, action=action, reason=_cut_reason(action, plan["criteria"]), set_name=plan["set_name"],
            )
        except Exception as exc:
            self._on_evaluation_error(exc)
            return
        self._set_running(True)
        self.summary_label.setText("Applying the approved filter preview.")
        self._track_progress(preview)
        self._wait_for_filter_job(job_id, preview.applied, lambda result: self._on_applied(plan, counts, result))

    def _on_applied(self, plan: dict[str, Any], counts: dict[str, int], result) -> None:
        self._clear_displayed_preview()
        action = plan["action"]
        if action == "tag":
            tagged, set_id = result
            message = f"Tagged {tagged:,} match(es) into set '{plan['set_name']}' (#{set_id})."
        else:
            activated, excluded = result
            message = (
                f"Re-activated {activated:,} molecule(s)." if action == "recover"
                else f"Excluded {excluded:,} molecule(s) that failed the filter."
            )
            if counts["skipped"]:
                message += f" Skipped {counts['skipped']:,}."
        self.summary_label.setText(message)
        self.refresh()

    def _load_cuts(self) -> None:
        if getattr(getattr(self.runtime, "workspace", None), "active_context", None) is None:
            return

        def show(cuts):
            self.cuts_tree.clear()
            for reason, count in cuts:
                item = QTreeWidgetItem([reason or "(no reason)", f"{count:,}"])
                item.setData(0, Qt.UserRole, reason)
                self.cuts_tree.addTopLevelItem(item)
            self.cuts_tree.resizeColumnToContents(1)
            self.undo_cut_button.setEnabled(False)

        run_async(self.runtime.molecules.cuts, show, on_error=self._on_evaluation_error, owner=self)

    def _undo_cut(self) -> None:
        items = self.cuts_tree.selectedItems()
        if not items:
            return
        reason, count = items[0].data(0, Qt.UserRole), items[0].text(1)
        confirm = QMessageBox.question(
            self, "Re-include Cut", f"Re-include the {count} molecule(s) excluded because:\n{reason or '(no reason)'}",
            QMessageBox.Yes | QMessageBox.Cancel, QMessageBox.Cancel,
        )
        if confirm != QMessageBox.Yes:
            return
        try:
            job_id = self.runtime.molecules.submit_undo_cut(reason)
        except Exception as exc:
            self._on_evaluation_error(exc)
            return
        self._set_running(True)
        self.summary_label.setText(f"Re-including {count} molecule(s).")

        def done(_):
            self.summary_label.setText(f"Re-included {count} molecule(s).")
            self._load_cuts()

        self._wait_for_filter_job(job_id, lambda: count, done)

    def refresh(self) -> None:
        if not self.preview_button.isEnabled():
            return
        self._load_cuts()
        self._populate_scope_combo()
        self._sync_scope_controls()
        self._sync_action_controls()
        self._sync_filter_stack()

def register_filter_workspace(window) -> None:
    window.register_main_view(
        FILTER_ID,
        "Molecule Filter",
        lambda: MoleculeFilterWidget(runtime=window.runtime, parent=window.central_widget),
    )


__all__ = [
    "MoleculeFilterWidget",
    "register_filter_workspace",
]
