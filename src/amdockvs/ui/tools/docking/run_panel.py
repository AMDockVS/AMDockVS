from __future__ import annotations

import html
from uuid import uuid4

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QLabel,
    QMessageBox,
    QSpinBox,
    QWidget,
)

from amdockvs.docking.engines.programs import get_docking_program
from amdockvs.ui.common.async_query import run_async
from amdockvs.ui.common.job_follower import JobFollower
from amdockvs.ui.common.naming import NAMED, about
from amdockvs.ui.common.widgets import add_run_on, gate_workflow_save, split_button
from amdockvs.core.vocab import MoleculeType
from ms_components.tool_panel import ToolPanel

def _spinbox(*, minimum: int, maximum: int, value: int) -> QSpinBox:
    widget = QSpinBox()
    widget.setRange(minimum, maximum)
    widget.setValue(value)
    return widget


from amdockvs.docking.planning import (
    DockingProtocol,
    DockingRunIdentity,
    DockingRunRequest,
    docking_signature,
)
from amdockvs.ui.view_ids import COMPLEXES_VIEW_ID
from amdockvs.ui.tools.docking.preparation_panel import _FLEX_NEEDS_RECEPTOR
from amdockvs.ui.tools.docking.protocol_editor import NO_PROGRAM_SELECTED

#: Result rows past which Preview & Run asks before launching: a large campaign keeps one pose.
LARGE_RUN_ROWS = 1_000_000


def stored_rows(pairs_by_program, protocols) -> int:
    """Result rows a table run would leave: its pairs to run times the poses each protocol keeps."""
    to_run = {str(program): int(count) for program, count in pairs_by_program}
    return sum(to_run.get(str(protocol.get("program")), 0) * int((protocol.get("config") or {}).get("num_modes") or 9)
               for protocol in protocols)


def one_pose(protocols) -> list[dict]:
    """The same protocols keeping their best pose only: not another protocol (`num_modes` is not
    part of its identity), so a later re-dock for more poses replaces these rows."""
    return [{**protocol, "config": {**dict(protocol.get("config") or {}), "num_modes": 1}} for protocol in protocols]


class RunPanel:
    """Readiness summary, validation and docking launch component."""

    def _build_preview_run_tab(self) -> QWidget:
        panel = ToolPanel(self)

        # Plain section: pyqtgraph's collapsible group box used to live here, and its setCollapsed
        # runs setVisible over EVERY child — which re-showed the busy overlay for good.
        self.req_box = panel.add_section("Run Scope")

        # No scope selector: the run covers whatever the catalog tables are scoped to.
        self.req_ligands_count = QLabel("—", self.req_box)  # prepared / total
        self.req_box.add_row("Ligands", self.req_ligands_count)
        self.req_receptors_count = QLabel("—", self.req_box)  # prepared / total
        self.req_box.add_row("Receptors", self.req_receptors_count)
        # Per program: its own pairs per task (Settings).
        self.req_tasks = QLabel("—", self.req_box)
        self.req_tasks.setToolTip(
            "Pairs each docking task carries: each program's Pairs per task, in Settings > Docking."
        )
        self.req_box.add_row("Tasks", self.req_tasks)
        self._pairs_by_program: list = []
        self.check_status_label = QLabel("Open this step to check.", self.req_box)
        self.check_status_label.setWordWrap(True)
        self.req_box.add_row(self.check_status_label)

        # The off-target funnel: what the reference keeps (cap, threshold) goes on to the others.
        self.hits_box = panel.add_section("Screening hits")
        hits_layout = self.hits_box.form
        self.hit_threshold = QDoubleSpinBox(self.hits_box)
        self.hit_threshold.setRange(-100.0, 0.0)
        self.hit_threshold.setDecimals(1)
        self.hit_threshold.setSingleStep(0.5)
        self.hit_threshold.setValue(0.0)  # no prefilter: the Top-N decides
        # Top-N only: a campaign keeps the best N per receptor, the threshold just prefilters.
        self.hit_cap = _spinbox(minimum=1, maximum=10_000, value=1000)
        self.hit_cap_label = QLabel("", self.hits_box)
        self.hit_threshold_label = QLabel("Only at or below (kcal/mol)", self.hits_box)
        hits_layout.addRow(self.hit_threshold_label, self.hit_threshold)
        hits_layout.addRow(self.hit_cap_label, self.hit_cap)
        self.offtarget_reference_combo = QComboBox(self.hits_box)
        # Size from a few characters, not the longest item: long receptor names widened the
        # panel past the studio (horizontal scrollbar). The closed box elides; the list doesn't.
        self.offtarget_reference_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.offtarget_reference_combo.setMinimumContentsLength(12)
        self.offtarget_reference_combo.addItem("None - dock the full library against every receptor", None)
        self.offtarget_reference_combo.setToolTip(
            "With a reference, dock the full library against it first, then dock only its "
            "selected ligands (Top-N, or every one at or below the threshold) against the other "
            "receptors. Available when at least two receptors are ready."
        )
        self.offtarget_reference_combo.currentIndexChanged.connect(self._sync_hit_cap_label)
        self.offtarget_reference_combo.currentIndexChanged.connect(lambda _index: self._check_requirements())
        hits_layout.addRow("Off-target docking reference", self.offtarget_reference_combo)
        self._ready_receptor_options: list[tuple[int, str]] = []
        self._sync_hit_cap_label()
        self.hits_box.setToolTip(
            "The best N poses per receptor at or below the threshold become molecules and "
            "results, written when the run ends; the rest are scored and discarded."
        )
        self.hits_box.setVisible(False)
        # Run options — program-specific settings (CPU per task, exhaustiveness…) live on
        # the Programs step, not here.
        run_box = panel.add_section("Run options")
        run_layout = run_box.form
        advanced = panel.advanced
        self.run_destination = add_run_on(advanced, self.runtime)
        # A queue only: every score comes home, the poses of the best N ligands alone (D14).
        self.queue_top_n = _spinbox(minimum=0, maximum=1_000_000, value=0)
        self.queue_top_n.setSpecialValueText("Every pose")
        self.queue_top_n.setToolTip(
            "On a cluster's queue the poses stay there while the run scores every pair; when it "
            "ends, only the poses of this many best ligands (each by its best score) travel back. "
            "Every pose is what a screening of millions cannot bring home."
        )
        advanced.add_row("Poses brought back", self.queue_top_n)
        self._advanced_form = advanced.form
        self.skip_existing_check = QCheckBox("Skip pairs already docked", run_box)
        self.skip_existing_check.setChecked(True)
        self.skip_existing_check.setToolTip(
            "Before running, drop receptor-ligand pairs that already have results for this "
            "engine (a single indexed scan). Uncheck to re-dock and replace previous results."
        )
        run_layout.addRow(self.skip_existing_check)
        self.compute_interactions_check = QCheckBox("Compute interactions", run_box)
        self.compute_interactions_check.setToolTip(
            "Find the protein-ligand interactions of every pose right after it is docked, in the "
            "same task, and store them with the results (about a second per ligand). Results "
            "lists them and draws their 2D diagram."
        )
        run_layout.addRow(self.compute_interactions_check)
        self.interactive_results_check = QCheckBox("Show results during docking", run_box)
        self.interactive_results_check.setToolTip(
            "Refresh results as local docking tasks finish and consolidate this run's files when idle."
        )
        run_layout.addRow(self.interactive_results_check)
        self._sync_queue_top_n()
        self.run_destination.currentIndexChanged.connect(lambda _index: self._sync_queue_top_n())

        self.run_bar = bar = panel.action_bar
        # Idle, the headline is the Dockings count and the detail mirrors the preparations the
        # Run waits for (managed, with their Cancel, on their own steps). While a docking runs
        # (re-attached from the monitor: submitting closes the studio), the bar follows it.
        self.docking_jobs = JobFollower(self, bar, noun="Docking")
        self.ligand_prep_jobs.finished.connect(self._on_prep_finished)
        self.receptor_prep_jobs.finished.connect(self._on_prep_finished)
        self.req_pairs_count = bar.headline  # to run / total pairs
        self.req_pairs_count.setText("Dockings not checked yet")
        self.req_pairs_count.setToolTip(
            "Ligands x receptors x selected programs. With 'Skip pairs already docked' on, pairs "
            "that already have a result for the same protocol are not run again."
        )
        self.run_button = split_button("Run Docking", bar, on_click=self._run_docking, primary=True)
        gate_workflow_save(self.run_button.menu().addAction(
            "Save to workflow…", self._add_docking_to_workflow
        ))
        # Stays while a docking runs: another one is ms_flow's to queue or run beside it, and the
        # conflict check only stops a run identical to an active one.
        bar.add_action(self.run_button, hide_while_running=False)
        self._on_run_kind_changed()
        return panel

    def _refresh_requirement_preview(self) -> None:
        if not self.isVisible():
            return
        self._dispatch_refresh()
        self._check_requirements()

    def _dispatch_refresh(self, *, force: bool = False) -> None:
        # Single-flight: coalesce while a worker is running so the threadpool never floods.
        if not self.isVisible():
            return
        # Capture ALL widget state here (GUI thread), then do every DB read in a worker so
        # entering the step / changing selection never blocks the UI on large molecule sets.
        step = self.stepper.current_index
        inputs = {
            **self._scope_inputs(),
            "step": step,
            "program": self._program(),
            "focused": self._focused_receptor_id,
            "prep_engines": self._selected_prep_engines(),
            "force_prep": bool(getattr(self, "force_prepare_ligands", None) and self.force_prepare_ligands.isChecked()),
            "programs_chosen": bool(self._selected_protocols()),
            "prep_clause": self._prep_clause_request({1: "ligand", 2: "receptor"}.get(step, "")),
        }
        sig = inputs
        if force:
            self._last_refresh_sig = None
        if self._refresh_inflight:
            # A timer or table refresh can ask for the same scope while a fresh read is running.
            # Keep that read's result unless the inputs changed or the project was updated.
            if force or sig != self._refresh_inputs:
                self._refresh_pending = True
            return
        if not force and sig == self._last_refresh_sig:
            return
        self._refresh_inflight = True
        self._refresh_inputs = sig
        self._refresh_token += 1
        token = self._refresh_token
        # The scope value is what visibly lags on huge libraries — a small inline spinner on it
        # (not a whole-panel overlay) is the right weight for a single label.
        busy_label = {1: self.ligand_bar.headline, 2: self.receptor_bar.headline}.get(step)
        run_async(
            lambda: self._compute_refresh(inputs),
            lambda data: self._on_refresh_done(data, token, sig),
            on_error=lambda _exc: self._on_refresh_done(None, token, sig),
            busy=busy_label,
            compact=True,
            owner=self,
        )

    def _on_refresh_done(self, data: dict | None, token: int, sig) -> None:
        self._refresh_inflight = False
        if data is not None and not self._refresh_pending and self.isVisible():
            self._last_refresh_sig = sig
            self._apply_refresh(data, token)
        if self._refresh_pending:
            self._refresh_pending = False
            self._dispatch_refresh()

    def _compute_refresh(self, inp: dict) -> dict:
        # Worker thread: only DB reads + pure helpers, never widget access. The Ligands and
        # Update the Ligands and Receptors badges from the current scopes on every step.
        # Preview & Run also checks the docking pairs and the prior results.
        data: dict = {"step": inp["step"], "programs_chosen": inp["programs_chosen"]}
        self._fill_ligand_data(inp, data)
        receptor_scope = self._run_receptor_scope(inp)
        self._fill_receptor_data(inp, data, receptor_scope)
        data["preview"] = self._compute_receptor_preview(inp, receptor_scope)
        if request := inp.get("prep_clause"):
            data["prep_clause"] = request, self._read_prep_clause(request)
        return data

    def _fill_ligand_data(self, inp: dict, data: dict) -> None:
        lig_scope = self._resolve_ligand_scope(
            inp["sel_lig"], run_kind=inp.get("run_kind", "docking"), molecule_kind=inp["ligand_type"],
        )
        # One summary per family of the selected programs (K is today 1).
        summaries = {
            engine: self.runtime.docking.preparation_summary(lig_scope, role_type="ligand", engine=engine)
            for engine in inp["prep_engines"]
        }
        data["ligands_total"] = (next(iter(summaries.values()))["total"] if summaries
                                 else self.runtime.molecules.count(lig_scope))
        by_engine = {engine: summary["ready"] for engine, summary in summaries.items()}
        # Force re-prepare redoes every family, so its rows show no prepared/failed count.
        force = bool(inp.get("force_prep"))
        data["ligands_prepared_by_engine"] = {} if force else by_engine
        data["ligands_failed"] = 0 if force else sum(summary["failed"] for summary in summaries.values())
        # For the step badge: a molecule is "done" when every selected family has it, and min()
        # is that count exactly when the prepared sets nest (the normal case). Programs that
        # need no preparation take the ligands as they are.
        data["ligands_prepared"] = min(by_engine.values()) if by_engine else data["ligands_total"]

    def _fill_receptor_data(self, inp: dict, data: dict, scope) -> None:
        program = get_docking_program(inp["program"])
        if program.requires_receptor_preparation:
            prep_engine = str(program.preparation_engine)
            summary = self.runtime.docking.preparation_summary(scope, role_type="receptor", engine=prep_engine)
            data.update(rec_scope_total=summary["total"], rec_scope_prepared=summary["ready"],
                        rec_scope_failed=summary["failed"], rec_prepared_by_engine={prep_engine: summary["ready"]})
        else:
            total = self.runtime.molecules.count(scope)
            data.update(rec_scope_total=total, rec_scope_prepared=total,
                        rec_scope_failed=0, rec_prepared_by_engine={})

    def _compute_receptor_preview(self, inp: dict, scope) -> dict:
        try:
            status = self.runtime.docking.check_receptors(program=inp["program"], receptor_set=scope)
        except Exception as exc:
            return {"kind": "error", "message": str(exc),
                    "flex_reason": f"The receptor status could not be read: {exc}"}
        receptor_ids = status.get("receptor_ids") or []
        if not receptor_ids:
            focused = int(inp.get("focused") or 0)
            return {"kind": "no_receptors", "flex_reason": (
                self._flex_block_reason(inp, [focused]) if focused else _FLEX_NEEDS_RECEPTOR)}
        counts = dict(status.get("counts") or {})
        rec_ready = int(counts.get("receptors_ready") or 0)
        rec_total = int(counts.get("receptors_total") or 0)
        grid_ready = int(counts.get("receptor_grids_ready") or 0)
        return {
            "kind": "receptor_only",
            "rec_ready": rec_ready,
            "rec_total": rec_total,
            "grid_ready": grid_ready,
            "flex_reason": self._flex_block_reason(inp, receptor_ids),
        }

    def _flex_block_reason(self, inp: dict, receptor_ids: list[int]) -> str:
        """Why the focused receptor can't take flexible residues; "" when it can.

        They need an active-site grid on that receptor. The grid itself — which BS, center,
        size — is displayed by the PyMOL Grid Box panel, so only the verdict is needed here.
        """
        focused_id = inp["focused"] if inp["focused"] in receptor_ids else receptor_ids[0]
        if not self._rows_for_ids_scoped(self._receptor_scope(inp["receptor_type"]), [focused_id]):
            return _FLEX_NEEDS_RECEPTOR
        program = get_docking_program(inp["program"])
        if not program.requires_binding_site:
            return f"{program.label} docks without a Grid Box, so it takes no flexible residues."
        grid = self.runtime.docking.get_grid(
            receptor_id=int(focused_id), engine=program.preparation_engine
        )
        if bool(grid) and len(grid.get("center") or []) == 3 and len(grid.get("size") or []) == 3:
            return ""
        return "This receptor has no active Grid Box yet: set one in the Grid Box panel first."

    # -- flexible residues -------------------------------------------------
    def _apply_refresh(self, data: dict, token: int) -> None:
        # GUI thread: drop stale results so the freshest dispatch wins. Only the keys the
        # current step computed are present, so apply defensively.
        if token != self._refresh_token:
            return
        if clause := data.get("prep_clause"):
            self._prep_clause = clause
            if self.stepper.current_index == 1:
                self._sync_ligand_table_filter()
            elif self.stepper.current_index == 2 and (widget := self._catalog_receptor_widget()) is not None:
                self._push_receptor_scope(widget)
        self.step_programs.set_done(bool(data.get("programs_chosen")))
        self._sync_programs_summary()
        self.prepare_ligands_button.setEnabled(True)
        if "ligands_prepared" in data:
            ligand_failed = int(data.get("ligands_failed") or 0)
            # Scope = which ligands (one, shared). "N prepared" counts the ligands ready for
            # EVERY selected family (the step's check mark); the family rows give each count.
            headline = f"{data['ligands_total']} ligand(s) in scope"
            detail = f"{data['ligands_prepared']} prepared" + (f" · {ligand_failed} failed" if ligand_failed else "")
            # Checked only when ALL in scope are prepared.
            done = data["ligands_total"] > 0 and data["ligands_prepared"] >= data["ligands_total"]
            self._set_scope_summary(self.ligand_bar, headline, detail)
            self._set_prep_family_counts(
                data.get("ligands_prepared_by_engine") or {}, int(data["ligands_total"])
            )
            self.step_ligands.set_done(done)
        if "rec_scope_total" not in data:
            return
        receptor_failed = int(data.get("rec_scope_failed") or 0)
        failed_text = f" · {receptor_failed} failed" if receptor_failed else ""
        scope_text = f"{data['rec_scope_total']} receptor(s) in scope"
        prep_text = f"{data['rec_scope_prepared']} prepared{failed_text}"
        self._set_scope_summary(self.receptor_bar, scope_text, prep_text)
        self._set_prep_family_counts(data["rec_prepared_by_engine"], int(data["rec_scope_total"]), role="receptor")

        p = data["preview"]
        if p["kind"] == "no_receptors":
            self._set_flex_available(p["flex_reason"])
            self._sync_flex_for_focus(not p["flex_reason"])
            self.step_receptors.set_done(False)
            return
        if p["kind"] == "error":
            self._set_flex_available(p["flex_reason"])
            return
        rec_ready, rec_total, grid_ready = p["rec_ready"], p["rec_total"], p["grid_ready"]
        failed_text = f" / failed {receptor_failed}" if receptor_failed else ""

        # Grid coverage rides on the scope line — the only Active Site number the PyMOL Grid
        # Box panel doesn't already show.
        self._set_scope_summary(
            self.receptor_bar,
            scope_text,
            f"{prep_text} · {grid_ready} with grid"
            + (f" · {max(0, rec_total - grid_ready)} missing" if grid_ready < rec_total else ""),
        )
        # A receptor is ready when it's both prepared AND has a grid; mark on the weakest link.
        self._mark_step(self.step_receptors, min(rec_ready, grid_ready), rec_total)
        # Flexible residues need an active site on the focused receptor.
        self._set_flex_available(p["flex_reason"])
        self._sync_flex_for_focus(not p["flex_reason"])

    @staticmethod
    def _mark_step(step, prepared: int, total: int) -> None:
        # Done or not: a step is never painted as failed or partial; its counts say how far it got.
        step.set_done(total > 0 and prepared >= total)

    @staticmethod
    def _set_scope_summary(bar, headline: str, detail: str = "") -> None:
        # A running preparation owns the bar; its outcome stays until the next refresh after it.
        if not bar.is_running:
            bar.set_summary(headline, detail)

    @staticmethod
    def _short(value: object) -> str:
        if isinstance(value, dict):
            return ", ".join(f"{k}={RunPanel._short(v)}" for k, v in value.items()) or "—"
        if isinstance(value, (list, tuple)):
            return f"{len(value)} item(s)"
        text = str(value)
        # Job ids are long hex; show a recognizable prefix only.
        return text[:8] + "…" if len(text) > 12 else text

    def _append_status(self, title: str, payload) -> None:
        # The status strip is currently disabled; keep this a safe no-op if it's absent.
        label = getattr(self, "status_label", None)
        if label is None:
            return
        body = payload if isinstance(payload, str) else self._short(payload)
        label.setText(f"{title} - {body}")

    def _requirement_inputs(self) -> dict:
        # Capture the run scope (not the per-step mode) so the check matches the run and never
        # collapses to an empty "selected" scope after preparation cleared the table selection.
        return {
            **self._scope_inputs(),
            "program": self._program(),
            # For the pair count: one docking per (ligand, receptor, protocol).
            "protocols": [(str(p.get("program") or ""), str(p.get("hash") or "")) for p in self._selected_protocols()],
            "skip_existing": bool(self.skip_existing_check.isChecked()),
            "offtarget_reference_id": (
                int(self.offtarget_reference_combo.currentData())
                if self.offtarget_reference_combo.currentData() is not None
                else None
            ),
        }

    def _compute_redocking_requirement_counts(self, inp: dict) -> dict:
        ligand_ids = self._redocking_ligand_ids(inp)
        receptor_ids = ()
        if not inp["sel_lig"] and inp["sel_rec"]:
            receptor_ids = list(self.runtime.molecules.stream_ids(self._run_receptor_scope(inp))) or [0]
        return self.readiness_service.evaluate_redocking(
            program=inp["program"],
            ligand_ids=ligand_ids,
            receptor_ids=receptor_ids,
            ligand_type=inp.get("ligand_type") or MoleculeType.SMALL_MOLECULE,
            receptor_type=inp.get("receptor_type") or MoleculeType.PROTEIN,
        ).as_mapping()

    def _compute_requirement_counts(self, inp: dict) -> dict:
        if inp.get("run_kind") == "redocking":
            return self._compute_redocking_requirement_counts(inp)
        ligand_scope = self._resolve_ligand_scope(inp["sel_lig"], run_kind=inp["run_kind"],
                                                  molecule_kind=inp["ligand_type"])
        receptor_scope = self._run_receptor_scope(inp)
        protocols = tuple(
            DockingProtocol(program=str(program), label=str(program), hash=str(hash_value))
            for program, hash_value in (inp.get("protocols") or ())
        )
        result = self.readiness_service.evaluate(
            ligand_scope=ligand_scope,
            receptor_scope=receptor_scope,
            protocols=protocols,
            program=inp["program"],
            skip_existing=bool(inp.get("skip_existing")),
        ).as_mapping()
        result["ready_receptors"] = self._receptor_names(result.get("ready_receptor_ids") or ())
        result["offtarget_reference_id"] = inp.get("offtarget_reference_id")
        return result

    def _receptor_names(self, receptor_ids) -> list[tuple[int, str]]:
        getter = getattr(self.runtime.molecules, "get", None)
        names = []
        for receptor_id in receptor_ids:
            receptor = getter(int(receptor_id)) if callable(getter) else None
            names.append((int(receptor_id), "" if receptor is None else str(receptor.name)))
        return names

    def _check_requirements(self, *, force: bool = False) -> None:
        # Automatic + off-thread. Triggered on entering the step, whenever a run-scope combo
        # changes, and by the live poll. No busy overlay: the status line below says "Checking…",
        # and the counts on screen stay valid while the new ones are computed.
        if self.stepper.current_index != 3:
            return
        self._sync_prep_note()  # the live poll ticks while jobs run: the note climbs with it
        inputs = self._requirement_inputs()
        if self._check_inflight:
            if force or inputs != self._checking_inputs:
                self._check_pending = True
            return
        self._check_inflight = True
        self._checking_inputs = inputs
        self.check_status_label.setText("Checking…")
        run_async(
            # The selection rides with the counts, so the status line reads only its result.
            lambda: {**self._compute_requirement_counts(inputs), "no_program": not inputs["protocols"]},
            self._apply_check,
            on_error=lambda exc: self._apply_check({"error": str(exc)}),
            owner=self,
        )

    def _apply_check(self, result: dict) -> None:
        self._check_inflight = False
        if getattr(self, "_check_pending", False):
            self._check_pending = False
            self._check_requirements()
            return
        if getattr(self, "stepper", None) is not None and self.stepper.current_index != 3:
            return
        if "error" in result:  # only a genuine exception blanks everything
            for counter in (self.req_ligands_count, self.req_receptors_count):
                counter.setText("—")
            self.step_run.set_done(False)
            self.check_status_label.setText(result["error"])
            return
        lig, rec = result["ligands"], result["receptors"]
        # Pairs per program; redocking runs one complex each.
        self._pairs_by_program = list(dict(result.get("pairs") or {}).get("by_program") or ())
        self._show_tasks()
        if result.get("mode") != "redocking":
            self._set_offtarget_receptors([
                (int(receptor_id), str(name))
                for receptor_id, name in (result.get("ready_receptors") or ())
            ])
        self._set_run_mode(docking=result.get("mode") != "redocking")
        if result.get("mode") == "redocking":
            self.req_ligands_count.setText(f"{lig['ready']} / {lig['total']}")
            self.req_receptors_count.setText(f"{rec['ready']} / {rec['total']}")
            # Redocking runs the original pairs, so the pair count is the ready-complex count.
            pairs = len(result.get("ready_complex_ids") or ())
            self._pairs_text(f"{pairs} original pair(s)")
            self.step_run.set_done(result["ready"])
            notes = ["no program is selected on the Programs step"] if result.get("no_program") else []
            if int(result.get("total_complexes") or 0) == 0:
                notes.append("no reference/redocking complexes are available")
            if int(lig.get("ready") or 0) < int(lig.get("total") or 0):
                notes.append("some reference ligands are not prepared")
            if int(rec.get("ready") or 0) < int(rec.get("total") or 0):
                notes.append("some original pairs are missing a prepared receptor or binding-site grid")
            failures = []
            if int(lig.get("failed") or 0):
                failures.append(f"{int(lig['failed'])} ligand preparation failed")
            if int(rec.get("failed") or 0):
                failures.append(f"{int(rec['failed'])} receptor preparation failed")
            if failures:
                notes.append("; ".join(failures))
            self.check_status_label.setText(
                f"Ready to redock {pairs} original pair(s)."
                if result["ready"] and not notes
                else "; ".join(notes) + "."
            )
            return
        self.req_ligands_count.setText(f"{lig['ready']} / {lig['total']} prepared")
        self.req_receptors_count.setText(f"{rec['ready']} / {rec['total']} prepared")
        pairs = dict(result.get("pairs") or {})
        total_pairs = int(pairs.get("total") or 0)
        receptors = max(0, int(rec.get("ready") or 0))
        if not total_pairs:
            self._pairs_text("No dockings in scope")
        elif result.get("offtarget_reference_id") is not None and receptors > 1:
            ligands = int(lig.get("ready") or 0)
            self._pairs_text(
                f"{ligands} reference + up to {min(int(self.hit_cap.value()), ligands) * (receptors - 1)} "
                f"off-target docking(s)"
            )
        else:
            done = int(pairs.get("already") or 0)
            text = f"{int(pairs.get('to_run') or 0)} of {total_pairs} docking(s) to run"
            self._pairs_text(f"{text} ({done} already docked)" if done else text)
        self.step_run.set_done(result["ready"])
        notes = ["no program is selected on the Programs step"] if result.get("no_program") else []
        failures = []
        if int(lig.get("failed") or 0):
            failures.append(f"{int(lig['failed'])} ligand preparation failed")
        if int(rec.get("failed") or 0):
            failures.append(f"{int(rec['failed'])} receptor preparation failed")
        if failures:
            notes.append("; ".join(failures))
        if int(rec.get("no_site") or 0):  # prepared or not, they are not docked: said, not dropped
            # Named, not just counted: the one left out can be the target itself.
            left_out = [name for _id, name in self._receptor_names((rec.get("no_site_ids") or ())[:NAMED])]
            notes.append(about(int(rec["no_site"]), left_out, "receptor",
                               "has no binding site and will be left out", end=""))
        if notes:
            self.check_status_label.setText("; ".join(notes) + ".")
        else:
            missing = [side for side, n in (("ligands", lig.get("ready")), ("receptors", rec.get("ready")))
                       if not int(n or 0)]
            self.check_status_label.setText(
                "Ready to run." if result["ready"]
                else f"No {' or '.join(missing)} prepared yet." if missing
                else "Nothing to dock yet."
            )

    def _run_docking(self) -> None:
        # Capture widget state here. Readiness, duplicate checks and submission run off-thread.
        inp, params = self._docking_params()
        if not params["protocols"]:
            self._warn("Run Docking", NO_PROGRAM_SELECTED)
            return
        if params["wait_for_preparation"]:
            # Sent now so the monitor shows it: the job waits for the preparations and its feed
            # resolves prepared receptors (and their boxes) when it starts, so there is nothing
            # to check here yet.
            self._run_docking_checked(inp, params, {"no_box": 0})
            return
        try:
            programs = [protocol["program"] for protocol in params["protocols"]]
            needs_box = self._needs_search_box(programs)
        except Exception as exc:
            self._error("Run Docking", exc)
            return
        if not needs_box:
            self._run_docking_checked(inp, params, {"no_box": 0})
            return
        self.run_button.setEnabled(False)

        def checked(gaps: dict) -> None:
            self.run_button.setEnabled(True)
            self._run_docking_checked(inp, params, gaps)

        def failed(exc: Exception) -> None:
            self.run_button.setEnabled(True)
            self._error("Run Docking", exc)

        run_async(lambda: self._receptor_gaps(self._run_receptor_scope(inp), needs_3d=False, needs_box=True),
                  checked, on_error=failed, owner=self)

    def _run_docking_checked(self, inp: dict, params: dict, gaps: dict) -> None:
        if not self._confirm_receptor_search_boxes(gaps, title="Run Docking"):
            return
        if not self._large_run_confirmed(inp, params):
            return
        signature = self._docking_signature(inp, params)
        self.run_button.setEnabled(False)
        # No busy overlay here: the disabled Run button already says "working", and dimming the
        # scope counts implies THEY are being recomputed, which they aren't.
        run_async(
            lambda: self._check_docking_conflict(signature, [p["program"] for p in params["protocols"]]),
            lambda conflict: self._after_conflict_check(conflict, inp, params, signature),
            on_error=lambda exc: self._on_docking_error(exc, inp=inp, params=params, signature=signature),
            owner=self,  # a panel destroyed meanwhile (the app closing) is told nothing
        )

    def _large_run_confirmed(self, inp: dict, params: dict) -> bool:
        """Warn, never block: a run past `LARGE_RUN_ROWS` result rows is offered its best pose only."""
        if params["run_kind"] != "docking":
            return True
        rows = stored_rows(self._pairs_by_program, params["protocols"])
        if rows <= LARGE_RUN_ROWS or all(int((p.get("config") or {}).get("num_modes") or 9) == 1
                                         for p in params["protocols"]):
            return True
        box = QMessageBox(QMessageBox.Icon.Question, "Run Docking",
                          f"This run would store {rows:,} poses. A large campaign needs one pose per "
                          "docking; more poses of the hits are a re-dock of the same protocol later.", parent=self)
        best = box.addButton("Keep 1 pose", QMessageBox.ButtonRole.AcceptRole)
        box.addButton("Keep all poses", QMessageBox.ButtonRole.YesRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        if box.clickedButton() is best:
            params["protocols"] = one_pose(params["protocols"])
        return box.buttonRole(box.clickedButton()) != QMessageBox.ButtonRole.RejectRole

    def _preparing(self) -> list:
        """The Ligands/Receptors bars still following a preparation launched here."""
        return [bar for follower, bar in ((self.ligand_prep_jobs, self.ligand_bar),
                                          (self.receptor_prep_jobs, self.receptor_bar)) if follower.job_ids]

    def _show_tasks(self) -> None:
        """Pairs per task and tasks of each program, for the pairs it has to run."""
        lines = []
        for program, to_run in self._pairs_by_program:
            spec = self.runtime.docking.get_program_spec(program)
            per_task = self.runtime.docking.pairs_per_task(spec)
            if start := self.runtime.docking.autobatch(spec):  # the executor sizes them as they run
                lines.append(f"{spec.label}: from {start * per_task} pair(s)/task, sized as it runs")
                continue
            lines.append(f"{spec.label}: {per_task} pair(s)/task · {-(-int(to_run) // per_task):,} task(s)")
        self.req_tasks.setText("\n".join(lines) or "—")

    def _pairs_text(self, text: str) -> None:
        if not self.run_bar.is_running:  # the running docking owns the headline
            self.req_pairs_count.setText(text)

    def attach_active_jobs(self, jobs) -> int | None:
        """Follow unfinished jobs no bar follows yet (launched before the studio was reopened,
        or from elsewhere). Returns the step of the furthest one attached, if any."""
        followers = ((3, self.docking_jobs, ("docking", "_dock_")),
                     (2, self.receptor_prep_jobs, ("prepare_receptor",)),
                     (1, self.ligand_prep_jobs, ("prepare_ligand",)))
        attached = None
        for step, follower, keys in followers:
            active = [job for job in jobs if not job.is_terminal
                      and any(key in str(job.name).lower() for key in keys)]
            if follower.job_ids or not active:
                continue
            follower.follow([(follower.noun, job.job_id) for job in active])
            for job in active:
                follower.on_upserted(job.job_id, job)
            attached = max(attached or 0, step)
        return attached

    def _sync_prep_note(self) -> None:
        if self.run_bar.is_running:
            return
        # Read-only mirror of the preparation bars: what a Run sent now would wait for.
        note = " · ".join(bar.headline.text() for bar in self._preparing())
        self.run_bar.detail.setText(html.escape(f"{note} · a docking sent now waits for it") if note else "")

    def _on_prep_finished(self, status: str) -> None:
        self._sync_prep_note()

    def _docking_params(self) -> tuple[dict, dict]:
        inp = self._requirement_inputs()
        protocols = self._selected_protocols()
        params = {
            "run_kind": inp["run_kind"],
            "protocols": protocols,
            "hit_threshold": float(self.hit_threshold.value()),
            "hit_cap": int(self.hit_cap.value()),
            "queue_top_n": int(self.queue_top_n.value()),
            "offtarget_reference_id": (
                int(self.offtarget_reference_combo.currentData())
                if self.offtarget_reference_combo.currentData() is not None
                else None
            ),
            "executor_name": self.run_destination.executor_name(),
            "skip_existing": bool(self.skip_existing_check.isChecked()),
            "compute_interactions": bool(self.compute_interactions_check.isChecked()),
            "interactive_results": (inp["run_kind"] == "docking" and self.interactive_results_check.isEnabled()
                                    and self.interactive_results_check.isChecked()),
            "run_id": uuid4().hex,
            # Read here, in the GUI thread: the submit itself runs off-thread.
            "wait_for_preparation": bool(self._preparing()),
        }
        return inp, params

    def workflow_step_payload(self) -> dict | None:
        """The pieces a workflow step needs from this panel's current settings (kind/name/category/
        submit), or None if the config is invalid (a warning is shown). Shared by the panel's own
        "Save to workflow" button and the workflow editor's config dialog (fresh panel instance)."""
        inp, params = self._docking_params()
        if not params["protocols"]:
            self._warn("Workflow", NO_PROGRAM_SELECTED)
            return None
        workflow_kind = "redocking" if params.get("run_kind") == "redocking" else "docking"
        protocol_names = [str(protocol.get("label") or protocol.get("program") or "") for protocol in
                          params.get("protocols", [])]
        if params.get("run_kind") == "redocking":
            protocol_summary = protocol_names[0] if len(protocol_names) == 1 else f"{len(protocol_names)} protocols"
        else:
            protocol_summary = protocol_names[0] if len(protocol_names) == 1 else f"{len(protocol_names)} software jobs"
        return {
            "kind": workflow_kind,
            "category": "docking",
            "name": f"{'Redocking' if workflow_kind == 'redocking' else 'Docking'} ({protocol_summary})",
            "submit": lambda _rt, i=inp, p=params: self._workflow_submit_docking(i, p),
        }

    def _add_docking_to_workflow(self) -> None:
        from amdockvs.ui.tools.workflow_panel import save_to_workflow

        payload = self.workflow_step_payload()
        if payload is None:
            return
        # Upsert by kind: re-saving with new settings updates the pending docking step in place
        # instead of stacking duplicates (configure here, save to workflow).
        save_to_workflow(
            self.window(),
            kind=payload["kind"], name=payload["name"], category=payload["category"], submit=payload["submit"],
        )

    def _workflow_submit_docking(self, inp: dict, params: dict) -> list[str]:
        # Runs in the workflow's materialize worker (off-GUI). _submit_docking is DB/runtime-only.
        runtime_params = dict(params)
        runtime_params["run_id"] = uuid4().hex
        # In a deferred workflow the docking step is materialized while its preparation steps are
        # still queued, so readiness cannot be required here either (same as prepare_ligands).
        runtime_params["wait_for_preparation"] = True
        result = self._submit_docking(inp, runtime_params)
        if "warning" in result:
            raise RuntimeError(result["warning"])
        job_ids = list(result["job_ids"].values())
        if result.get("interaction_job_id"):
            job_ids.append(str(result["interaction_job_id"]))
        return job_ids

    @staticmethod
    def _docking_signature(inp: dict, params: dict) -> str:
        request = DockingRunRequest(
            run_kind=str(params.get("run_kind") or "docking"),
            ligand_scope=None,
            receptor_scope=None,
            protocols=tuple(
                DockingProtocol.from_mapping(value)
                for value in (params.get("protocols") or ())
            ),
            skip_existing=bool(params.get("skip_existing", True)),
        )
        identity = DockingRunIdentity(
            receptor_type=str(inp.get("receptor_type") or MoleculeType.PROTEIN),
            ligand_type=str(inp.get("ligand_type") or MoleculeType.SMALL_MOLECULE),
            # "selected" vs "all" is now just "is the table scoped?" — docking_signature only
            # keeps the ids in the selected case.
            ligand_mode="selected" if inp.get("sel_lig") else "all",
            ligand_ids=(),
            receptor_mode="selected" if inp.get("sel_rec") else "all",
            receptor_ids=(),
        )
        return (
            f"{docking_signature(request, identity)}:offtarget="
            f"{params.get('offtarget_reference_id') or 'none'}:{inp.get('sel_lig')!r}:{inp.get('sel_rec')!r}"
        )

    def _check_docking_conflict(self, signature: str, programs: list[str]) -> tuple[str, str]:
        return self.readiness_service.conflict(signature, self._docking_job_sigs, programs,
                                               self._docking_job_programs)

    def _after_conflict_check(self, conflict: tuple[str, str], inp: dict, params: dict, signature: str) -> None:
        level, message = conflict
        if level == "error":
            self.run_button.setEnabled(True)
            self._warn("Run Docking", message)
            return
        if level == "warning":
            answer = QMessageBox.question(
                self, "Run Docking", f"{message}\n\nLaunch a new docking job anyway?"
            )
            if answer != QMessageBox.StandardButton.Yes:
                self.run_button.setEnabled(True)
                return
        # Keep the status visible while readiness checks and submission run off-thread.
        self.check_status_label.setText("Submitting docking job…")
        self.docking_submission_started.emit()
        run_async(
            lambda: self._submit_docking(inp, params),
            lambda result: self._on_docking_submitted(result, signature),
            on_error=lambda exc: self._on_docking_error(exc, inp=inp, params=params, signature=signature),
            owner=self,  # a panel destroyed meanwhile (the app closing) is told nothing
        )

    def _sync_queue_top_n(self) -> None:
        """"Poses brought back" means something on a cluster's queue only."""
        resources = getattr(self.run_destination, "resources", None)
        self._advanced_form.setRowVisible(self.queue_top_n, bool(resources is not None and resources.queue()))
        self._sync_interactive_results()

    def _sync_interactive_results(self) -> None:
        check = getattr(self, "interactive_results_check", None)
        if check is None:
            return
        support = getattr(self.runtime.docking, "supports_interactive_results", None)
        try:
            enabled = bool(support and support(self.run_destination.executor_name()))
        except (ValueError, RuntimeError):
            enabled = False
        check.setEnabled(enabled and self._run_kind() == "docking")

    def _sync_hit_cap_label(self) -> None:
        reference_id = self.offtarget_reference_combo.currentData()
        # A run keeps everything it docks: the selection only filters the off-target funnel.
        selecting = reference_id is not None
        for widget in (self.hit_cap, self.hit_cap_label, self.hit_threshold, self.hit_threshold_label):
            widget.setEnabled(selecting)
        self.hit_cap_label.setText("Reference Top-N")
        self.hit_cap.setToolTip(
            "How many hits the run keeps per receptor; with an off-target reference, this is "
            "the reference Top-N propagated to every secondary receptor."
        )
        self.offtarget_reference_combo.setEnabled(len(self._ready_receptor_options) > 1)

    def _set_offtarget_receptors(self, receptors: list[tuple[int, str]]) -> None:
        """Refresh the small selector without losing the user's still-valid choice."""
        current = self.offtarget_reference_combo.currentData()
        self._ready_receptor_options = list(receptors)
        self.offtarget_reference_combo.blockSignals(True)
        self.offtarget_reference_combo.clear()
        self.offtarget_reference_combo.addItem(
            "None - dock the full library against every receptor", None
        )
        for receptor_id, name in receptors:
            self.offtarget_reference_combo.addItem(
                f"{name} (ID {receptor_id})" if name else f"Receptor {receptor_id}",
                receptor_id,
            )
        index = self.offtarget_reference_combo.findData(current)
        self.offtarget_reference_combo.setCurrentIndex(max(0, index))
        self.offtarget_reference_combo.blockSignals(False)
        self._sync_hit_cap_label()

    def _set_run_mode(self, *, docking: bool = True) -> None:
        # A run keeps everything it docks, so the selection only applies through the off-target
        # funnel, and only once there is a second receptor to funnel into.
        self.hits_box.setVisible(docking and len(self._ready_receptor_options) > 1)
        if not docking and self.offtarget_reference_combo.currentIndex() != 0:
            self.offtarget_reference_combo.setCurrentIndex(0)
        self._sync_hit_cap_label()

    def _submit_docking(self, inp: dict, params: dict) -> dict:
        # Worker thread: services perform DB/runtime work; no widget access occurs here.
        counts = self._compute_requirement_counts(inp)
        protocols = tuple(
            DockingProtocol.from_mapping(value)
            for value in (params.get("protocols") or ())
        )
        if not protocols:
            return {"warning": NO_PROGRAM_SELECTED}
        waiting = bool(params.get("wait_for_preparation"))
        ready_receptor_ids = tuple(
            int(value) for value in (counts.get("ready_receptor_ids") or ()) if int(value) > 0
        )
        receptor_ids = ready_receptor_ids
        complex_ids = tuple(
            int(value) for value in (counts.get("ready_complex_ids") or ()) if int(value) > 0
        )
        if params.get("run_kind") == "redocking":
            ligand_scope = receptor_scope = None
            if not complex_ids:
                return {"warning": "No prepared original receptor-ligand pairs are ready for redocking."}
        else:
            ligand_scope = self._resolve_ligand_scope(inp["sel_lig"], run_kind=inp["run_kind"],
                                                      molecule_kind=inp["ligand_type"])
            # The selection, not what is prepared right now: the feed keeps the prepared ones
            # (with a grid) when the job starts, which is what lets a run sent during the
            # preparation dock everything it prepares.
            receptor_scope = self._resolve_receptor_scope(inp["sel_rec"], molecule_kind=inp["receptor_type"])
            receptor_ids = tuple(int(value) for value in self.runtime.molecules.stream_ids(receptor_scope))
            if not receptor_ids:
                return {"warning": "No receptors in scope - nothing to dock."}
            ligands_ready = int(counts["ligands"]["ready"])
            if not waiting and (ligands_ready == 0 or not ready_receptor_ids):
                missing = []
                if ligands_ready == 0:
                    missing.append("prepared ligands")
                if not ready_receptor_ids:
                    missing.append("prepared receptors (with a grid)")
                return {"warning": f"No {' or '.join(missing)} in scope - nothing to dock."}
        reference_id = params.get("offtarget_reference_id") if params.get("run_kind") != "redocking" else None
        if reference_id is not None and int(reference_id) not in receptor_ids:
            return {"warning": "The selected off-target reference receptor is no longer in scope."}
        request = DockingRunRequest(
            run_kind=str(params.get("run_kind") or "docking"),
            ligand_scope=ligand_scope,
            receptor_scope=receptor_scope,
            protocols=protocols,
            skip_existing=bool(params.get("skip_existing", True)),
            executor_name=str(params["executor_name"]),
            run_id=str(params["run_id"]),
            compute_interactions=bool(params.get("compute_interactions")),
            complex_ids=complex_ids,
            offtarget_reference_id=None if reference_id is None else int(reference_id),
            # Ranked sends 0 (bound at all) and N, by-threshold the cutoff and the ceiling.
            offtarget_top_n=int(params.get("hit_cap") or 0),
            offtarget_max_score=float(params["hit_threshold"]),
            replace_existing=bool(params.get("replace_existing")),
            queue_top_n=int(params.get("queue_top_n") or 0),
            interactive_results=bool(params.get("interactive_results")),
            wait_for_preparation=waiting,
        )
        try:
            submission = self.submission_service.submit(
                request,
                receptor_ids=receptor_ids,
            )
        except ValueError as exc:
            return {"warning": str(exc)}
        return {
            "job_ids": dict(submission.job_ids),
            "interaction_job_id": submission.interaction_job_id,
            "receptor_ids": list(submission.receptor_ids),
            "complex_ids": list(submission.complex_ids),
            "params": params,
        }

    def _on_docking_submitted(self, result: dict, signature: str) -> None:
        self.run_button.setEnabled(True)
        if "warning" in result:
            self._warn("Run Docking", result["warning"])
            return
        self.docking_submitted.emit(list(result["job_ids"].values()))
        # Remember each launched job's signature so a later launch can detect a duplicate.
        params = result["params"]
        programs = frozenset(p["program"] for p in params.get("protocols") or ())
        for job_id in result["job_ids"].values():
            self._docking_job_sigs[str(job_id)] = signature
            self._docking_job_programs[str(job_id)] = programs
        self._append_status(
            "Docking Submitted",
            {
                "job_ids": result["job_ids"],
                "interaction_job_id": result.get("interaction_job_id") or "",
                "receptor_ids": result["receptor_ids"],
                "complex_ids": result.get("complex_ids") or [],
                "run_kind": params.get("run_kind") or "docking",
                "executor": params["executor_name"],
                "protocols": len(params.get("protocols") or []),
            },
        )
        # The run is launched: the studio has nothing left to configure, so it gets out of the
        # way and leaves the screen to the results it is feeding. Closing the tools dock is what
        # retires the tool (see ToolCoordinator.on_tools_dock_visibility); the studio stays
        # built, so reopening it lands back on this step with the run still attached.
        window = self.window()
        opener = getattr(window, "open_or_focus_view", None)
        if callable(opener):
            show_run = getattr(opener(COMPLEXES_VIEW_ID), "show_run", None)
            if callable(show_run):  # a redocking is read in its own pivot: go there, not to the hits
                show_run(params.get("run_kind") or "docking")
        manager = getattr(window, "dock_manager", None)
        if manager is not None:
            manager.toggle("tools", False)

    def _on_docking_error(self, exc: Exception, *, inp=None, params=None, signature="") -> None:
        from amdockvs.docking.rerun import DockingProtocolConflictError

        self.run_button.setEnabled(True)
        if isinstance(exc, DockingProtocolConflictError) and inp is not None and params is not None:
            dialog = QMessageBox(self)
            dialog.setWindowTitle("Docking configuration changed")
            dialog.setIcon(QMessageBox.Icon.Warning)
            dialog.setText("Replace this program's previous docking results?")
            dialog.setInformativeText(
                "All previous docking results for this program in the project will be deleted, "
                "including poses and derived analyses. Docking will start over with the new configuration.\n\n"
                "Redocking results will be preserved. If the new run fails or is canceled, "
                "the deleted results will not be restored."
            )
            dialog.setDetailedText(str(exc))
            replace = dialog.addButton("Replace docking results", QMessageBox.ButtonRole.DestructiveRole)
            dialog.setDefaultButton(dialog.addButton(QMessageBox.StandardButton.Cancel))
            dialog.exec()
            if dialog.clickedButton() == replace:
                self._after_conflict_check(("", ""), inp, {**params, "replace_existing": True}, signature)
        elif isinstance(exc, ValueError):
            self._warn("Run Docking", str(exc))
        else:
            self._error("Run Docking", exc)
