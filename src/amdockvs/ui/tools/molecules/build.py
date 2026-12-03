from __future__ import annotations

import importlib.util
import os
import shutil
from pathlib import Path
from shiboken6 import isValid

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSizePolicy,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)
from amdockvs.chemistry.protonation import gpu_check_failed
from amdockvs.core.user_env import is_remembered, remember_env_var, shell_profile
from amdockvs.core.payloads import molecule_payload_id
from amdockvs.ui.common.async_query import run_async
from amdockvs.ui.common.failures import recover_with, show_failures
from amdockvs.ui.common.job_follower import JobFollower
from amdockvs.ui.common.widgets import LigandSources, add_run_on, gate_workflow_save, set_widget_value
from amdockvs.project.submitted import project_root, restoring, submitted_jobs
from amdockvs.core.vocab import MoleculeType
from ms_components.ms_table import FilterOperator, FilterSpec
from ms_components.tool_panel import ToolPanel, format_count, hint_label
from amdockvs.ui.view_ids import BUILD_ID, MOLECULES_VIEW_ID, SHARDS_VIEW_ID

ESM_TOKEN_ENV = "ESM_API_KEY"  # same name as chemistry.tools.esmfold; the UI only sets it


def _spinbox(*, minimum: int, maximum: int, value: int) -> QSpinBox:
    widget = QSpinBox()
    widget.setRange(minimum, maximum)
    widget.setValue(value)
    return widget


def _double_spinbox(
    *,
    minimum: float,
    maximum: float,
    value: float,
    step: float = 0.1,
    decimals: int = 3,
) -> QDoubleSpinBox:
    widget = QDoubleSpinBox()
    widget.setRange(minimum, maximum)
    widget.setDecimals(decimals)
    widget.setSingleStep(step)
    widget.setValue(value)
    return widget


def _checkbox(text: str, *, checked: bool = False) -> QCheckBox:
    widget = QCheckBox(text)
    widget.setChecked(bool(checked))
    return widget


def _module_available(name: str) -> bool:
    spec = importlib.util.find_spec(str(name))
    return spec is not None and (spec.origin in (None, "built-in", "frozen") or Path(spec.origin).is_file())


def _executable_available(name: str) -> bool:
    return shutil.which(str(name)) is not None


_UNBOUNDED = 16777215  # QWIDGETSIZE_MAX: a widget's height with no maximum


class _WrappingHint(QLabel):
    """`hint_label`'s look, always as tall as its wrapped lines.

    A plain wrapping label in this form is laid out at one height and counted at another when the
    section works out how tall it must be; the difference comes off the bottom of the section, so
    the last row lost its last line -- pKasso's status, two lines once it says what the GPU can do,
    showed a line and a half. This one says how tall it is at the width it has, every time its text
    or its width changes, and the form's count and its layout agree.
    """

    def __init__(self, text: str, parent: QWidget | None = None) -> None:
        super().__init__(text, parent)
        look = hint_label("", None)  # hint_label's look, whatever it becomes
        self.setFont(look.font())
        self.setForegroundRole(look.foregroundRole())
        self.setWordWrap(True)
        look.deleteLater()

    def setText(self, text: str) -> None:  # noqa: N802 - Qt's name
        super().setText(text)
        self._fit()

    def resizeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().resizeEvent(event)
        self._fit()

    def _fit(self) -> None:
        # Exactly its lines, not at least: the form also gives such a row more than it needs
        # (21 px for a 12 px line) while counting less, and only a fixed height makes both agree.
        # Asked with its own height unbounded: QLabel never answers less than its minimum height,
        # so a height fixed once at a narrow width -- 100 px, a widget's width before its first
        # layout, as tools are built hidden under the splash -- would be its answer at any width
        # after, and a one-line note stood six lines tall.
        self.setMinimumHeight(0)
        self.setMaximumHeight(_UNBOUNDED)
        needed = self.heightForWidth(self.width())
        if needed > 0:
            self.setFixedHeight(needed)


class MoleculeBuildWidget(QWidget):
    # This tool's scope key on the Molecules table it borrows (BoundTableWidget.push_scope).
    _SCOPE_KEY = "build"

    def __init__(self, *, runtime, parent=None):
        super().__init__(parent)
        self.runtime = runtime
        self._opened_views: set[str] = set()  # tabs opened by this tool; closed when it hides
        self._ready = False
        self._library_sharded = False
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

        outer = QVBoxLayout(self)
        outer.setSpacing(8)

        self.tabs = QTabWidget(self)
        outer.addWidget(self.tabs, 1)

        self.small_molecules_tab = ToolPanel(self.tabs)
        self.proteins_tab = ToolPanel(self.tabs)
        self.tabs.addTab(self.small_molecules_tab, "Small molecules")
        self.tabs.addTab(self.proteins_tab, "Proteins")

        self.batch_size_ligands = _spinbox(minimum=1, maximum=4096, value=128)
        self.batch_size_receptors = _spinbox(minimum=1, maximum=256, value=8)
        small = self.small_molecules_tab
        # Only a sharded project has two places small molecules live; elsewhere the section stays hidden.
        self.ligand_source_section = small.add_section("Ligands from")
        self.ligand_sources = LigandSources(self.ligand_source_section.body)
        self.ligand_sources.changed.connect(self._on_ligand_target_changed)
        self.ligand_sources.show_requested.connect(self._show_ligand_source)
        self.ligand_source_section.add_row(self.ligand_sources)
        self.ligand_source_section.setVisible(False)

        self.ligand_protonation_section = small.add_section("Protonation", checkable=True)
        self.ligand_protonation_method = QComboBox(small)
        self.ligand_protonation_method.addItem("Dimorphite-DL", "dimorphite")
        self.ligand_protonation_method.addItem("OpenBabel", "openbabel")
        self.ligand_protonation_method.addItem("pKasso", "pkasso")
        self.ligand_protonation_method.addItem("Explicit Hs (RDKit)", "explicit_hs")
        # One pH for every pH-aware method; Explicit Hs predicts no states, so it greys the pH out.
        self.ligand_protonation_ph = _double_spinbox(minimum=0.0, maximum=14.0, value=7.4, step=0.1, decimals=1)
        # Last status seen for reduce/pdb2pqr, as the asynchronous refresh found it.
        self._receptor_protonation_status: dict[str, object] = {}
        self._protonation_tool_ready = {
            # dimorphite_dl is a declared dependency, but a stale env still ships without it
            "dimorphite": _module_available("dimorphite_dl"),
            "openbabel": False,
            "pkasso": False,
            "explicit_hs": True,
        }
        self.openbabel_status = _WrappingHint("Checking runtime…", small)
        self.pkasso_model = QComboBox(small)
        self.pkasso_model.addItem("MolGpKa (fast)", "molgpka")
        self.pkasso_model.addItem("MolGpKa + Uni-pKa (precise)", "mixed")
        self.pkasso_threads = _spinbox(minimum=1, maximum=128, value=1)
        self.pkasso_gpu = _checkbox("Request one GPU", checked=False)
        # Whether pKasso's PyTorch can run on this GPU: None until the asynchronous probe answers.
        # The box opens only on a yes, which is also what makes Run's own check a cached answer.
        self._pkasso_gpu_support = None
        self.pkasso_model.currentIndexChanged.connect(self._sync_pkasso_options)
        self.pkasso_status = _WrappingHint("Checking runtime…", small)
        self.protonation_settings_button = QPushButton("Open External tools...", small)
        self.protonation_settings_button.setMinimumHeight(
            max(32, self.protonation_settings_button.fontMetrics().height() + 12)
        )
        self.protonation_settings_button.clicked.connect(self._open_protonation_tool_settings)
        # Add the layout directly to the form so it sizes the row from the
        # button, without an intermediate widget clipping it on method changes.
        # The status lines are rows of their own: a wrapping label inside a box layout inside the
        # form is not given the height its lines need (height-for-width does not reach through),
        # and a status that wraps onto a second line -- pKasso's, with its GPU -- was cut in half.
        self.protonation_status_row = QHBoxLayout()
        status_layout = self.protonation_status_row
        status_layout.setContentsMargins(0, 2, 0, 2)
        status_layout.setSpacing(8)
        status_layout.addWidget(self.protonation_settings_button)
        status_layout.addStretch(1)
        dimorphite_note = _WrappingHint(
            "Rule-based, pH-aware single-state assignment. Ambiguous microstates are not retained. Often "
            "deprotonates phenols and doubly protonates piperazines: check hits with pKasso.", small
        )
        openbabel_note = _WrappingHint("Fast pH-aware protonation through the OpenBabel command-line tool.", small)
        pkasso_note = _WrappingHint(
            "Selects only the most probable pH-specific state; microstate derivatives are not stored.", small
        )
        explicit_hs_note = _WrappingHint(
            "Adds every hydrogen with RDKit, keeping the current charge states; this is not pH prediction.", small
        )
        protonation = self.ligand_protonation_section
        protonation.add_row("Method", self.ligand_protonation_method)
        protonation.add_row("pH", self.ligand_protonation_ph)
        protonation.add_row(dimorphite_note)
        protonation.add_row(openbabel_note)
        protonation.add_row(pkasso_note)
        protonation.add_row("Model", self.pkasso_model)
        protonation.add_row("Threads", self.pkasso_threads)
        protonation.add_row(self.pkasso_gpu)
        protonation.add_row(self.openbabel_status)
        protonation.add_row(self.pkasso_status)
        protonation.add_row(self.protonation_status_row)
        protonation.add_row(explicit_hs_note)
        # Each method's rows show only for that method: a stacked page would reserve the tallest
        # method's height under all of them.
        self.ligand_protonation_rows: dict[str, list[QWidget]] = {
            "dimorphite": [dimorphite_note],
            "openbabel": [openbabel_note],
            "pkasso": [pkasso_note, self.pkasso_model, self.pkasso_threads, self.pkasso_gpu],
            "explicit_hs": [explicit_hs_note],
        }

        # Embedding always adds the missing Hs (existing ones are kept), so it is not an option.
        # Geometry cleanup is the Minimization step; 3D only optimizes to rank several attempts.
        self.ligand_3d_section = small.add_section("3D generation", checkable=True)
        self.ligand_embed_method = QComboBox(small)
        self.ligand_embed_method.addItem("ETKDGv3", "etkdgv3")
        self.ligand_embed_method.addItem("srETKDGv3 (small rings)", "sretkdgv3")
        self.ligand_embed_attempts = _spinbox(minimum=1, maximum=50, value=1)
        self.ligand_3d_section.add_row("Method", self.ligand_embed_method)
        self.ligand_3d_section.add_row("Attempts", self.ligand_embed_attempts)
        self.ligand_3d_section.add_row(hint_label(
            "More than one attempt optimizes each (MMFF, UFF fallback) and keeps the lowest energy.", small
        ))

        self.ligand_min_section = small.add_section("Minimization", checkable=True, checked=False)
        self.ligand_forcefield = QComboBox(small)
        self.ligand_forcefield.addItem("MMFF", "mmff")
        self.ligand_forcefield.addItem("UFF", "uff")
        self.ligand_max_iters = _spinbox(minimum=1, maximum=10000, value=200)
        self.ligand_min_section.add_row("Forcefield", self.ligand_forcefield)
        self.ligand_min_section.add_row("Max iterations", self.ligand_max_iters)

        # Shown after Minimization because 3D + minimize is the common build; when both are
        # ticked the pass still runs conformers first and minimizes the ensemble.
        self.ligand_conformers_section = small.add_section(
            "Conformer ensemble",
            checkable=True,
            checked=False,
            description="Uses the random seed. If Minimization is ticked, it runs on every conformer.",
        )
        self.ligand_num_conformers = _spinbox(minimum=1, maximum=500, value=20)
        self.ligand_prune_rms = _double_spinbox(minimum=0.0, maximum=10.0, value=0.5, step=0.1)
        self.ligand_prune_rms.setSuffix(" Å")
        self.ligand_conformers_section.add_row("Num conformers", self.ligand_num_conformers)
        self.ligand_conformers_section.add_row("Prune RMS", self.ligand_prune_rms)

        # One seed for every stochastic stage, so a whole build reproduces from a single number.
        self.ligand_random_seed = _spinbox(minimum=0, maximum=2**31 - 1, value=0xF00D)
        small.advanced.add_row("Random seed", self.ligand_random_seed)
        small.advanced.add_row("Batch size", self.batch_size_ligands)
        self.ligand_destination = add_run_on(small.advanced, self.runtime)

        # Protonation -> 3D -> minimization -> conformers as one pass: each molecule is read and
        # written once, and a sharded library gets one new generation instead of a copy per step.
        build_bar = small.action_bar
        build_bar.add_action(self._workflow_button(small, self._save_build_ligands))
        self.run_build_ligands_button = build_bar.add_action(QPushButton("Run", small))
        self.run_build_ligands_button.clicked.connect(self._run_build_ligands)
        self.ligand_jobs = JobFollower(self, build_bar, noun="Build")
        self.ligand_jobs.finished.connect(self._report_ligand_failures)
        self._ligand_run_started = None
        self.failures_dialog = None
        for section in (
            self.ligand_protonation_section,
            self.ligand_3d_section,
            self.ligand_min_section,
            self.ligand_conformers_section,
        ):
            section.toggled.connect(self._sync_build_button)

        # Predict -> fix -> protonate -> minimize, as one Run: the ticked ops are chained with depends_on.
        proteins = self.proteins_tab
        # Off by default: an external API call. Proteins without 3D get their first model from it.
        self.receptor_predict_section = proteins.add_section("3D generation", checkable=True, checked=False)
        self.receptor_predictor = QComboBox(proteins)
        self.receptor_predictor.addItem("ESMFold2 fast", "esmfold2-fast-2026-05")
        self.receptor_predictor.addItem("ESMFold2", "esmfold2-2026-05")
        self.receptor_predict_force = _checkbox("Force: predict again proteins that already have 3D")
        self.receptor_token_button = QPushButton("API token…", proteins)
        self.receptor_token_button.clicked.connect(self._ask_esm_token)
        self.receptor_predict_section.add_row("Model", self.receptor_predictor)
        self.receptor_predict_section.add_row(self.receptor_predict_force)
        self.receptor_predict_section.add_row(self.receptor_token_button)

        self.receptor_fix_section = proteins.add_section("Fix structure", checkable=True)
        self.fix_missing_residues = _checkbox("Add missing residues", checked=True)
        self.fix_missing_atoms = _checkbox("Add missing atoms", checked=True)
        self.fix_replace_nonstandard = _checkbox("Replace nonstandard residues", checked=True)
        self.fix_remove_heterogens = _checkbox("Remove heterogens", checked=False)
        self.fix_keep_water = _checkbox("Keep water when removing heterogens", checked=True)
        self.receptor_fix_structure = self._structure_combo(proteins)
        self.receptor_fix_section.add_row("Structure", self.receptor_fix_structure)
        for checkbox in (
            self.fix_missing_residues,
            self.fix_missing_atoms,
            self.fix_replace_nonstandard,
            self.fix_remove_heterogens,
            self.fix_keep_water,
        ):
            self.receptor_fix_section.add_row(checkbox)
        self.receptor_fix_status = hint_label("", proteins)
        self.receptor_fix_settings_button = QPushButton("Open External tools…", proteins)
        self.receptor_fix_settings_button.clicked.connect(lambda: self._open_receptor_tool_settings("openmm"))
        self.receptor_fix_section.add_row(self.receptor_fix_status)
        self.receptor_fix_section.add_row(self.receptor_fix_settings_button)

        self.receptor_protonation_section = proteins.add_section("Protonation", checkable=True)
        self.receptor_protonation_method = QComboBox(proteins)
        self.receptor_protonation_method.addItem("Reduce", "reduce")
        self.receptor_protonation_method.addItem("PDB2PQR", "pdb2pqr")
        self.receptor_protonation_ph = _double_spinbox(
            minimum=0.0, maximum=14.0, value=7.0, step=0.1, decimals=1
        )
        self.receptor_protonation_forcefield = QComboBox(proteins)
        for label in ("AMBER", "CHARMM", "PARSE"):
            self.receptor_protonation_forcefield.addItem(label, label)
        self.receptor_protonation_section.add_row("Method", self.receptor_protonation_method)
        self.receptor_protonation_section.add_row("pH", self.receptor_protonation_ph)
        self.receptor_protonation_section.add_row("Forcefield", self.receptor_protonation_forcefield)
        self.receptor_protonation_status = hint_label("", proteins)
        self.receptor_protonation_settings_button = QPushButton("Open External tools…", proteins)
        self.receptor_protonation_settings_button.clicked.connect(self._open_receptor_protonation_settings)
        self.receptor_protonation_section.add_row(self.receptor_protonation_status)
        self.receptor_protonation_section.add_row(self.receptor_protonation_settings_button)

        # Off by default: it moves atoms, and it is the slowest op by far.
        self.receptor_min_section = proteins.add_section("Minimization", checkable=True, checked=False)
        self.receptor_forcefields = QComboBox(proteins)
        self.receptor_forcefields.addItem("amber14-all.xml", ("amber14-all.xml",))
        self.receptor_forcefields.addItem("amber14-all + amber14/tip3p", ("amber14-all.xml", "amber14/tip3p.xml"))
        self.receptor_max_iterations = _spinbox(minimum=1, maximum=100000, value=500)
        self.receptor_tolerance = _double_spinbox(minimum=0.001, maximum=10000.0, value=10.0, step=0.5)
        self.receptor_min_section.add_row("Forcefields", self.receptor_forcefields)
        self.receptor_min_section.add_row("Max iterations", self.receptor_max_iterations)
        self.receptor_min_section.add_row("Tolerance (kJ/mol/nm)", self.receptor_tolerance)
        self.receptor_min_status = hint_label("", proteins)
        self.receptor_min_settings_button = QPushButton("Open External tools…", proteins)
        self.receptor_min_settings_button.clicked.connect(lambda: self._open_receptor_tool_settings("openmm"))
        self.receptor_min_section.add_row(self.receptor_min_status)
        self.receptor_min_section.add_row(self.receptor_min_settings_button)

        proteins.advanced.add_row("Batch size", self.batch_size_receptors)
        self.receptor_destination = add_run_on(proteins.advanced, self.runtime)

        protein_bar = proteins.action_bar
        protein_bar.add_action(self._workflow_button(proteins, self._save_proteins))
        self.run_proteins_button = protein_bar.add_action(QPushButton("Run", proteins))
        self.run_proteins_button.clicked.connect(self._run_proteins)
        self.protein_jobs = JobFollower(self, protein_bar, noun="Protein build")
        self.protein_jobs.stage_finished.connect(self._on_protein_stage_finished)
        self._prediction_job_id = None
        self._prediction_inputs: dict[int, int | None] = {}
        self._prediction_finished = False
        self._prediction_viewer = None
        for section in self._protein_sections():
            section.toggled.connect(self._sync_protein_button)

        self.receptor_protonation_method.currentIndexChanged.connect(
            self._sync_receptor_protonation_options
        )
        self.ligand_protonation_method.currentIndexChanged.connect(
            self._sync_small_molecule_protonation_options
        )
        self.tabs.currentChanged.connect(self._on_scope_changed)
        self._sync_receptor_protonation_options()
        self._sync_protein_button()
        self._sync_pkasso_options()
        self._sync_small_molecule_protonation_options()
        self._ready = True
        self._activate_after_check: str | None = None
        from amdockvs.ui.shell.settings_tools import tool_events
        tool_events.installed.connect(self._on_tool_installed)
        restoring("Build", self.restore_last_run)
        self.refresh()

    # --- the project's last run (project/submitted.py) -------------------------------------------
    _LIGAND_JOBS = ("amdock_ligand_chemistry_job", "amdock_shard_chemistry_job")
    _PROTEIN_JOB = "amdock_receptor_chemistry_job"
    _PREDICTION_JOB = "amdock_receptor_prediction_job"

    def restore_last_run(self) -> None:
        """Each step's options as the project's last Run of it submitted them; a step never run
        keeps the values it was built with. Which molecules are picked is never kept."""
        jobs = submitted_jobs(project_root(self.runtime), self._LIGAND_JOBS + (self._PROTEIN_JOB, self._PREDICTION_JOB))
        restoring("Build (small molecules)", lambda: self._restore_ligand_run(jobs))
        restoring("Build (proteins)", lambda: self._restore_protein_runs(jobs))

    def _restore_ligand_run(self, jobs: list[dict]) -> None:
        """The steps both stores take from the latest ligand run, and what only the table takes --
        the conformer ensemble, the batch size -- from the latest run over the table: a Run over
        table and shards submits the shards' job last, and that job carries neither."""
        jobs = [job for job in jobs
                if job["name"] in self._LIGAND_JOBS and isinstance(job["params"].get("operation"), list)]
        if not jobs:
            return

        def steps_of(job) -> dict[str, dict]:
            return {str(name): dict(options or {}) for name, options in job["params"]["operation"]}

        latest = steps_of(jobs[-1])
        sections = {"protonate": self.ligand_protonation_section, "generate_3d": self.ligand_3d_section,
                    "minimize": self.ligand_min_section}
        for name, section in sections.items():
            section.setChecked(name in latest)
        values = {
            "protonate": {"method": self.ligand_protonation_method, "ph": self.ligand_protonation_ph,
                          "model": self.pkasso_model, "threads": self.pkasso_threads, "gpu": self.pkasso_gpu},
            "generate_3d": {"random_seed": self.ligand_random_seed, "method": self.ligand_embed_method,
                            "attempts": self.ligand_embed_attempts},
            "minimize": {"forcefield": self.ligand_forcefield, "max_iters": self.ligand_max_iters},
        }
        for name, widgets in values.items():
            for key, widget in widgets.items():
                set_widget_value(widget, latest.get(name, {}).get(key))
        table = [job for job in jobs if job["name"] == "amdock_ligand_chemistry_job"]
        if table:
            rows = steps_of(table[-1])
            self.ligand_conformers_section.setChecked("conformers" in rows)
            conformers = rows.get("conformers", {})
            set_widget_value(self.ligand_num_conformers, conformers.get("num_conformers"))
            set_widget_value(self.ligand_prune_rms, conformers.get("prune_rms_thresh"))
            if "generate_3d" not in latest:  # the seed is shared; 3D's, when it ran, is the latest
                set_widget_value(self.ligand_random_seed, conformers.get("random_seed"))
            set_widget_value(self.batch_size_ligands, table[-1]["params"].get("batch_size"))

    def _restore_protein_runs(self, jobs: list[dict]) -> None:
        receptors = [job for job in jobs if job["name"] == self._PROTEIN_JOB]
        last = {}
        for job in receptors:  # each operation's latest
            last[str(job["params"].get("operation") or "")] = job["params"]
        values = {
            "protonate": {"method": self.receptor_protonation_method, "ph": self.receptor_protonation_ph,
                          "forcefield": self.receptor_protonation_forcefield},
            "fix": {"add_missing_residues": self.fix_missing_residues, "add_missing_atoms": self.fix_missing_atoms,
                    "replace_nonstandard": self.fix_replace_nonstandard,
                    "remove_heterogens": self.fix_remove_heterogens, "keep_water": self.fix_keep_water,
                    "structure_source": self.receptor_fix_structure},
            "minimize": {"forcefields": self.receptor_forcefields, "max_iterations": self.receptor_max_iterations,
                         "tolerance_kj_mol": self.receptor_tolerance},
        }
        for operation, widgets in values.items():
            options = dict((last.get(operation) or {}).get("params") or {})
            for key, widget in widgets.items():
                set_widget_value(widget, options.get(key))
        if receptors:
            set_widget_value(self.batch_size_receptors, receptors[-1]["params"].get("batch_size"))
        prediction = next((job["params"] for job in reversed(jobs) if job["name"] == self._PREDICTION_JOB), None)
        if prediction is not None:
            set_widget_value(self.receptor_predictor, prediction.get("model"))
            set_widget_value(self.receptor_predict_force, prediction.get("force"))

    def _on_tool_installed(self, tool_id: str) -> None:
        if tool_id in ("openbabel", "pkasso"):
            self._activate_after_check = tool_id
            self._refresh_protonation_tools()
        elif tool_id == "openmm":
            self._receptor_protonation_status.pop("openmm", None)
            self._refresh_receptor_tools()
        elif tool_id in ("reduce", "pdb2pqr"):
            self._refresh_receptor_protonation_tools()

    def _refresh_receptor_protonation_tools(self) -> None:
        method = str(self.receptor_protonation_method.currentData())
        status = getattr(self.runtime.chemistry, "receptor_protonation_tool_status", None)

        def show(installed: bool, message: str) -> None:
            if not isValid(self) or method != self.receptor_protonation_method.currentData():
                return
            self.receptor_protonation_status.setText(message)
            self.receptor_protonation_settings_button.setVisible(not installed)

        def remember(current) -> None:
            # Checking a managed tool runs its version command (pdb2pqr: ~300ms, a Python
            # interpreter importing the package). Keep what this thread found so pressing Run
            # does not pay for it again, on the GUI thread this time.
            self._receptor_protonation_status[method] = current
            show(current.installed, current.message)

        if callable(status):
            run_async(lambda: status(method), remember,
                      on_error=lambda exc: show(False, f"Runtime status unavailable: {exc}"),
                      compact=True)
        else:
            installed = _executable_available(method)
            self.receptor_protonation_status.setText(f"{method} is {'ready' if installed else 'not installed'}.")
            self.receptor_protonation_settings_button.setVisible(not installed)

    def _open_receptor_protonation_settings(self) -> None:
        self._open_receptor_tool_settings(str(self.receptor_protonation_method.currentData()))

    def _refresh_receptor_tools(self) -> None:
        """PDBFixer and OpenMM share one environment: one off-thread check answers both sections."""
        status = getattr(self.runtime.chemistry, "receptor_protonation_tool_status", None)
        if not callable(status):
            return

        def show(installed: bool, message: str) -> None:
            if not isValid(self):
                return
            for label, button in ((self.receptor_fix_status, self.receptor_fix_settings_button),
                                  (self.receptor_min_status, self.receptor_min_settings_button)):
                label.setText(message)
                button.setVisible(not installed)

        def remember(current) -> None:
            self._receptor_protonation_status["openmm"] = current
            show(current.installed, current.message)

        run_async(lambda: status("openmm"), remember,
                  on_error=lambda exc: show(False, f"Runtime status unavailable: {exc}"), compact=True)

    def _open_receptor_tool_settings(self, tool: str) -> None:
        opener = getattr(self.window(), "open_settings", None)
        if callable(opener):
            opener(node="page:External tools", tool=tool)
            self._refresh_receptor_tools()
            self._refresh_receptor_protonation_tools()

    @staticmethod
    def _structure_combo(parent: QWidget) -> QComboBox:
        combo = QComboBox(parent)
        combo.addItem("Current", "current")
        combo.addItem("Original", "original")
        combo.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        combo.setToolTip(
            "Fix from the immutable imported structure, or from the latest successful result."
        )
        return combo

    # --- scope: one molecular type, shown on the Molecules table -------------------
    def _selected_molecule_type(self) -> str:
        if self.tabs.currentWidget() is self.proteins_tab:
            return str(MoleculeType.PROTEIN)
        return str(MoleculeType.SMALL_MOLECULE)

    def _scope(self, molecule_type: str | None = None):
        """What the ops run on: this type, narrowed to whatever the Molecules table shows."""
        resolved_type = str(molecule_type or self._selected_molecule_type())
        scope = self.runtime.molecules.select(molecule_type=resolved_type)
        widget = self._catalog_molecules_widget()
        ids = widget.scope_ids() if widget is not None else None
        if ids is None:
            return scope
        return self.runtime.molecules.filter(scope, filters={"id__in": ids or [0]})

    def _catalog_molecules_widget(self):
        central = getattr(self.window(), "central_widget", None)
        if central is None:
            return None
        try:
            return central.open_view(MOLECULES_VIEW_ID)
        except Exception:  # noqa: BLE001 - a missing/failed view must not break the tool
            return None

    def _sync_molecules_scope(self) -> None:
        if not self.isVisible():
            return  # A0: off screen it borrows nothing; showEvent pushes the scope on return
        widget = self._catalog_molecules_widget()
        if widget is None:
            return
        molecule_type = self._selected_molecule_type()
        widget.push_scope(
            self._SCOPE_KEY,
            filters=[
                FilterSpec(
                    "molecule_type",
                    FilterOperator.EQ,
                    molecule_type,
                    label="build_molecule_type",
                )
            ],
            structure_source="current",
            empty_message="Nothing of this type to build on",
            show_action=False,
        )
        # The selection made in Ligands/Receptors (for Docking, say) is the one built on: each
        # tab shows its own role's, as the table's id filter, and _scope() reads it from there.
        on_small = self.tabs.currentWidget() is self.small_molecules_tab
        widget.bind_selection("ligand" if on_small else "receptor")

    def _on_scope_changed(self, *_args) -> None:
        self._sync_molecules_scope()
        self._refresh_protein_summary()

    def _sync_receptor_protonation_options(self, *_args) -> None:
        uses_pdb2pqr = self.receptor_protonation_method.currentData() == "pdb2pqr"
        self.receptor_protonation_ph.setEnabled(uses_pdb2pqr)
        self.receptor_protonation_forcefield.setEnabled(uses_pdb2pqr)
        self._refresh_receptor_protonation_tools()

    def _sync_pkasso_options(self, *_args) -> None:
        mixed = self.pkasso_model.currentData() == "mixed"
        support = self._pkasso_gpu_support
        usable = bool(support is not None and support.usable)
        self.pkasso_gpu.setEnabled(mixed and usable)
        if not (mixed and usable):
            self.pkasso_gpu.setChecked(False)
        self.pkasso_gpu.setToolTip(
            "Checking whether the GPU can be used…" if support is None else str(support.message)
        )

    def _sync_small_molecule_protonation_options(self, *_args) -> None:
        method = self._active_protonation_method()
        for name, widgets in self.ligand_protonation_rows.items():
            for widget in widgets:
                self.ligand_protonation_section.form.setRowVisible(widget, name == method)
        form = self.ligand_protonation_section.form
        form.setRowVisible(self.openbabel_status, method == "openbabel")
        form.setRowVisible(self.pkasso_status, method == "pkasso")
        needs_install = method in ("openbabel", "pkasso") and not self._protonation_tool_ready.get(method, False)
        form.setRowVisible(self.protonation_status_row, needs_install)
        self.protonation_settings_button.setVisible(needs_install)
        self.ligand_protonation_section.form.invalidate()
        self.ligand_protonation_section.body.updateGeometry()
        self.ligand_protonation_ph.setEnabled(method != "explicit_hs")
        self._sync_build_button()

    def _open_protonation_tool_settings(self) -> None:
        method = self._active_protonation_method()
        opener = getattr(self.window(), "open_settings", None)
        if method in ("openbabel", "pkasso") and callable(opener):
            opener(node="page:External tools", tool=method)

    def _sync_build_button(self, *_args) -> None:
        steps = self._build_steps()
        method = self._active_protonation_method()
        blocked = self.ligand_protonation_section.isChecked() and not self._protonation_tool_ready.get(method, False)
        sources = self._ligand_sources()
        self.run_build_ligands_button.setEnabled(bool(steps) and bool(sources) and not blocked)
        self.run_build_ligands_button.setToolTip(
            f"{method} is not available in this environment." if blocked
            else "Tick the table, the shards or both." if not sources
            else "" if steps else "Tick at least one step."
        )

    def _protein_sections(self):
        return self.receptor_predict_section, self.receptor_fix_section, self.receptor_protonation_section, self.receptor_min_section

    def _sync_protein_button(self, *_args) -> None:
        ticked = any(section.isChecked() for section in self._protein_sections())
        self.run_proteins_button.setEnabled(ticked)
        self.run_proteins_button.setToolTip("" if ticked else "Tick at least one step.")

    # --- where small molecules live: rows everywhere, shards too in a sharded project ---
    def _ligand_sources(self) -> set[str]:
        """`{"rows", "shards"}` or a part of it; rows alone outside a sharded project."""
        return self.ligand_sources.sources() if self._library_sharded else {"rows"}

    def _ligand_view_id(self) -> str:
        on_small = self.tabs.currentWidget() is self.small_molecules_tab
        return SHARDS_VIEW_ID if on_small and "rows" not in self._ligand_sources() else MOLECULES_VIEW_ID

    def _show_ligand_source(self, source: str) -> None:
        opener = getattr(self.window(), "open_or_focus_view", None)
        if callable(opener):
            opener(SHARDS_VIEW_ID if source == "shards" else MOLECULES_VIEW_ID)

    def _sync_ligand_target(self) -> None:
        try:
            self._library_sharded, ligand_rows = self.runtime.molecules.library_shape()
        except Exception:  # noqa: BLE001 - no project open yet
            self._library_sharded, ligand_rows = False, 0
        # Rows are only a choice when there are some: a sharded project may hold none yet.
        self.ligand_sources.blockSignals(True)
        self.ligand_sources.set_rows_available(bool(ligand_rows))
        self.ligand_sources.blockSignals(False)
        self.ligand_source_section.setVisible(self._library_sharded)
        rows = "rows" in self._ligand_sources()
        # A shard is already the unit of work (one per task), so a batch size means nothing there.
        self.small_molecules_tab.advanced.form.setRowVisible(self.batch_size_ligands, rows)
        # One shard record stores one structure: ensembles only exist for rows.
        self.ligand_conformers_section.setEnabled(rows)
        self.ligand_conformers_section.setToolTip(
            "Conformer ensembles need rows: tick the table." if not rows
            else "The shards get no ensembles: only the table's rows do." if self._library_sharded
            and "shards" in self._ligand_sources() else ""
        )
        self._sync_build_button()
        self._refresh_build_summary()

    def _refresh_build_summary(self) -> None:
        """Idle line of the action bar: how much a Run would cover. Counted off the GUI thread."""
        bar = self.small_molecules_tab.action_bar
        if bar.is_running:
            return
        sources, sharded = self._ligand_sources(), self._library_sharded
        molecules = self.runtime.molecules
        try:
            scope = self._scope(MoleculeType.SMALL_MOLECULE)  # reads the table: GUI thread
        except Exception:  # noqa: BLE001 - no project open yet
            bar.set_summary("")
            return

        def count() -> dict[str, str]:
            texts = {"rows": f"{format_count(molecules.count(scope))} molecules"}
            if sharded:
                counts = molecules.shard_counts()
                texts["shards"] = f"{format_count(counts['records'])} molecules in {format_count(counts['shards'])} shards"
            return texts

        def show(texts: dict[str, str]) -> None:
            if "shards" in texts:
                self.ligand_sources.set_counts(texts["rows"], texts["shards"])
            if not bar.is_running:
                bar.set_summary(" + ".join(texts[source] for source in ("rows", "shards") if source in sources))

        run_async(count, show, on_error=lambda _exc: bar.set_summary(""), compact=True)

    def _refresh_protein_summary(self) -> None:
        bar = self.proteins_tab.action_bar
        if bar.is_running:
            return
        try:
            scope = self._scope(MoleculeType.PROTEIN)
        except Exception:  # noqa: BLE001 - no project open yet
            bar.set_summary("")
            return
        molecules = self.runtime.molecules
        self._summarize(bar, lambda: f"{format_count(molecules.count(scope))} proteins")

    @staticmethod
    def _summarize(bar, text) -> None:
        """Counts off the GUI thread, then shows them unless a Run started meanwhile."""

        def show(value: str) -> None:
            if not bar.is_running:
                bar.set_summary(value)

        run_async(text, show, on_error=lambda _exc: show(""), compact=True)

    def _on_ligand_target_changed(self, *_args) -> None:
        self._sync_ligand_target()
        if self.isVisible():
            self._open_catalog_view()

    def _active_protonation_method(self) -> str:
        return str(self.ligand_protonation_method.currentData() or "dimorphite")

    def _refresh_protonation_tools(self) -> None:
        status = getattr(self.runtime.chemistry, "small_molecule_protonation_tool_status", None)
        if not callable(status):
            self.openbabel_status.setText("Runtime status unavailable.")
            self.pkasso_status.setText("Runtime status unavailable.")
            self._protonation_tool_ready.update(openbabel=False, pkasso=False)
            self._sync_small_molecule_protonation_options()
            return
        run_async(
            lambda: (
                status("openbabel"),
                status("pkasso"),
            ),
            self._apply_protonation_tool_status,
            on_error=lambda exc: self._show_protonation_tool_error("Runtime check failed", exc),
            compact=True,
        )

    def _apply_protonation_tool_status(self, statuses) -> None:
        openbabel, pkasso = statuses
        # Installing is Settings' job; this panel only reports what is available.
        self.openbabel_status.setText(str(openbabel.message))
        self.pkasso_status.setText(str(pkasso.message))
        self._protonation_tool_ready.update(
            openbabel=bool(openbabel.installed),
            pkasso=bool(pkasso.installed),
        )
        self._pkasso_gpu_support = None
        probe = getattr(self.runtime.chemistry, "pkasso_gpu_support", None)
        if pkasso.installed and callable(probe):
            # Its own round trip: starting PyTorch and CUDA takes seconds the first time, and
            # pKasso's own status should not wait for it.
            self.pkasso_status.setText(f"{pkasso.message} Checking the GPU…")
            said = str(pkasso.message)
            # A check that raised still answers: left unanswered, the status said "Checking the
            # GPU…" and the box's tooltip "Checking…" for as long as Build stayed open.
            run_async(probe, lambda support: self._apply_pkasso_gpu(said, support),
                      on_error=lambda exc: self._apply_pkasso_gpu(said, gpu_check_failed(exc)),
                      compact=True)
        self._sync_pkasso_options()
        method, self._activate_after_check = self._activate_after_check, None
        if method and self._protonation_tool_ready.get(method):
            self.ligand_protonation_method.setCurrentIndex(self.ligand_protonation_method.findData(method))
            self.ligand_protonation_section.setChecked(True)
        self._sync_small_molecule_protonation_options()

    def _apply_pkasso_gpu(self, status_message: str, support) -> None:
        self._pkasso_gpu_support = support
        self.pkasso_status.setText(f"{status_message} {support.message}")
        self._sync_pkasso_options()

    def _show_protonation_tool_error(self, title: str, exc: Exception) -> None:
        self.openbabel_status.setText("Runtime status unavailable.")
        self.pkasso_status.setText("Runtime status unavailable.")
        self._protonation_tool_ready.update(openbabel=False, pkasso=False)
        self._sync_small_molecule_protonation_options()
        QMessageBox.warning(self, title, str(exc))

    def showEvent(self, event):
        super().showEvent(event)
        if not self._ready:
            return
        self._sync_ligand_target()
        self._refresh_protein_summary()
        self._refresh_receptor_tools()
        self._refresh_receptor_protonation_tools()
        self._open_catalog_view()
        self._sync_molecules_scope()

    def _open_catalog_view(self) -> None:
        """Bring up the table this tool works on, remembering the tabs it had to open itself."""
        window = self.window()
        central = getattr(window, "central_widget", None)
        opener = getattr(window, "open_or_focus_view", None)
        if central is None or not callable(opener):
            return
        view_id = self._ligand_view_id()
        if central.open_view(view_id) is None:
            self._opened_views.add(view_id)
        opener(view_id)

    def hideEvent(self, event):
        super().hideEvent(event)
        self._prediction_inputs.clear()
        widget = self._catalog_molecules_widget() if self._ready else None
        if widget is not None:
            widget.pop_scope(self._SCOPE_KEY)
            widget.bind_selection(None)
        # A tab this tool opened leaves with it; one the user already had open stays.
        central = getattr(self.window(), "central_widget", None)
        while self._opened_views and central is not None:
            central.close_view(self._opened_views.pop())

    @staticmethod
    def _workflow_button(parent, handler) -> QPushButton:
        button = QPushButton("Save to workflow", parent)
        button.setToolTip("Add this op (current settings) as a workflow step - updates it if already there.")
        button.clicked.connect(handler)
        gate_workflow_save(button)
        return button

    def _require_executable(self, *, title: str, executable: str, detail: str) -> bool:
        managed = executable in ("reduce", "pdb2pqr", "openmm")
        available = self._receptor_tool_installed(executable) if managed else _executable_available(executable)
        if available:
            return True
        if managed:
            box = QMessageBox(QMessageBox.Warning, title, f"{detail}\nMissing executable: {executable}", parent=self)
            box.setInformativeText("Install it from Settings → External tools → Protein preparation.")
            settings = box.addButton("Open External tools…", QMessageBox.ActionRole)
            box.addButton(QMessageBox.Cancel)
            box.exec()
            if box.clickedButton() is settings:
                self._open_receptor_tool_settings(executable)
            return False
        QMessageBox.warning(
            self,
            title,
            f"{detail}\nMissing executable: {executable}",
        )
        return False

    def _receptor_tool_installed(self, name: str) -> bool:
        """Whether a managed protonation tool is ready, without probing it on this thread.

        The panel refreshes this off-thread whenever it is shown, the method changes or an
        install finishes, so a click normally reads what is already known. Only a click that
        beats the first refresh falls back to the blocking check.
        """
        known = self._receptor_protonation_status.get(str(name))
        if known is not None:
            return bool(getattr(known, "installed", False))
        status = getattr(self.runtime.chemistry, "receptor_protonation_tool_status", None)
        if not callable(status):
            return _executable_available(str(name))
        current = status(str(name))
        self._receptor_protonation_status[str(name)] = current
        return bool(current.installed)

    def _receptor_tool_command(self, name: str) -> str:
        """The executable this session already resolved, for the submit to reuse.

        The worker re-verifies it and resolves its own installation when it does not fit that
        host, so this is a hint that saves a second version check, not something trusted.
        """
        known = self._receptor_protonation_status.get(str(name))
        return str(getattr(known, "command", "") or "")

    # Each op exposes its CURRENT config as a dict (kind == chemistry API method name), so Run and
    # Save-to-workflow share one source of truth and stay in sync.
    def _build_steps(self, shards: bool = False) -> list[tuple[str, dict]]:
        """The ticked sections, always in the order protonate -> 3D -> conformers -> minimize.
        `shards`: the steps for the shard library, which takes no conformer ensembles."""
        steps: list[tuple[str, dict]] = []
        seed = int(self.ligand_random_seed.value())
        if self.ligand_protonation_section.isChecked():
            method = self._active_protonation_method()
            steps.append(("protonate", dict(
                method=method,
                ph=float(self.ligand_protonation_ph.value()),
                model=str(self.pkasso_model.currentData() or "molgpka"),
                threads=int(self.pkasso_threads.value()),
                gpu=self.pkasso_gpu.isChecked(),
            )))
        if self.ligand_3d_section.isChecked():
            # Same fragment/metal/ion settings as generate_3d_ligands(): 3D keeps what import kept.
            steps.append(("generate_3d", dict(
                random_seed=seed,
                method=str(self.ligand_embed_method.currentData() or "etkdgv3"),
                attempts=int(self.ligand_embed_attempts.value()),
                fragment_mode="keep",
                filter_metals=False,
                filter_simple_ions=False,
            )))
        # run_shard_pipeline refuses ensembles, and the section is disabled for shards anyway.
        if self.ligand_conformers_section.isChecked() and not shards and "rows" in self._ligand_sources():
            steps.append(("conformers", dict(
                num_conformers=int(self.ligand_num_conformers.value()),
                random_seed=seed,
                prune_rms_thresh=float(self.ligand_prune_rms.value()),
                optimize=False,  # geometry cleanup is the Minimization step below
            )))
        if self.ligand_min_section.isChecked():
            ensemble = any(name == "conformers" for name, _ in steps)
            steps.append(("minimize", dict(
                forcefield=str(self.ligand_forcefield.currentData() or "mmff"),
                max_iters=int(self.ligand_max_iters.value()),
                # Minimized conformers can converge; prune again with the ensemble's own threshold.
                prune_rms_thresh=float(self.ligand_prune_rms.value()) if ensemble else 0.0,
            )))
        return steps

    def _cfg_build_ligands(self) -> list[dict]:
        """One pipeline per ticked store, the table's first. ligands=None is how
        run_ligand_pipeline picks the shards; a row scope always means rows."""
        common = dict(batch_size=int(self.batch_size_ligands.value()), executor_name=self.ligand_destination.executor_name())
        sources = self._ligand_sources()
        runs = [dict(steps=self._build_steps(), ligands=self._scope(MoleculeType.SMALL_MOLECULE), **common)] if "rows" in sources else []
        if "shards" in sources:
            runs.append(dict(steps=self._build_steps(shards=True), ligands=None, **common))
        return runs

    def _cfg_protonate_receptors(self) -> dict:
        return dict(
            receptors=self._scope(MoleculeType.PROTEIN),
            method=str(self.receptor_protonation_method.currentData() or "reduce"),
            ph=float(self.receptor_protonation_ph.value()),
            forcefield=str(self.receptor_protonation_forcefield.currentData() or "AMBER"),
            batch_size=int(self.batch_size_receptors.value()),
            executor_name=self.receptor_destination.executor_name(),
        )

    def _cfg_predict_receptors(self) -> dict:
        return dict(
            receptors=self._scope(MoleculeType.PROTEIN),
            model=str(self.receptor_predictor.currentData() or "esmfold2-fast-2026-05"),
            force=self.receptor_predict_force.isChecked(),
        )

    def _ask_esm_token(self) -> bool:
        """Sets ESM_API_KEY in this process. AMDock never stores the token; "Remember" writes the
        export line to the user's own shell profile (user environment on Windows), on request."""
        remembered = is_remembered(ESM_TOKEN_ENV)
        target = "your user environment" if os.name == "nt" else str(shell_profile())
        dialog = QDialog(self)
        dialog.setWindowTitle("ESMFold API token")
        layout = QVBoxLayout(dialog)
        layout.addWidget(QLabel(
            "Paste your Biohub API token (https://biohub.ai).\n"
            "AMDock keeps it in memory for this session and never saves it.",
            dialog,
        ))
        field = QLineEdit(os.environ.get(ESM_TOKEN_ENV, ""), dialog)
        field.setEchoMode(QLineEdit.Password)
        layout.addWidget(field)
        remember = QCheckBox(f"Remember: add export {ESM_TOKEN_ENV}=… to {target}", dialog)
        remember.setChecked(remembered)
        layout.addWidget(remember)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel, dialog)
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)
        if dialog.exec() == QDialog.Accepted:
            token = field.text().strip()
            if token:
                os.environ[ESM_TOKEN_ENV] = token
            else:
                os.environ.pop(ESM_TOKEN_ENV, None)
            try:
                if remember.isChecked() and token:
                    remember_env_var(ESM_TOKEN_ENV, token)
                elif remembered:  # unticked or cleared: take the export line out again
                    remember_env_var(ESM_TOKEN_ENV, "")
            except OSError as exc:
                QMessageBox.warning(self, "ESMFold API token", f"Could not update {target}:\n{exc}")
        return bool(os.environ.get(ESM_TOKEN_ENV, "").strip())

    def _cfg_fix_receptors(self) -> dict:
        return dict(
            receptors=self._scope(MoleculeType.PROTEIN),
            add_missing_residues=self.fix_missing_residues.isChecked(),
            add_missing_atoms=self.fix_missing_atoms.isChecked(),
            replace_nonstandard=self.fix_replace_nonstandard.isChecked(),
            remove_heterogens=self.fix_remove_heterogens.isChecked(),
            keep_water=self.fix_keep_water.isChecked(),
            structure_source=str(self.receptor_fix_structure.currentData() or "current"),
            batch_size=int(self.batch_size_receptors.value()),
            executor_name=self.receptor_destination.executor_name(),
        )

    def _cfg_minimize_receptors(self) -> dict:
        return dict(
            receptors=self._scope(MoleculeType.PROTEIN),
            forcefields=tuple(self.receptor_forcefields.currentData() or ("amber14-all.xml",)),
            max_iterations=int(self.receptor_max_iterations.value()),
            tolerance_kj_mol=float(self.receptor_tolerance.value()),
            batch_size=int(self.batch_size_receptors.value()),
            executor_name=self.receptor_destination.executor_name(),
        )

    def _save_chem_to_workflow(self, kind: str, label: str, cfg: dict) -> None:
        from amdockvs.ui.tools.workflow_panel import save_to_workflow

        # kind == chemistry API method name; capture cfg now so the deferred submit is widget-free.
        save_to_workflow(
            self.window(), kind=kind, name=label, category="chemistry",
            submit=lambda rt, m=kind, c=cfg: getattr(rt.chemistry, m)(**c),
        )

    def _run_build_ligands(self) -> None:
        # Failures are the molecules this run excluded: the ones excluded after, but not before.
        excluded_before = self.runtime.molecules.excluded_ids()
        stages = []
        try:
            # Side by side: the shards' job runs at a lower priority and takes the workers left.
            for cfg in self._cfg_build_ligands():
                shards = cfg["ligands"] is None
                stages.append(("Building shards" if shards else "Building",
                               self.runtime.chemistry.run_ligand_pipeline(**cfg), "shards" if shards else "batches"))
        except Exception as exc:  # noqa: BLE001 - shown to the user; what went is followed
            QMessageBox.critical(self, "Build Small Molecules", str(exc))
            if not stages:
                return
        self._ligand_run_started = excluded_before
        # No "submitted" popup: the action bar carries the run, the shell toast announces it.
        self.ligand_jobs.follow(stages)

    def _report_ligand_failures(self, _status: str) -> None:
        since = self._ligand_run_started
        if since is None:
            return
        run_async(lambda: self.runtime.molecules.excluded_since(since), self._show_failures)

    def _show_failures(self, rows: list[tuple[int, str, str]]) -> None:
        self.failures_dialog = show_failures(
            self, "Build", rows, recover_with(self.runtime, self.refresh),
        ) or self.failures_dialog

    def _save_build_ligands(self) -> None:
        from amdockvs.ui.tools.workflow_panel import save_to_workflow

        runs = self._cfg_build_ligands()
        save_to_workflow(
            self.window(), kind="run_ligand_pipeline", name="Build small molecules", category="chemistry",
            submit=lambda rt, runs=runs: [rt.chemistry.run_ligand_pipeline(**cfg) for cfg in runs],
        )

    # --- proteins: the ticked ops, chained ------------------------------------------------
    def _protein_ops(self) -> list[tuple[str, str, str, dict]]:
        """(chemistry API method, bar stage, workflow step name, config) in pipeline order."""
        ops = []
        if self.receptor_predict_section.isChecked():
            ops.append(("predict_receptors", "Predicting", "Predict structures", self._cfg_predict_receptors()))
        if self.receptor_fix_section.isChecked():
            ops.append(("fix_receptors", "Fixing", "Fix structure", self._cfg_fix_receptors()))
        if self.receptor_protonation_section.isChecked():
            ops.append(("protonate_receptors", "Protonating", "Protonate proteins", self._cfg_protonate_receptors()))
        if self.receptor_min_section.isChecked():
            ops.append(("minimize_receptors", "Minimizing", "Minimize proteins", self._cfg_minimize_receptors()))
        return ops

    def _protein_tools_ready(self, ops) -> bool:
        """Every ticked op's tool, checked before anything is submitted."""
        for kind, _stage, _name, cfg in ops:
            if kind == "predict_receptors" and not os.environ.get(ESM_TOKEN_ENV, "").strip() and not self._ask_esm_token():
                return False
            if kind == "fix_receptors" and not self._require_executable(
                title="Fix structure",
                executable="openmm",
                detail="Fixing a protein structure requires the OpenMM + PDBFixer environment.",
            ):
                return False
            if kind == "protonate_receptors" and not self._require_executable(
                title="Protonation",
                executable=cfg["method"],
                detail=f"Protein protonation with {cfg['method']} requires its command-line tool.",
            ):
                return False
            if kind == "minimize_receptors" and not self._require_executable(
                title="Minimization",
                executable="openmm",
                detail="Protein minimization requires the OpenMM + PDBFixer environment.",
            ):
                return False
        return True

    def _run_proteins(self) -> None:
        ops = self._protein_ops()
        if not ops or not self._protein_tools_ready(ops):
            return
        self._prediction_job_id = None
        self._prediction_inputs.clear()
        self._prediction_finished = False
        stages, depends_on, error = [], None, None
        try:
            for kind, stage, _name, cfg in ops:
                prediction_inputs = {}
                if kind == "predict_receptors":
                    prediction_inputs = {
                        int(row.id): molecule_payload_id(row)
                        for row in self.runtime.molecules.stream(cfg["receptors"])
                        if cfg["force"] or not row.has_3d
                    }
                # The tool was located off the GUI thread; hand that result to the submit so it
                # does not run the version check again here. Not part of cfg: a saved workflow
                # must not carry this machine's absolute path.
                located = ({"tool_command": self._receptor_tool_command(cfg["method"])}
                           if kind == "protonate_receptors" else {})
                # Chemistry jobs do not wait for each other on their own: chain them explicitly.
                job_id = str(getattr(self.runtime.chemistry, kind)(**cfg, **located, depends_on=depends_on))
                if kind == "predict_receptors":
                    self._prediction_job_id = job_id
                    self._prediction_inputs = prediction_inputs
                    viewer = getattr(self.window(), "viewer", None)
                    if viewer is not None and viewer is not self._prediction_viewer:
                        viewer.catalog_molecule_shown.connect(self._on_prediction_structure_shown)
                        self._prediction_viewer = viewer
                stages.append((stage, job_id))
                depends_on = [job_id]
        except Exception as exc:  # noqa: BLE001 - shown below; what was submitted is still followed
            error = exc
        if stages:
            self.protein_jobs.follow(stages)
        if error is not None:
            QMessageBox.critical(self, "Build Proteins", str(error))

    def _on_protein_stage_finished(self, job_id: str, status: str) -> None:
        if job_id != self._prediction_job_id:
            return
        self._prediction_finished = status == "completed"
        if not self._prediction_finished:
            self._prediction_inputs.clear()
            return
        # A manual click may already have loaded the result before the monitor caught up.
        selection = getattr(getattr(self.window(), "aux", None), "last_selection", None)
        if selection is not None:
            self._on_prediction_structure_shown(selection[1])

    def _on_prediction_structure_shown(self, molecule) -> None:
        if not self._prediction_finished or not self._prediction_inputs or molecule is None:
            return
        if not self.isVisible() or self.tabs.currentWidget() is not self.proteins_tab:
            self._prediction_inputs.clear()
            return
        molecule_id = int(molecule.id)
        payload_id = molecule_payload_id(molecule)
        if molecule_id not in self._prediction_inputs or payload_id == self._prediction_inputs[molecule_id]:
            return
        window = self.window()
        aux, viewer = window.aux, window.viewer
        if aux.occupant != aux.AUX_DETAILS:
            return
        if not any(viewer._already_shown(f"{prefix}_{molecule_id}", payload_id)
                   for prefix in ("receptor", "molecule")):
            return
        self._prediction_inputs.clear()  # One reveal per prediction, even if the user closes it again.
        aux.action.setChecked(True)
        aux.on_toggled(True)

    def _save_proteins(self) -> None:
        # One step per op: the workflow already runs same-category steps one after another.
        for kind, _stage, name, cfg in self._protein_ops():
            self._save_chem_to_workflow(kind, name, cfg)

    def refresh(self) -> None:
        self._sync_ligand_target()
        self._on_scope_changed()
        self._refresh_protonation_tools()
        self._refresh_receptor_tools()
        self._refresh_receptor_protonation_tools()


def register_build_workspace(window) -> None:
    window.register_main_view(
        BUILD_ID,
        "Molecule Build",
        lambda: MoleculeBuildWidget(runtime=window.runtime, parent=window.central_widget),
    )


__all__ = [
    "MoleculeBuildWidget",
    "register_build_workspace",
]
