"""Ligand import: a table of dropped files, each with its molecule type, and the import policy tabs."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QAbstractTableModel, QEvent, QModelIndex, Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QMessageBox,
    QStyledItemDelegate,
    QTableView,
    QTabWidget,
    QVBoxLayout,
)
from amdockvs.io.downloads import discard_temporary
from amdockvs.models.molecules import MoleculeType
from amdockvs.ui.common.drop_area import (
    USER_INPUT_SOURCE,
    TablePlaceholder,
    drop_hint,
    expand_folders,
    side_toolbar,
    size_import_dialog,
    tool_action,
    write_user_input,
)
from amdockvs.io.formats import QT_FILE_FILTER as _LIGAND_FILTER, normalized_suffix
from amdockvs.ui.view_ids import LIGANDS_VIEW_ID
from amdockvs.ui.tools.importing.common import land_on_view, nudge_monitor, submit_import
from amdockvs.ui.tools.importing.download import download_into, file_label, file_tip
from amdockvs.ui.tools.importing.ligand_forms import (
    ImportActivityForm,
    ImportFilterCriteriaForm,
    ImportPrepareForm,
    ProjectLigandSelectionForm,
    finalize_import_prefilter_policy,
)


# Per-row molecule type choices. Default (first) is small molecule — the common ligand case.
_TYPE_CHOICES = (
    ("Small molecule", MoleculeType.SMALL_MOLECULE),
    ("Protein", MoleculeType.PROTEIN),
    ("Peptide", MoleculeType.PEPTIDE),
    ("Nucleotide", MoleculeType.NUCLEOTIDE),
    ("Polymer", MoleculeType.POLYMER),
)


_TYPE_LABELS = {value: label for label, value in _TYPE_CHOICES}
_REFERENCE_TIP = (
    "Curated set (cocrystals, measured actives): the only files the Activity tab reads "
    "measurements from."
)


def _library_type(path: str) -> str | None:
    """The title of the library type of the catalog at ``path``; None for a project."""
    from ms_flow.library import TYPE, open_library

    from amdockvs.project.libraries import LIBRARY_TYPES

    try:
        store = open_library(path)
    except Exception:  # noqa: BLE001 - not a library (or unreadable): it stays a project row
        return None
    try:
        type_id = store.project_metadata(TYPE) or ""
    finally:
        store.dispose()
    return LIBRARY_TYPES[type_id].title if type_id in LIBRARY_TYPES else type_id or "Library"


class _FileRowsModel(QAbstractTableModel):
    """The dropped files as plain rows [path, kind, reference]; the view paints only what it shows."""

    COLUMNS = ("Name", "Type", "Format", "Path", "As Reference")
    TYPE, REFERENCE = 1, 4

    def __init__(self, parent=None):
        super().__init__(parent)
        self.entries: list[list] = []
        self.libraries: dict[str, str] = {}  # library catalog path -> its type title

    def rowCount(self, parent=QModelIndex()) -> int:
        return 0 if parent.isValid() else len(self.entries)

    def columnCount(self, parent=QModelIndex()) -> int:
        return 0 if parent.isValid() else len(self.COLUMNS)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if orientation == Qt.Horizontal and role == Qt.DisplayRole:
            return self.COLUMNS[section]
        return None

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        path, kind, reference = self.entries[index.row()]
        column = index.column()
        if self.is_project(path):
            if role == Qt.DisplayRole:
                if path in self.libraries:
                    return (Path(path).parent.name, "Library", self.libraries[path], path, None)[column]
                return (Path(path).parent.name, "Project", "Strata", path, None)[column]
            return path if role == Qt.ToolTipRole else None
        if role == Qt.CheckStateRole and column == self.REFERENCE:
            return Qt.Checked if reference else Qt.Unchecked
        if role == Qt.EditRole and column == self.TYPE:
            return kind
        if role == Qt.DisplayRole:
            name = file_label(path, Path(path).stem)
            return (name, f"{_TYPE_LABELS[kind]} ▾", (Path(path).suffix[1:] or "?").upper(), path, None)[column]
        if role == Qt.ToolTipRole:
            return _REFERENCE_TIP if column == self.REFERENCE else file_tip(path)
        return None

    def flags(self, index):
        flags = super().flags(index)
        if not index.isValid() or self.is_project(self.entries[index.row()][0]):
            return flags
        if index.column() == self.TYPE:
            return flags | Qt.ItemIsEditable
        if index.column() == self.REFERENCE:
            return flags | Qt.ItemIsUserCheckable
        return flags

    def setData(self, index, value, role=Qt.EditRole) -> bool:
        if not index.isValid() or self.is_project(self.entries[index.row()][0]):
            return False
        entry = self.entries[index.row()]
        if index.column() == self.TYPE and role == Qt.EditRole and value in _TYPE_LABELS:
            entry[1] = value
        elif index.column() == self.REFERENCE and role == Qt.CheckStateRole:
            entry[2] = Qt.CheckState(value) == Qt.Checked
        else:
            return False
        self.dataChanged.emit(index, index, [role])
        return True

    @staticmethod
    def is_project(path: str) -> bool:
        """A Strata catalog: another project, or a library."""
        return Path(path).name == "project.db"

    def append(self, paths: list[str]) -> None:
        for path in paths:
            if self.is_project(path) and (kind := _library_type(path)) is not None:
                self.libraries[path] = kind
        start = len(self.entries)
        self.beginInsertRows(QModelIndex(), start, start + len(paths) - 1)
        self.entries.extend([
            path, MoleculeType.PROTEIN if normalized_suffix(path) == ".fasta" else MoleculeType.SMALL_MOLECULE, False,
        ] for path in paths)
        self.endInsertRows()

    def remove(self, rows: set[int]) -> None:
        self.beginResetModel()
        self.entries = [entry for row, entry in enumerate(self.entries) if row not in rows]
        self.endResetModel()


class _TypeDelegate(QStyledItemDelegate):
    """The Type combo exists only while a cell is being edited, never one per row."""

    def createEditor(self, parent, option, index):
        combo = QComboBox(parent)
        for label, value in _TYPE_CHOICES:
            combo.addItem(label, value)
        def commit(_index: int) -> None:
            self.commitData.emit(combo)
            self.closeEditor.emit(combo)

        combo.activated.connect(commit)
        return combo

    def setEditorData(self, editor, index) -> None:
        editor.setCurrentIndex(editor.findData(index.data(Qt.EditRole)))
        editor.showPopup()

    def setModelData(self, editor, model, index) -> None:
        model.setData(index, editor.currentData(), Qt.EditRole)


class _ReferenceDelegate(QStyledItemDelegate):
    """A click anywhere in the As Reference cell toggles it, not only on the small indicator."""

    def editorEvent(self, event, model, option, index) -> bool:
        if event.type() in (QEvent.MouseButtonPress, QEvent.MouseButtonDblClick):
            return True  # the release toggles; swallowing these keeps one click = one toggle
        if event.type() == QEvent.MouseButtonRelease and event.button() == Qt.LeftButton:
            checked = index.data(Qt.CheckStateRole) == Qt.Checked
            return model.setData(index, Qt.Unchecked if checked else Qt.Checked, Qt.CheckStateRole)
        return super().editorEvent(event, model, option, index)


class FileDropTable(QTableView):
    """Drag-and-drop file list with Name / Type / Format / Path / As Reference columns, a per-row
    type (edited through a combo) and a per-row reference mark."""

    rows_changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setModel(_FileRowsModel(self))
        self.setItemDelegateForColumn(_FileRowsModel.TYPE, _TypeDelegate(self))
        self.setItemDelegateForColumn(_FileRowsModel.REFERENCE, _ReferenceDelegate(self))
        self.setEditTriggers(QAbstractItemView.EditKeyPressed)
        self.clicked.connect(lambda index: index.column() == _FileRowsModel.TYPE and self.edit(index))
        self.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.verticalHeader().setVisible(False)
        header = self.horizontalHeader()
        header.setDefaultAlignment(Qt.AlignLeft | Qt.AlignVCenter)  # every column holds text
        # ponytail: content-sized columns measure every row on each insert; Interactive keeps the
        # widths fixed (the user can still drag them), which is what lets 10k files load at once.
        for column, mode in enumerate((QHeaderView.Stretch, QHeaderView.Interactive, QHeaderView.Interactive,
                                       QHeaderView.Stretch, QHeaderView.Interactive)):
            header.setSectionResizeMode(column, mode)
        self.setColumnWidth(_FileRowsModel.TYPE, 130)
        self.setColumnWidth(2, 70)
        self.setColumnWidth(_FileRowsModel.REFERENCE, 100)
        self.setAcceptDrops(True)
        self.placeholder = TablePlaceholder(self, drop_hint("ligand"))
        self.model().dataChanged.connect(self.rows_changed)

    # ---- rows ----
    def add_files(self, paths) -> None:
        existing = {entry[0] for entry in self.model().entries}
        new: list[str] = []
        for resolved in expand_folders(paths):
            if resolved not in existing:
                existing.add(resolved)
                new.append(resolved)
        if new:
            self.model().append(new)
            self.rows_changed.emit()

    def remove_selected(self) -> None:
        rows = {index.row() for index in self.selectionModel().selectedRows()}
        if rows:
            self.model().remove(rows)
            self.rows_changed.emit()

    def rows(self) -> list[tuple[str, str]]:
        """[(path, molecule_kind)] for each row."""
        return [(path, kind) for path, kind, _reference in self.model().entries]

    def reference_paths(self) -> set[str]:
        """Paths ticked 'As Reference'."""
        return {path for path, _kind, reference in self.model().entries if reference}

    def project_paths(self) -> list[str]:
        return [path for path, _kind in self.rows()
                if self.model().is_project(path) and path not in self.model().libraries]

    def library_paths(self) -> list[str]:
        return [path for path, _kind in self.rows() if path in self.model().libraries]

    def has_small_molecule(self) -> bool:
        return any(kind == MoleculeType.SMALL_MOLECULE for _, kind in self.rows())

    # ---- drag & drop ----
    def dragEnterEvent(self, event) -> None:
        if event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dragMoveEvent(self, event) -> None:
        if event.mimeData().hasUrls():
            event.acceptProposedAction()

    def dropEvent(self, event) -> None:
        paths = [url.toLocalFile() for url in event.mimeData().urls() if url.toLocalFile()]
        if paths:
            self.add_files(paths)
            event.acceptProposedAction()


class LigandImportDialog(QDialog):
    """Default ligand importer: a familiar dialog with a drag-drop file table (left), an icon
    toolbar (right), and per-scope option tabs. Filter/QSAR/Activity tabs are disabled until at
    least one row is a small molecule (they don't apply otherwise). On import, files are grouped
    by molecule type: the small-molecule group carries the streaming prefilter, the rest just carry
    their kind.
    """

    jobs_submitted = Signal(object)

    def __init__(self, *, runtime, parent=None, defer=False):
        super().__init__(parent)
        self.runtime = runtime
        self.file_dialog_directory = ""
        self.file_dialog_options = QFileDialog.Option(0)
        # defer=True: used as a workflow step config — capture the import as a deferred submit
        # (run when the workflow runs) instead of importing now.
        self._defer = bool(defer)
        self.deferred_submit = None
        self.deferred_name = ""
        self.setWindowTitle("Import Ligands")
        size_import_dialog(self)
        root = QVBoxLayout(self)

        # --- top: vertical add/remove toolbar + file table ---
        top = QHBoxLayout()
        self.table = FileDropTable(self)
        # Table, library box and option tabs form one column right of the rail: one shared left edge.
        column = QVBoxLayout()
        column.addWidget(self.table, 1)
        top.addLayout(column, 1)

        self._source_labels: dict[str, str] = {}  # temp carrier path → real origin ("user input")
        self._downloaded: set[str] = set()  # temporary ones not imported are deleted in done()
        toolbar = self.toolbar = side_toolbar(self)
        self.add_action = tool_action(toolbar, "file-plus.svg", "Add files", "Add ligand files", self._on_add)
        self.add_folder_action = tool_action(
            toolbar, "folder-plus.svg", "Add folder", "Add every ligand file in a folder (and its subfolders)", self._on_add_folder
        )
        self.add_text_action = tool_action(
            toolbar, "text-input.svg", "Add SMILES", "Add SMILES (one per line, optional name)", self._on_add_text
        )
        self.download_action = tool_action(
            toolbar, "cloud.svg", "Download", "Download from PubChem, ChEMBL, eMolecules, ZINC22 or a vendor link", self._on_download
        )
        tool_action(toolbar, "folder-plus.svg", "Add project", "Add the ligand catalog of another AMDockVS project",
                    self._on_import_project)
        tool_action(toolbar, "folder-plus.svg", "Add library", "Add a MolSuite library of AMDockVS ligands",
                    self._on_import_library)
        toolbar.addSeparator()
        self.remove_action = tool_action(toolbar, "shredder.svg", "Remove", "Remove the selected files", self.table.remove_selected)
        self.table.placeholder.clicked.connect(self._on_add)
        top.insertWidget(0, toolbar)
        root.addLayout(top, 1)

        # --- option tabs (separate scopes) ---
        self.tabs = QTabWidget(self)
        self.project_form = ProjectLigandSelectionForm(self)
        self.library_form = ProjectLigandSelectionForm(self, library=True)
        self.filters_form = ImportFilterCriteriaForm(self)
        self.prepare_form = ImportPrepareForm(self)
        self.activity_form = ImportActivityForm(self)
        self.tabs.addTab(self.project_form, "Project selection")
        self.tabs.addTab(self.library_form, "Library selection")
        self.tabs.addTab(self.filters_form, "Filters")
        self.tabs.addTab(self.prepare_form, "Prepare")
        self.tabs.addTab(
            self._placeholder_tab(
                "QSAR enrichment filters are coming soon. Train and validate QSAR models in the "
                "QSAR workspace first; this import-time filter will only be enabled once the model "
                "feature contract is explicit."
            ),
            "QSAR",
        )
        self.tabs.addTab(self.activity_form, "Activity")
        # ponytail: post-materialization steps — placeholder tabs until the at-import path lands.
        self.tabs.addTab(
            self._placeholder_tab("Clustering runs after import, over the materialized set. Use Molecule Tools › Diversity for now."),
            "Clustering",
        )
        self.tabs.addTab(
            self._placeholder_tab("Diversity selection runs after import, over the materialized set. Use Molecule Tools › Diversity for now."),
            "Diverse",
        )
        column.addWidget(self.tabs)
        self._reference_count = 0
        self._activity_sources: list[str] = []

        # --- footer ---
        buttons = self.buttons = QDialogButtonBox(self)
        self.import_button = buttons.addButton("Import", QDialogButtonBox.AcceptRole)
        buttons.addButton(QDialogButtonBox.Cancel)
        buttons.accepted.connect(self._on_accept)
        buttons.rejected.connect(self.reject)
        root.addWidget(buttons)

        self.table.rows_changed.connect(self._sync_tabs_enabled)
        self.table.selectionModel().currentRowChanged.connect(self._project_row_selected)
        self._sync_tabs_enabled()

    # ---- helpers ----

    def _on_import_project(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(self, "Add AMDockVS projects",
                                                self.file_dialog_directory, "Project catalog (project.db)")
        if paths:
            self.table.add_files(paths)
            self.project_form.select(str(Path(paths[-1]).resolve()))
            self.tabs.setCurrentWidget(self.project_form)

    def _on_import_library(self) -> None:
        from amdockvs.ui.catalog.libraries import add_library_source

        if path := add_library_source(self, self.table):
            self.library_form.select(path)
            self.tabs.setCurrentWidget(self.library_form)

    def _project_row_selected(self, index, _previous) -> None:
        if index.isValid():
            path = self.table.rows()[index.row()][0]
            if self.table.model().is_project(path):
                form = self.library_form if path in self.table.model().libraries else self.project_form
                form.select(path)
                self.tabs.setCurrentWidget(form)

    def _placeholder_tab(self, message: str) -> QLabel:
        label = QLabel(message, self)
        label.setWordWrap(True)
        label.setAlignment(Qt.AlignTop)
        return label

    def _on_add(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(
            self, "Add ligand files", self.file_dialog_directory, _LIGAND_FILTER,
            options=self.file_dialog_options,
        )
        if paths:
            self.table.add_files(paths)

    def _on_add_folder(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "Add ligand folder")
        if folder:
            self.table.add_files([folder])

    def _on_add_text(self) -> None:
        """Typed SMILES become a .smi file; the molecules' source says "user input"."""
        text, ok = QInputDialog.getMultiLineText(
            self, "Add SMILES", "One SMILES per line, optionally followed by a name:"
        )
        if not ok or not text.strip():
            return
        path = write_user_input(text, ".smi")
        self._source_labels[path] = USER_INPUT_SOURCE
        self.table.add_files([path])

    def _on_download(self) -> None:
        download_into(self, "ligand", self._add_downloaded, self.runtime)

    def _add_downloaded(self, files: list[tuple[str, str]]) -> None:
        self._downloaded.update(path for path, _label in files)
        self._source_labels.update(files)
        self.table.add_files([path for path, _label in files])

    def _sync_activity_tab(self) -> None:
        """Measurements only come with a file marked 'As Reference'.

        Nothing is inferred from the file: a numeric column is not an assay. The mark is the
        declaration, and making it brings the Activity tab forward.
        """
        references = self.table.reference_paths()
        index = self.tabs.indexOf(self.activity_form)
        self.tabs.setTabEnabled(index, bool(references))
        self.tabs.setTabToolTip(
            index, "" if references else "Tick 'As Reference' on the files that carry activities."
        )
        if len(references) > self._reference_count:
            self.tabs.setCurrentWidget(self.activity_form)
        self._reference_count = len(references)
        # Every tabular reference file feeds the column picker (each may carry its own assays);
        # re-sniffed only when that set changes, and the picks already made survive it.
        tabular = [
            path for path, _kind in self.table.rows()
            if path in references and Path(path).suffix.lower() in {".csv", ".tsv", ".txt", ".smi", ".smiles"}
        ]
        if tabular != self._activity_sources:
            self._activity_sources = tabular
            self.activity_form.set_source_files(tabular)

    def _sync_tabs_enabled(self) -> None:
        # Item 9: every option tab is off until a small-molecule candidate exists.
        self.tabs.setEnabled(self.table.has_small_molecule())
        for form, paths in ((self.project_form, self.table.project_paths()),
                            (self.library_form, self.table.library_paths())):
            form.set_projects(paths)
            tab = self.tabs.indexOf(form)
            was_visible = self.tabs.isTabVisible(tab)
            self.tabs.setTabVisible(tab, bool(paths))
            if paths and not was_visible:
                self.tabs.setCurrentWidget(form)
        self._sync_activity_tab()

    def _policy_mapping(self, *, reference: bool = False):
        policy = {"target_molecule_kinds": ["small_molecule"]}
        self.filters_form.contribute(policy)
        self.prepare_form.contribute(policy)
        if reference:  # measurements belong to the files marked as reference, nobody else
            self.activity_form.contribute(policy)
        return finalize_import_prefilter_policy(policy)

    def workflow_submit(self, *, force: bool = False):
        """Validate the current selection and return (submit, name) where submit(runtime) performs
        the import (grouped by type, small-molecule group carrying the prefilter). None if empty.
        Captures the files + policy so the import runs later, when the workflow runs."""
        rows = self.table.rows()
        if not rows:
            QMessageBox.information(self, "Import Ligands", "Add a ligand file or a project.")
            return None
        try:
            policy = self._policy_mapping()
            reference_policy = self._policy_mapping(reference=True)
            projects = {**self.project_form.options(), **self.library_form.options()}
        except ValueError as exc:  # a contradictory or unknown filter: say so instead of importing
            QMessageBox.warning(self, "Import Ligands", str(exc))
            return None
        references = self.table.reference_paths()
        source_labels = {path: self._source_labels[path] for path, _kind in rows if path in self._source_labels}
        groups: dict[tuple[str, bool], list[str]] = {}
        for path, kind in rows:
            if path not in projects:
                groups.setdefault((kind, path in references), []).append(path)
        total = len(rows)

        def submit(rt):
            job_ids: list = []
            for (kind, reference), paths in groups.items():
                small = kind == MoleculeType.SMALL_MOLECULE
                prefilter = (reference_policy if reference else policy) if small else None
                res = rt.loader.load_ligands(
                    paths, molecule_kind=kind, prefilter=prefilter,
                    primary_context="reference" if reference else "general",
                    source_labels=source_labels, force=force,
                )
                job_ids.extend(res if isinstance(res, (list, tuple)) else [res])
            for path, options in projects.items():
                settings = dict(options)
                project_policy = policy if settings.pop("apply_policy", False) else None
                job_ids.append(rt.loader.submit_project_ligands(path, prefilter=project_policy,
                                                                depends_on=list(job_ids), **settings))
            return [j for j in job_ids if j]

        return submit, f"Import {total} ligand source(s)"

    def _on_accept(self) -> None:
        if self._defer:  # workflow config: capture the deferred submit, don't import now
            payload = self.workflow_submit()
            if payload is None:
                return
            self.deferred_submit, self.deferred_name = payload
            self.accept()
        else:
            self._do_import()

    def done(self, result: int) -> None:
        # Temporary downloads that will not be imported: on cancel all, on accept the removed ones.
        imported = {path for path, _kind in self.table.rows()} if result == QDialog.Accepted else set()
        discard_temporary(self._downloaded - imported)
        super().done(result)

    def _do_import(self) -> None:
        def submitted(job_ids) -> None:
            if not job_ids:
                return
            self.jobs_submitted.emit(job_ids)
            land_on_view(self.parent(), LIGANDS_VIEW_ID, job_ids)
            nudge_monitor(self.parent())
            self.accept()

        files = [path for path, _kind in self.table.rows() if not self.table.model().is_project(path)]
        submit_import(self, "Import Ligands", self.runtime, files, submitted)

__all__ = ["FileDropTable", "LigandImportDialog"]
