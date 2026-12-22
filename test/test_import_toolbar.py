"""The importers' add/remove bar is a vertical QToolBar showing icon and text, enabled with the scan."""
from __future__ import annotations


def test_receptor_import_toolbar_shows_icon_and_text():
    import amdockvs.core.configuration  # noqa: F401  - pydantic before PySide6
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication, QToolBar

    from amdockvs.ui.tools.importing.receptors import ReceptorImportPanel

    QApplication.instance() or QApplication(["toolbar-test"])
    panel = ReceptorImportPanel(show_file_controls=True)
    (bar,) = panel.findChildren(QToolBar)
    assert bar.orientation() == Qt.Vertical and bar.toolButtonStyle() == Qt.ToolButtonTextUnderIcon
    assert [a.text() for a in bar.actions() if not a.isSeparator()] == [
        "Add files", "Add folder", "Add sequence", "Download", "Add project", "Add library", "Remove"]
    assert panel.add_files_action.isEnabled() and not panel.remove_files_action.isEnabled()  # nothing to remove yet


def test_receptor_folder_brings_in_its_structure_files(tmp_path, monkeypatch):
    import amdockvs.core.configuration  # noqa: F401  - pydantic before PySide6
    from pathlib import Path

    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.tools.importing.receptors import ReceptorImportPanel

    QApplication.instance() or QApplication(["toolbar-test"])
    (tmp_path / "panel").mkdir()
    for name in ("1abc.pdb", "panel/2xyz.CIF", "readme.md"):
        (tmp_path / name).touch()

    monkeypatch.setattr(ReceptorImportPanel, "start_scan", lambda self: None)  # no scan thread outliving the test
    panel = ReceptorImportPanel(show_file_controls=True)
    panel._add_paths([str(tmp_path)])  # what both "Add folder" and dropping the folder do

    assert sorted(Path(p).name for p in panel.file_paths) == ["1abc.pdb", "2xyz.CIF"]


def test_the_receptor_picker_does_not_offer_formats_that_cannot_be_a_receptor(tmp_path, monkeypatch):
    """F7: the filter listed .smi/.csv/.tsv, which are SMILES tables — ligands, never receptors.
    FASTA stays: a sequence is a receptor whose structure is predicted."""
    import amdockvs.core.configuration  # noqa: F401  - pydantic before PySide6
    from pathlib import Path

    from PySide6.QtWidgets import QApplication

    from amdockvs.io.formats import QT_FILE_FILTER, QT_RECEPTOR_FILE_FILTER
    from amdockvs.ui.tools.importing import receptors
    from amdockvs.ui.tools.importing.receptors import ReceptorImportPanel

    QApplication.instance() or QApplication(["toolbar-test"])
    offered = QT_RECEPTOR_FILE_FILTER.split("(", 1)[1].split(")", 1)[0].split()
    assert not {"*.smi", "*.smiles", "*.txt", "*.csv", "*.tsv"} & set(offered)
    assert {"*.pdb", "*.cif", "*.mmcif", "*.pdbqt", "*.fasta"} <= set(offered)
    assert "*.csv" in QT_FILE_FILTER  # the ligand importer still takes SMILES tables

    for name in ("1abc.pdb", "seq.fasta", "library.smi", "table.csv"):
        (tmp_path / name).touch()
    monkeypatch.setattr(ReceptorImportPanel, "start_scan", lambda self: None)
    asked = []
    monkeypatch.setattr(receptors.QFileDialog, "getOpenFileNames",
                        lambda *args, **kwargs: asked.append(args[3]) or ([], ""))
    panel = ReceptorImportPanel(show_file_controls=True)
    panel._on_add_files()
    assert asked == [QT_RECEPTOR_FILE_FILTER]

    panel._add_paths([str(tmp_path)])  # Add folder, or the folder dropped on the table

    assert sorted(Path(p).name for p in panel.file_paths) == ["1abc.pdb", "seq.fasta"]


def test_large_receptor_import_lists_files_without_processing(tmp_path, monkeypatch):
    import amdockvs.core.configuration  # noqa: F401 - pydantic before PySide6
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.tools.importing import receptors

    app = QApplication.instance() or QApplication(["toolbar-test"])

    def unexpected_scan(*args, **kwargs):
        raise AssertionError("Large imports must only list files")

    monkeypatch.setattr(receptors, "scan_receptor_structure", unexpected_scan)
    monkeypatch.setattr(receptors, "build_receptor_import_preview", unexpected_scan)
    paths = [str(tmp_path / f"receptor_{index}.pdb") for index in range(1111)]
    panel = receptors.ReceptorImportPanel(file_paths=paths, show_file_controls=True)
    panel.resize(1140, 720)
    panel.show()
    app.processEvents()

    assert panel.table.isVisible() and panel.table.rowCount() == len(paths)
    assert [column for column in range(panel.table.columnCount()) if not panel.table.isColumnHidden(column)] == [0, 10, 11]
    for row, path in enumerate(paths):
        assert panel.table.item(row, 0).text() == f"receptor_{row}.pdb"
        assert panel.table.item(row, 10).text() == "PDB"
        assert panel.table.item(row, 11).text() == path
        assert not panel.table.item(row, 0).flags() & Qt.ItemIsEditable
        assert all(panel.table.cellWidget(row, column) is None for column in range(panel.table.columnCount()))
    assert panel.table.geometry().bottom() < panel.remove_non_structural_waters.geometry().top()
    assert panel.is_ready() and panel.remove_files_action.isEnabled()
    assert panel._scan_thread is None and panel.progress_bar.isHidden()
    request = panel.import_request()
    assert request["build_specs"] is False and request["scans"] == {} and request["per_file"] == {}
    panel._on_remove_selected_files()  # no selection: retain the full list
    assert panel.file_paths == paths
    panel.table.selectRow(0)
    panel._on_remove_selected_files()
    assert panel.file_paths == paths[1:] and panel.table.rowCount() == 1110
    assert "1110 receptors selected" in panel.info_label.text()
    panel.close()


def test_receptor_removal_reenables_preview_at_fifty_files(tmp_path, monkeypatch):
    import amdockvs.core.configuration  # noqa: F401 - pydantic before PySide6
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.tools.importing.receptors import ReceptorImportPanel

    app = QApplication.instance() or QApplication(["toolbar-test"])
    scans = []
    monkeypatch.setattr(ReceptorImportPanel, "start_scan", lambda self: scans.append(self.file_paths))
    paths = [str(tmp_path / f"receptor_{index}.cif") for index in range(51)]
    panel = ReceptorImportPanel(file_paths=paths, show_file_controls=True)
    app.processEvents()
    assert scans == []
    panel.table.selectRow(50)
    panel._on_remove_selected_files()
    app.processEvents()

    assert scans == [paths[:50]] and panel.table.rowCount() == 50
    assert not panel.table.isColumnHidden(1) and panel.table.isColumnHidden(11)
    assert panel.info_label.isHidden() and not panel.is_ready()
    assert not panel.remove_files_action.isEnabled()
    assert panel.import_request()["build_specs"] is True
    panel.set_files([])
    assert panel.table.rowCount() == 0 and not panel.is_ready()
    panel.close()


def test_switching_to_large_receptor_list_clears_preview_widgets(tmp_path):
    import amdockvs.core.configuration  # noqa: F401 - pydantic before PySide6
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.tools.importing.receptors import ReceptorImportPanel

    app = QApplication.instance() or QApplication(["toolbar-test"])
    paths = [str(tmp_path / f"receptor_{index}.pdb") for index in range(51)]
    panel = ReceptorImportPanel(file_paths=paths[:1])
    panel._ensure_row_widgets(0)
    assert panel.table.cellWidget(0, 1) is not None
    panel.set_files(paths)
    app.processEvents()  # the previously queued scan must not start for the new large batch

    assert panel.table.cellWidget(0, 1) is None
    assert panel._scan_thread is None and panel.is_ready()
    assert panel.table.rowCount() == 51 and panel.table.item(0, 11).text() == paths[0]
    panel.close()


def test_only_the_receptors_added_are_processed(tmp_path, monkeypatch):
    import amdockvs.core.configuration  # noqa: F401 - pydantic before PySide6
    from PySide6.QtCore import QEventLoop, QTimer
    from PySide6.QtWidgets import QApplication

    from amdockvs.ui.tools.importing import receptors

    QApplication.instance() or QApplication(["toolbar-test"])
    atoms = "".join(f"ATOM  {n:5d}  CA  ALA {chain}{n:4d}    {n * 3.8:8.3f}{0:8.3f}{0:8.3f}  1.00 20.00           C\n"
                    for chain in "AB" for n in range(1, 4))
    files = [tmp_path / f"r{n}.pdb" for n in range(3)]
    for file in files:
        file.write_text(atoms + "END\n")
    files = [str(file) for file in files]
    scanned = []
    worker = receptors._ReceptorScanWorker
    monkeypatch.setattr(receptors, "_ReceptorScanWorker",
                        lambda *, file_paths: scanned.append(file_paths) or worker(file_paths=file_paths))
    panel = receptors.ReceptorImportPanel(show_file_controls=True)

    def add(paths):
        loop = QEventLoop()
        panel.ready_changed.connect(lambda ready: ready and loop.quit())
        QTimer.singleShot(60_000, loop.quit)
        panel._add_paths(paths)
        loop.exec()
        assert panel.is_ready()

    add(files[:1])
    chains = panel.table.cellWidget(0, 2)
    chains.set_items(["A", "B"], selected=["A"])
    panel._add_paths(files[:1])  # nothing new: nothing is processed, and it says so
    assert panel.is_ready() and "Already in the list: r0.pdb" in panel.status_label.text()
    add(files)

    assert scanned == [files[:1], files[1:]] and panel.file_paths == files
    assert panel.table.cellWidget(0, 2) is chains and chains.selected_items() == ["A"]  # its picks stay
    assert panel.table.cellWidget(2, 2).selected_items() == ["A", "B"]
    assert set(panel.import_request()["scans"]) == set(files)
    panel.close()
