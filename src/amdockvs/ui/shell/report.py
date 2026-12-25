"""Report a problem: a prefilled, editable report the user hands over themselves. Nothing is sent from here."""
from __future__ import annotations

import re
from importlib.metadata import PackageNotFoundError, version
from urllib.parse import urlencode

from PySide6.QtCore import QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QApplication, QDialog, QHBoxLayout, QLabel, QLineEdit, QMessageBox, QPlainTextEdit, QPushButton,
    QVBoxLayout,
)

ISSUES_URL = "https://github.com/AMDockVS/AMDockVS/issues/new"
_URL_LIMIT = 1800  # browsers cut long query strings; past this the body goes by clipboard


def _version(name: str) -> str:
    try:
        return version(name)
    except PackageNotFoundError:
        return "unknown"


def error_report(details: str = "") -> str:
    # Exception messages and source lines can hold scientific inputs and local paths: keep package frames only.
    frames = re.findall(r'File "[^"\n]*[/\\]((?:amdockvs|ms_flow)[/\\][^"\n]+\.py)", line (\d+)', details)
    lines = [f"- {path.replace(chr(92), '/')}: {line}" for path, line in frames[-12:]]
    return (f"AMDockVS: {_version('AMDockVS')}\nms_flow: {_version('ms_flow')}\n\n"
            "What happened / steps to reproduce:\n\nExpected behavior:\n\n"
            "Package frames (exception messages and local paths omitted):\n" + "\n".join(lines))


def open_report(parent, details: str = "") -> QDialog:
    dialog = QDialog(parent)
    dialog.setWindowTitle("Report a problem")
    dialog.resize(720, 530)
    layout = QVBoxLayout(dialog)
    label = QLabel("Review and edit before sharing: GitHub issues are public. "
                   "Nothing is published by this dialog.", dialog)
    label.setWordWrap(True)
    layout.addWidget(label)
    title = QLineEdit("AMDockVS problem", dialog)
    title.setAccessibleName("Report title")
    layout.addWidget(title)
    body = QPlainTextEdit(error_report(details), dialog)
    body.setAccessibleName("Report content")
    layout.addWidget(body)

    def open_github():
        params = {"title": title.text()[:200], "body": body.toPlainText()}
        url = ISSUES_URL + "?" + urlencode(params)
        if len(url.encode()) > _URL_LIMIT:
            QApplication.clipboard().setText(body.toPlainText())
            QMessageBox.information(dialog, "Report copied", "The full report was copied. Paste it into the opened form.")
            url = ISSUES_URL + "?" + urlencode({"title": params["title"]})
        if not QDesktopServices.openUrl(QUrl(url)):
            QMessageBox.warning(dialog, "Could not open", "No browser opened. Copy the report instead.")

    row = QHBoxLayout()
    github = QPushButton("Open GitHub report", dialog)
    github.clicked.connect(open_github)
    row.addWidget(github)
    copy = QPushButton("Copy report", dialog)
    copy.clicked.connect(lambda: QApplication.clipboard().setText(body.toPlainText()))
    row.addWidget(copy)
    layout.addLayout(row)
    dialog.open()
    parent.window().report_dialog = dialog
    return dialog
