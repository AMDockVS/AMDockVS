"""Report a problem never publishes by itself and leaves local paths and messages out."""
import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QPlainTextEdit, QPushButton, QWidget

from amdockvs.ui.shell import report
from amdockvs.ui.shell.notifications import ERROR, Notification, NotificationLog


@pytest.fixture
def owner():
    app = QApplication.instance() or QApplication([])
    widget = QWidget()
    yield widget
    for top in QApplication.topLevelWidgets():
        top.close()
    app.processEvents()


def test_report_opens_prefilled_github_without_sending(owner, monkeypatch):
    opened = []
    monkeypatch.setattr(report.QDesktopServices, "openUrl", lambda url: opened.append(url.toString()) or True)
    details = ('Traceback (most recent call last):\n'
               '  File "/home/u/env/site-packages/amdockvs/docking/api.py", line 12, in run\n'
               'ValueError: /private/path/secret.sdf')
    dialog = report.open_report(owner, details)
    text = dialog.findChild(QPlainTextEdit).toPlainText()
    assert opened == []
    assert "secret.sdf" not in text and "/home/u" not in text
    assert "amdockvs/docking/api.py: 12" in text
    next(b for b in dialog.findChildren(QPushButton) if "GitHub" in b.text()).click()
    assert len(opened) == 1 and opened[0].startswith(report.ISSUES_URL + "?")


def test_error_entry_offers_report(owner, monkeypatch):
    opened = []
    monkeypatch.setattr(report, "open_report", lambda parent, details: opened.append(details))
    log = NotificationLog([Notification("Error", level=ERROR, details="details")], owner)
    log.setWindowFlags(Qt.Popup)
    log._show_entry(log._list.item(0))
    next(b for b in log.entry_dialog.buttons() if b.text() == "Report…").click()
    assert opened == ["details"]
