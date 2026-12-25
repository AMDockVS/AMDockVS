from __future__ import annotations

from PySide6.QtWidgets import QDialog, QVBoxLayout, QWidget

from ms_components.ms_monitor import MolSuiteMonitorBridge, MolSuiteMonitorWidget

from amdockvs.core.configuration import app_config


class JobsDialog(QDialog):
    """The Jobs monitor as its own non-modal window.

    A tab or dock had to share space with the tables and PyMOL and squeezed one of them; the
    tools already show their own progress, so the full monitor is opened on demand. Built once
    and only hidden on close, so reopening it is instant and focuses active work.
    """

    def __init__(self, *, bridge: MolSuiteMonitorBridge, runtime, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._runtime = runtime
        self.setWindowTitle("Jobs")
        self.setModal(False)
        self.resize(1440, 880)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.monitor_widget = MolSuiteMonitorWidget(bridge=bridge, parent=self)
        layout.addWidget(self.monitor_widget)

    def apply_settings(self) -> None:
        self.monitor_widget.set_charts(app_config(self._runtime).monitor.charts)
