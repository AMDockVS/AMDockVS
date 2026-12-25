"""Drives a tool's ActionBar from the monitor bridge for the jobs one Run submitted."""

from __future__ import annotations

from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import QMenu, QMessageBox, QWidget

from ms_components.tool_panel import ActionBar, format_count

from amdockvs.core.jobs import STATUS as JOB_STATUS


class JobFollower(QObject):
    """One Run = ``[(stage, job_id), ...]`` in execution order (a chain waits on ``depends_on``).
    A stage may carry its own unit as a third item: ``(stage, job_id, unit)``.

    The bar shows the running job, else the first unfinished one; it finishes once every job
    is terminal. MolSuite cancels a failed job's dependents, so a chain always terminates.
    """

    finished = Signal(str)  # overall outcome: completed / failed / canceled
    stage_finished = Signal(str, str)  # tracked job id, normalized outcome

    def __init__(self, host: QWidget, bar: ActionBar, *, noun: str, unit: str = "batches") -> None:
        """``host`` owns the follower and provides ``runtime`` (cancel) and the window (bridge)."""
        super().__init__(host)
        self._host = host
        self.bar = bar
        self.noun = noun
        self.unit = unit
        self._stages: list[tuple[str, str]] = []
        self._units: dict[str, str] = {}
        self._states: dict[str, object] = {}
        self._outcomes: dict[str, str] = {}
        self._skipped: set[str] = set()  # stages canceled alone: the rest went on without them
        self._connected = False
        bar.cancel_requested.connect(self.cancel)
        bar.details_requested.connect(self._open_jobs_monitor)

    @property
    def job_ids(self) -> list[str]:
        return [job_id for _stage, job_id in self._stages]

    def follow(self, stages: list[tuple], *, unit: str | None = None) -> None:
        self._connect()
        self._stages = [(str(stage[0]), str(stage[1])) for stage in stages]
        self._units = {str(stage[1]): str(stage[2]) for stage in stages if len(stage) > 2}
        self._states, self._outcomes, self._skipped = {}, {}, set()
        self.unit = unit or self.unit
        self.bar.start("Queued", self._step_text(0))
        bridge = getattr(self._host.window(), "monitor_bridge", None)
        snapshot = getattr(bridge, "current_snapshot", None)
        for state in getattr(snapshot, "jobs", ()):
            if state.is_terminal:
                self.on_finished(str(state.job_id), state.status)
            else:
                self.on_upserted(str(state.job_id), state)

    def on_upserted(self, job_id: str, state) -> None:
        job_id = str(job_id)
        if job_id not in self.job_ids or job_id in self._outcomes or state.is_terminal:
            return  # the terminal state arrives through on_finished
        self._states[job_id] = state
        self._render()

    def on_finished(self, job_id: str, status: str) -> None:
        job_id = str(job_id)
        if job_id not in self.job_ids or job_id in self._outcomes:
            return
        status = str(status or "").strip().lower()
        self._outcomes[job_id] = JOB_STATUS.get(status, status)
        self.stage_finished.emit(job_id, self._outcomes[job_id])
        if len(self._outcomes) < len(self._stages):
            self._render()
            return
        outcomes = {status for job_id, status in self._outcomes.items() if job_id not in self._skipped}
        status = next((s for s in ("failed", "canceled") if s in outcomes), "completed")
        headline = {"completed": f"{self.noun} completed", "canceled": f"{self.noun} cancelled"}.get(
            status, f"{self.noun} {status}"
        )
        self.bar.finish(headline, "Open Jobs for the log" if status == "failed" else "", failures=self._failures())
        self._stages = []
        self.bar.cancel_button.setMenu(None)
        self.finished.emit(status)

    def cancel(self) -> None:
        self._cancel([job_id for job_id in self.job_ids if job_id not in self._outcomes])

    def cancel_only(self, job_id: str) -> None:
        """Cancel one stage; the later ones stop waiting for it and run on what it did."""
        self._skipped.add(job_id)
        self._cancel([job_id], keep_dependents=True)

    def _cancel(self, job_ids: list[str], **options) -> None:
        self.bar.cancel_button.setMenu(None)
        try:
            for job_id in job_ids:
                self._host.runtime.cancel_job(job_id, **options)
        except Exception as exc:  # noqa: BLE001 - the jobs keep running; let the user retry
            self.bar.cancel_button.setEnabled(True)
            QMessageBox.warning(self._host, f"Cancel {self.noun}", str(exc))

    def _render(self) -> None:
        pending = [(i, stage, job_id) for i, (stage, job_id) in enumerate(self._stages) if job_id not in self._outcomes]
        if not pending:
            return
        running = [item for item in pending if getattr(self._states.get(item[2]), "status", "") == "running"]
        index, stage, job_id = (running or pending)[0]
        self._set_cancel_menu(index, stage, job_id)
        state = self._states.get(job_id)
        if state is None or state.status != "running":
            self.bar.start("Queued", self._step_text(index) or "Waiting for earlier jobs or a free worker")
            return
        busy = int(state.chunks_running)
        detail = " · ".join(filter(None, (self._step_text(index), f"{format_count(busy)} running" if busy else "")))
        if int(getattr(state, "items_total", 0) or 0):  # the job counts what it works on (ligands): say that
            done, total, unit = int(state.items_done), int(state.items_total), state.items_unit or self.unit
        elif state.chunks_total == 1 and state.progress:
            done, total, unit = int(state.progress), 100, "%"
        else:
            done, total, unit = int(state.chunks_done), int(state.chunks_total) or None, self._units.get(job_id, self.unit)
        self.bar.set_progress(done, total, stage=stage, unit=unit, failures=self._failures(), detail=detail)

    def _set_cancel_menu(self, index: int, stage: str, job_id: str) -> None:
        """With later stages waiting, Cancel offers to cancel this one alone."""
        button = self.bar.cancel_button
        later = [s for s, j in self._stages[index + 1:] if j not in self._outcomes and j not in self._skipped]
        if not later or job_id in self._skipped or not button.isEnabled():
            button.setMenu(None)
            return
        if button.menu() is not None and button.menu().property("job_id") == job_id:
            return
        menu = QMenu(button)
        menu.setProperty("job_id", job_id)
        menu.addAction(f"Cancel all {len(later) + 1} steps", lambda: (button.setEnabled(False), self.cancel()))
        menu.addAction(f"Cancel only {stage}: {' · '.join(dict.fromkeys(later))} go on with what it did",
                       lambda: self.cancel_only(job_id))
        button.setMenu(menu)

    def _step_text(self, index: int) -> str:
        return f"step {index + 1} of {len(self._stages)}" if len(self._stages) > 1 else ""

    def _failures(self) -> int:
        return sum(int(getattr(state, "chunks_failed", 0)) for state in self._states.values())

    def _connect(self) -> None:
        bridge = getattr(self._host.window(), "monitor_bridge", None)
        if self._connected or bridge is None:
            return
        bridge.job_upserted.connect(self.on_upserted)
        bridge.job_finished.connect(self.on_finished)
        self._connected = True

    def _open_jobs_monitor(self) -> None:
        opener = getattr(self._host.window(), "open_jobs_monitor", None)
        if callable(opener):
            opener()
