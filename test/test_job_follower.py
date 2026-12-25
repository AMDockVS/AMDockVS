from __future__ import annotations

from types import SimpleNamespace

import pytest

pytest.importorskip("PySide6")

from PySide6.QtWidgets import QApplication, QWidget

from ms_components.tool_panel import ActionBar

from amdockvs.ui.common.job_follower import JobFollower


def test_a_stage_canceled_alone_lets_the_rest_finish_the_run():
    QApplication.instance() or QApplication([])
    host = QWidget()
    calls = []
    host.runtime = SimpleNamespace(cancel_job=lambda job_id, **kw: calls.append((job_id, kw)))
    follower = JobFollower(host, ActionBar(host), noun="Ligand preparation")
    outcomes = []
    follower.finished.connect(outcomes.append)
    follower.follow([("3D generation", "gen"), ("Ligand preparation", "prep")])
    follower.on_upserted("gen", SimpleNamespace(status="running", is_terminal=False, chunks_running=1,
                                                chunks_done=3, chunks_total=9, chunks_failed=0, items_total=0))
    menu = follower.bar.cancel_button.menu()
    assert menu is not None and "Ligand preparation go on" in menu.actions()[1].text()
    menu.actions()[1].trigger()
    assert calls == [("gen", {"keep_dependents": True})] and follower.bar.cancel_button.menu() is None
    follower.on_finished("gen", "canceled")
    follower.on_finished("prep", "completed")
    assert outcomes == ["completed"]  # the canceled 3D was skipped, not the run's outcome
