"""The native Ligands tab follows every docking scope."""
import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pytest

from amdockvs.runtime import AMDockVSRuntime  # noqa: F401  (pydantic before PySide6)

pytest.importorskip("PySide6")

from amdockvs.ui.tools.docking.scope_panel import ScopePanel
from amdockvs.ui.view_ids import LIGANDS_VIEW_ID


class _Panel(ScopePanel):
    def __init__(self, mode, run_kind):
        self.runtime = SimpleNamespace(has_shards=lambda: mode == "htpvs")
        self._kind = run_kind

    def _run_kind(self):
        return self._kind


@pytest.mark.parametrize(
    "mode, run_kind, sharded",
    [
        ("htpvs", "docking", True),
        ("htpvs", "redocking", False),
        ("vs", "docking", False),
        ("vs", "redocking", False),
    ],
)
def test_ligand_table_follows_experiment_and_library(mode, run_kind, sharded):
    panel = _Panel(mode, run_kind)
    assert panel._ligand_view_id() == LIGANDS_VIEW_ID
    assert panel._ligand_scope_is_sharded() is sharded


def test_a_sharded_project_can_dock_its_rows():
    """htpvs: the "Ligands from" boxes may pick rows, or both; shards don't make those rows reference."""
    panel = _Panel("htpvs", "docking")
    panel.ligand_sources = SimpleNamespace(sources=lambda: {"rows"})
    assert panel._ligand_view_id() == LIGANDS_VIEW_ID
    panel.ligand_sources = SimpleNamespace(sources=lambda: {"rows", "shards"})
    assert panel._ligand_sources() == {"rows", "shards"}  # on every step, not only Ligands
    assert not panel._ligand_scope_is_sharded()
    assert panel._ligand_usage_class("docking") == "general"
    assert panel._ligand_usage_class("redocking") == "reference"


def test_no_project_no_shards():
    """`runtime.has_shards()` blows up with no project open; the step must not."""
    panel = _Panel(None, "docking")
    panel.runtime = SimpleNamespace()  # no `.has_shards` at all
    assert panel._library_is_sharded() is False
