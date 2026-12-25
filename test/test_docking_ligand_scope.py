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
    def __init__(self, run_kind):
        self.runtime = SimpleNamespace()
        self._kind = run_kind

    def _run_kind(self):
        return self._kind


@pytest.mark.parametrize("run_kind", ["docking", "redocking"])
def test_ligand_table_follows_every_experiment(run_kind):
    assert _Panel(run_kind)._ligand_view_id() == LIGANDS_VIEW_ID


def test_docking_screens_the_library_and_redocking_the_cocrystals():
    panel = _Panel("docking")
    assert panel._ligand_usage_class("docking") == "general"
    assert panel._ligand_usage_class("redocking") == "reference"
