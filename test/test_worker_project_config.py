"""A worker has no runtime: the project layer of the settings reaches it through the default
project root its task sets. A project-scoped engine path used to be read as global-only, so the
run silently used the managed install."""
from __future__ import annotations

from pathlib import Path

import pytest

from amdockvs.core.configuration import app_config
from amdockvs.core.paths import get_default_project_root, set_default_project_root
from amdockvs.docking.engines import registry
from amdockvs.docking.engines.adgpu import adgpu_recipe
from amdockvs.docking.engines.gnina import gnina_recipe
from amdockvs.docking.engines.unidock import unidock_recipe


@pytest.fixture
def project(tmp_path, monkeypatch):
    monkeypatch.setenv("AMDOCK_HOME", str(tmp_path / "home"))
    for name in ("AMDOCK_UNIDOCK", "AMDOCK_ADGPU", "AMDOCK_GNINA"):
        monkeypatch.delenv(name, raising=False)
    root = tmp_path / "project"
    config = root / ".molsuite" / "config" / "amdockvs.toml"
    config.parent.mkdir(parents=True)
    config.write_text(
        '[docking.unidock]\npath = "/opt/custom/unidock"\n'
        '[docking.adgpu]\npath = "/opt/custom/adgpu"\n'
        '[docking.gnina]\npath = "/opt/custom/gnina"\n',
        encoding="utf-8",
    )
    previous = get_default_project_root()
    yield root
    set_default_project_root(previous)


def test_runtime_less_read_sees_the_project_layer(project):
    set_default_project_root(None)
    assert app_config().docking.unidock.path != "/opt/custom/unidock"
    set_default_project_root(project)
    assert app_config().docking.unidock.path == "/opt/custom/unidock"


@pytest.mark.parametrize("recipe, path", [
    (unidock_recipe, "/opt/custom/unidock"),
    (adgpu_recipe, "/opt/custom/adgpu"),
    (gnina_recipe, "/opt/custom/gnina"),
])
def test_engine_recipe_tries_the_project_path_first(project, recipe, path):
    set_default_project_root(project)
    assert recipe().candidates[0] == str(Path(path).resolve())


def test_docking_chunk_resolves_against_its_project(project, monkeypatch):
    """The dispatcher sets the root from the chunk's output folder, before the runner reads."""
    set_default_project_root(None)
    seen = []
    monkeypatch.setitem(registry.DOCK_RUNNERS, "probe", lambda payload: seen.append(unidock_recipe()) or [])
    registry.run_docking_chunk({"engine": "probe", "pairs": [], "output_dir": str(project / "docking" / "run1")})
    assert seen[0].candidates[0] == str(Path("/opt/custom/unidock").resolve())


def test_closing_a_project_drops_its_layer(project, tmp_path):
    from amdockvs.runtime import AMDockVSRuntime

    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="closing", folder=tmp_path / "closing", description="")
        assert get_default_project_root() == (tmp_path / "closing").resolve()
        runtime.close_project()
        assert get_default_project_root() is None
    finally:
        runtime.shutdown()
