"""Docking runner registry and Molsuite chunk dispatcher."""
from __future__ import annotations

import itertools
from typing import Any, Callable

from amdockvs.core.worker_io import project_root_from_output_dir
from amdockvs.core.paths import set_default_project_root

DockRunner = Callable[[dict[str, Any]], list[dict[str, Any]]]

DOCK_RUNNERS: dict[str, DockRunner] = {}
_BUILTINS = ("vina", "adgpu", "gnina", "qvina", "unidock")


def register_dock_runner(engine: str, runner: DockRunner, *, replace: bool = False) -> None:
    key = str(engine or "").strip().lower()
    if not key:
        raise ValueError("A docking runner requires a non-empty engine key.")
    if not callable(runner):
        raise TypeError("A docking runner must be callable.")
    if key in DOCK_RUNNERS and not replace:
        raise ValueError(f"Docking runner '{key}' is already registered.")
    DOCK_RUNNERS[key] = runner


def register_docking_engine(program, runner: DockRunner, *, replace: bool = False) -> None:
    """Register one complete extension: program metadata plus its chunk runner."""
    from amdockvs.docking.engines.programs import list_docking_programs, register_docking_program

    program_key = str(program.key or "").strip().lower()
    runner_key = str(program.docking_engine or "").strip().lower()
    if not program_key or not runner_key:
        raise ValueError("A docking extension requires non-empty program and engine keys.")
    if not callable(runner):
        raise TypeError("A docking runner must be callable.")
    if not replace:
        if any(str(item.key).strip().lower() == program_key for item in list_docking_programs()):
            raise ValueError(f"Docking program '{program_key}' is already registered.")
        if runner_key in DOCK_RUNNERS:
            raise ValueError(f"Docking runner '{runner_key}' is already registered.")

    register_docking_program(program, replace=replace)
    register_dock_runner(runner_key, runner, replace=replace)


def load_builtin_docking_engines() -> None:
    """Load built-ins explicitly; importing an engine module has no side effects. A built-in
    already in `DOCK_RUNNERS` (or replaced there) stays as it is."""
    if all(name in DOCK_RUNNERS for name in _BUILTINS):
        return
    from amdockvs.docking.engines.adgpu import adgpu_dock_runner
    from amdockvs.docking.engines.vina import _vina_dock_runner
    from amdockvs.docking.engines.gnina import gnina_dock_runner
    from amdockvs.docking.engines.qvina import qvina_dock_runner
    from amdockvs.docking.engines.unidock import unidock_dock_runner

    for name, runner in zip(_BUILTINS, (_vina_dock_runner, adgpu_dock_runner, gnina_dock_runner,
                                        qvina_dock_runner, unidock_dock_runner)):
        DOCK_RUNNERS.setdefault(name, runner)


def run_docking_chunk(payload: dict, progress_cb=None) -> list[dict]:
    """Dock the pairs of one chunk. `progress_cb` takes the percentage of them that are done.

    The pairs being docked count by their share: an engine told `_pair_progress` says how many
    pairs past the ones it has reported it has docked (a fraction of one while it docks one pair,
    up to a batch's size while it docks a batch).

    ponytail: only the Vina and QuickVina binaries say how far they are (their progress line);
    Uni-Dock reports its pairs as each GPU batch ends; gnina and AutoDock-GPU tell nothing.
    """
    load_builtin_docking_engines()
    payload = dict(payload)
    pairs = len(payload.get("pairs") or ())
    if progress_cb is not None and pairs:
        told, done = payload.get("_pair_callback"), itertools.count(1)
        docked = 0

        def pair_done(rows: list[dict]) -> None:
            nonlocal docked
            if told is not None:
                told(rows)
            docked = next(done)
            progress_cb(100.0 * docked / pairs)

        payload["_pair_callback"] = pair_done
        payload["_pair_progress"] = lambda fraction: progress_cb(100.0 * (docked + fraction) / pairs)
    reserved = {
        "engine",
        "engine_config",
        "output_dir",
        "pairs",
        "protocol_metadata",
        "run_id",
        "_collect_rows",
        "_pair_callback",
        "_pair_progress",
    }
    for key, value in dict(payload.get("engine_config") or {}).items():
        if str(key) not in reserved:
            payload[str(key)] = value
    output_dir = str(payload.get("output_dir") or "").strip()
    # TODO: on a cluster without a shared disk, the output folder is the job's own (`out/0`), so the
    # project root below has no `.molsuite/config/amdockvs.toml` and a project-scoped engine path
    # (docking.<engine>.path) is not seen. What works there: $AMDOCK_<ENGINE> in the executor's
    # Setup, or the cluster's own global config. Pending:
    # - send the project-resolved path in the chunk as a plain string (the parent has the runtime);
    # - fail the pairs when a configured path is unusable instead of falling back to managed/PATH;
    # - record, with the results, the executable that ran (path + sha256).
    if output_dir:
        set_default_project_root(project_root_from_output_dir(output_dir))
    engine = str(payload.get("engine") or "vina").strip().lower()
    runner = DOCK_RUNNERS.get(engine)
    if runner is None:
        raise ValueError(
            f"No docking runner registered for engine '{engine}'. "
            f"Registered engines: {sorted(DOCK_RUNNERS)}."
        )
    return runner(payload)


__all__ = [
    "DOCK_RUNNERS",
    "DockRunner",
    "load_builtin_docking_engines",
    "register_dock_runner",
    "register_docking_engine",
    "run_docking_chunk",
]
