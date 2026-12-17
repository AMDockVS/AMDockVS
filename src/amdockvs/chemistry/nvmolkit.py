"""Optional isolated PAINS accelerator, usable on local and Ray workers."""
from __future__ import annotations

from dataclasses import replace
import logging
from pathlib import Path
import subprocess

import pyarrow as pa
from ms_env import HostError

from amdockvs.core.paths import tools_home
from amdockvs.integrations.envs import tool_spec


log = logging.getLogger(__name__)
_RUNNER = Path(__file__).with_name("tools") / "nvmolkit_runner.py"
GPU_BATCH = 1024
_GPU_QUERY = ("nvidia-smi", "--query-gpu=compute_cap,driver_version", "--format=csv,noheader")


def compatible(host=None) -> bool:
    try:
        output = (host.run(" ".join(_GPU_QUERY), timeout=8) if host is not None
                  else subprocess.check_output(_GPU_QUERY, stderr=subprocess.DEVNULL, timeout=8))
        cards = [(cap.strip(), driver.strip()) for cap, driver in
                 (line.split(",", 1) for line in output.decode().splitlines())]
        return any(tuple(map(int, cap.split("."))) >= (7, 0)
                   and tuple(map(int, driver.split("."))) >= (560, 28) for cap, driver in cards)
    except (OSError, ValueError, subprocess.SubprocessError, HostError):
        return False


def recipe(runtime=None):
    tool = tool_spec("nvmolkit").recipe(str(tools_home(runtime)))
    if tool.platform != "linux-64" or not compatible():
        return replace(tool, unsupported="requires Linux x86-64 and a compatible NVIDIA CUDA device")
    return tool


def command(runner: str | Path = _RUNNER):
    """How to run `runner` (the PAINS one by default) in the nvMolKit environment, or None."""
    tool = tool_spec("nvmolkit").recipe(str(tools_home()))
    python = Path(tool.prefix) / "bin" / "python"
    return [str(python), "-I", str(runner)] if python.is_file() else None


def probe() -> bool:
    argv = command()
    if not argv:
        return False
    try:
        return subprocess.run([*argv, "--probe"], capture_output=True, timeout=25).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def pains_alerts(graphs):
    """Return aligned PAINS lists, or None so the caller can run the same batch on CPU."""
    argv = command()
    if not argv:
        return None
    try:
        from ms_flow.strata import pack_table, unpack_table

        inputs = pa.table({"graph": graphs}, schema=pa.schema([("graph", pa.binary())]))
        result = subprocess.run(argv, input=pack_table(inputs, max_chunksize=GPU_BATCH), capture_output=True,
                                check=True, timeout=180)
        alerts = unpack_table(result.stdout)["alerts"].to_pylist()
        if len(alerts) != len(graphs) or any(row is None for row in alerts):
            raise ValueError("nvMolKit did not return an alert list for every molecule")
        return alerts
    except (OSError, subprocess.SubprocessError, pa.ArrowException, KeyError, ValueError) as exc:
        log.warning("nvMolKit batch failed; using RDKit on CPU: %s", exc)
        return None
