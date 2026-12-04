"""What another machine needs to run the jobs of AMDockVS: the environment this one runs in
and the programs the jobs call. All of it goes under the AMDockVS home of that machine."""
from __future__ import annotations

import time
from typing import Callable

from ms_env import READY, Host, Recipe, app_recipe, ensure, locate

from amdockvs.chemistry.nvmolkit import compatible as nvmolkit_compatible
from amdockvs.core.home import amdock_home
from amdockvs.integrations.envs import tool_spec
from amdockvs.integrations.registry import MANAGED_TOOLS

# The app without its extras: receptor preparation (OpenMM), QSAR, P2Rank and BitBIRCH run here.
# ms_components and ms_contactmap go only as their own code: the settings of the app import their
# defaults (monitor, themes, diagram style), never their widgets.
_PACKAGES = ("amdockvs", "ms_flow[ray]", "ms_components", "ms_contactmap", "ms_env")
_IMPORTS = ("ms_flow.runner", "amdockvs.docking.campaign")
# Only jobs run there: no GUI. PyPI's PyMOL wants a newer glibc than most clusters have (2.35).
# Biopython is what ms_contactmap reads structures with: interactions are found here, not there.
_HEADLESS = ("PySide6", "pymol-open-source", "pyqtgraph", "biopython")
# What Settings > Hosts > Check connection reads there: the environment the app prepares (under
# the home of the account, where `ssh` starts) and the versions that matter in it.
HOST_ENV = ".amdockvs/env"  # the `{home}/env` of `host_recipes`
HOST_PACKAGES = ("amdockvs", "ms_flow", "ms_env", "ms_components", "ms_contactmap", "rdkit", "vina", "meeko", "ray")
# What Settings > Hosts lets one tick for each host: the programs the jobs call (`HostConfig.install`).
HOST_PROGRAMS = tuple(tool.tool_id for tool in MANAGED_TOOLS if tool.recipe is not None and tool.on_hosts)


def host_recipes(host: Host, runtime=None, install: list[str] | None = None) -> list[Recipe]:
    """The environment of the app there, then the programs in `install`, or with None each
    program the jobs call that works here.

    Builds the wheels of what runs here from a checkout and runs each tool's check: not on the GUI thread.
    """
    # ponytail: `~/.amdockvs` there, whatever $AMDOCK_HOME says here; a setting per host when one needs another place.
    home = f"{host.home()}/.amdockvs"
    recipes = [
        app_recipe("amdockvs", _PACKAGES, _IMPORTS, prefix=f"{home}/env", tools_home=f"{home}/tools",
                   cache=amdock_home() / "cache" / "wheels", leave_out=_HEADLESS)
    ]
    platform = host.platform()
    for tool in MANAGED_TOOLS:
        if tool.tool_id in HOST_PROGRAMS and (tool.tool_id in install if install is not None
                                              else locate(tool.recipe(runtime))[0] == READY):
            if tool.tool_id == "nvmolkit" and (platform != "linux-64" or not nvmolkit_compatible(host)):
                continue
            recipes.append(tool_spec(tool.tool_id).recipe(f"{home}/tools", platform=platform))
    return recipes


def prepare_host(address: str, on_line: Callable[[str], None] = print, runtime=None,
                 busy: Callable[[], str] | None = None) -> str:
    """Give the machine `ssh` reaches at `address` what it needs to run the jobs of this app,
    making or updating only what is not as it is here. Returns the path of the environment there.

    Every recipe is checked at once (ms_env installs them one at a time); a line `[done/total] what`
    says how far it got, in steps, and what it is doing (`[0/0] …`: nothing to count yet). Blocks, for minutes the first time. Raises what the first
    recipe that failed raised: one of them is that something there would be changed while
    `busy` says jobs run from it.
    """
    on_line(f"[0/0] {address}: reading what runs here")  # building its wheels takes seconds
    host = Host(address)
    kept = runtime.workspace.settings_manager.settings.hosts.values() if runtime is not None else ()
    install = next((getattr(kept_host, "install", None) for kept_host in kept if kept_host.address == address), None)
    recipes = host_recipes(host, runtime, install)
    installs = [ensure(recipe, host, busy) for recipe in recipes]
    said, shown = [0] * len(installs), None
    while True:
        ended = all(each.future.done() for each in installs)  # asked first: what they printed before ending is not lost
        for index, each in enumerate(installs):
            lines = each.lines[said[index]:]
            said[index] += len(lines)
            for line in lines:
                on_line(line)
        doing = next((each.step for each in installs if each.step), f"{address}: " + ("ready" if ended else "checking"))
        progress = (sum(each.done for each in installs), sum(each.total for each in installs), doing)
        if progress != shown:
            shown = progress
            on_line("[{}/{}] {}".format(*progress))
        if ended:
            break
        time.sleep(0.5)
    for each in installs:
        each.future.result()
    return recipes[0].prefix


__all__ = ["HOST_ENV", "HOST_PACKAGES", "HOST_PROGRAMS", "host_recipes", "prepare_host"]
