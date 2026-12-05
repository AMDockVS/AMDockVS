"""The API runs headless: no module outside the UI may load Qt when imported."""
import pkgutil
import subprocess
import sys

import amdockvs

QT_ALLOWED = {
    "amdockvs.__main__": "starts the application.",
    "amdockvs.app": "the Qt application itself.",
    "amdockvs.docking.results.tables": "table configs of the results view, imported only by the UI "
                                       "(ms_table's package __init__ loads its widgets).",
}


def test_no_module_outside_the_ui_loads_qt():
    modules = [info.name for info in pkgutil.walk_packages(amdockvs.__path__, "amdockvs.")
               if not (info.name + ".").startswith("amdockvs.ui.") and info.name not in QT_ALLOWED]
    # One process: the first module whose imports bring Qt is the one reported.
    code = ("import importlib, sys\n"
            "for module in sys.argv[1:]:\n"
            "    importlib.import_module(module)\n"
            "    assert 'PySide6' not in sys.modules, f'{module} loads Qt'\n")
    result = subprocess.run([sys.executable, "-c", code, *modules], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr.strip().splitlines()[-1]
