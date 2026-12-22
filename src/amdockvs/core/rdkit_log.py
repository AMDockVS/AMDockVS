"""RDKit's messages go to a file, each with the molecule it was about, not to the console.

RDKit writes from C++ straight to stderr, and the message only names what C++ saw (a SMILES,
atom indices), not which molecule of the library it was. `install()` sends them to the Python
logger ``rdkit`` instead (RDKit calls it in the same thread, synchronously), and `about(label)`
says which molecule the code of this thread works on, so each line carries it:

    [2026-12-21 10:02:11,512] ERROR (lib.smi#4211) SMILES Parse Error: unclosed ring ...

ponytail: RDKit's own threads (MultithreadedSDMolSupplier) carry no label; their lines go
untagged.
"""
from __future__ import annotations

import contextvars
import logging
import os
from logging.handlers import WatchedFileHandler
from pathlib import Path

MAX_BYTES = 10 * 1024 * 1024
_current: contextvars.ContextVar[str | None] = contextvars.ContextVar("rdkit_molecule", default=None)
_installed = False


def log_path() -> Path:
    from amdockvs.core.home import amdock_home

    return amdock_home() / "logs" / "rdkit.log"


class _Tag(logging.Filter):
    def filter(self, record: logging.LogRecord) -> bool:
        record.molecule = _current.get() or "-"
        return True


def install(*, rotate: bool = False) -> None:
    """Once per process. `rotate` (the application at start) moves a big file aside first;
    every process appends to the same file and follows it when it is moved."""
    global _installed
    if _installed:
        return
    _installed = True
    import rdkit
    from rdkit import rdBase

    path = log_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    if rotate and path.exists() and path.stat().st_size > MAX_BYTES:
        os.replace(path, path.with_name(path.name + ".1"))
    handler = WatchedFileHandler(path)
    handler.setFormatter(logging.Formatter("[{asctime}] {levelname} ({molecule}) {message}", style="{"))
    handler.addFilter(_Tag())
    logger = logging.getLogger("rdkit")
    logger.removeHandler(rdkit.log_handler)  # RDKit's own: stderr
    logger.addHandler(handler)
    logger.propagate = False
    rdBase.LogToPythonLogger()


def about(label) -> None:
    """The molecule this thread's RDKit calls are about from now on (None: none)."""
    if label is not None and not _installed:
        install()
    _current.set(None if label is None else str(label))


def label_of(mol) -> str | None:
    """The id an RDKit molecule carries (``_AMDockID``, else its name)."""
    for key in ("_AMDockID", "_Name"):
        if mol is not None and mol.HasProp(key) and mol.GetProp(key):
            return mol.GetProp(key)
    return None


__all__ = ["about", "install", "label_of", "log_path"]
