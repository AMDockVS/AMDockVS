"""Worker side of undoing a cut: no SQL, no Qt."""
from __future__ import annotations

from amdockvs.core.jobs import task


@task(name="amdock_undo_molecule_cut_batch", executor="thread")
def reinclude_molecules(payload: dict) -> dict:
    """Nothing to write: the job re-included the molecules when it planned this chunk."""
    return {"molecules": []}
