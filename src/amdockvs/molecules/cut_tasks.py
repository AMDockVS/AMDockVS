"""Worker side of undoing a cut: no SQL, no Qt."""
from __future__ import annotations

from amdockvs.core.jobs import task


@task(name="amdock_undo_molecule_cut_batch", executor="thread")
def reinclude_molecules(payload: dict) -> dict:
    """State rows that re-include ``payload["ids"]``; the job's sink upserts them."""
    return {"molecules": [{"id": i, "excluded": False, "exclusion_reason": ""} for i in payload["ids"]]}
