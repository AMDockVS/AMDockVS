"""Molecule exclusions and set membership, kept as ms_flow id bitsets over molecule ids.

An exclusion is an ms_flow cut on scope 0 (molecule ids) with its reason in the cut's metadata:
undoing one deactivates the cut, bringing molecules back rewrites only the cuts that hold them.
``excluded``, ``exclusion_reason`` and ``in_set`` are never stored per molecule: reads derive them
here from the active cuts and the sets.
"""
from __future__ import annotations

import json
from contextlib import contextmanager
from contextvars import ContextVar
from typing import Iterable

import numpy as np
import pyarrow as pa

from ms_flow.core.data import exclusions
from ms_flow.strata import IdSet

SCOPE = 0  # molecule ids
MARK_FIELDS = frozenset(("excluded", "exclusion_reason", "in_set"))
_SETS: dict = {}  # (project root, active set artifacts) -> union of their members
_JOB: ContextVar[str] = ContextVar("amdock_cutting_job", default="")


@contextmanager
def cut_by(job_id: str):
    """Exclusions made inside belong to ``job_id`` and grow its one cut per reason: a job that
    excludes per chunk leaves one file per reason, not one per chunk."""
    token = _JOB.set(str(job_id or ""))
    try:
        yield
    finally:
        _JOB.reset(token)


def _bits(ids) -> IdSet:
    return ids if isinstance(ids, IdSet) else IdSet.from_ids(np.fromiter((int(i) for i in ids), dtype=np.int64))


def exclude(project_db, ids, reason: str) -> int:
    """Leave ``ids`` out with ``reason`` as one cut; how many."""
    bits = _bits(ids)
    if not bits:
        return 0
    job = _JOB.get()
    exclusions.exclude(project_db, {SCOPE: bits}, reason=str(reason or ""), refresh=False,
                       producer_job_id=job, grow=bool(job))
    return len(bits)


def include(project_db, ids) -> int:
    """Bring ``ids`` back from whichever cuts hold them; how many came back."""
    return exclusions.restore(project_db, {SCOPE: _bits(ids)}, refresh=False)


def cuts(project_db) -> list[tuple[int, str, IdSet]]:
    """Active molecule cuts, newest first: (cut id, reason, ids)."""
    return [(cut, str(meta.get("reason") or ""), sets[SCOPE])
            for cut, meta, sets in exclusions.active_exclusions(project_db).parts if SCOPE in sets]


def excluded(project_db) -> IdSet:
    return exclusions.active_exclusions(project_db).ids(SCOPE)


def by_reason(project_db) -> dict[str, IdSet]:
    """Excluded molecules by the reason they show (their newest cut's)."""
    out: dict[str, IdSet] = {}
    seen = IdSet()
    for _cut, why, ids in cuts(project_db):
        own = ids - seen
        if own:
            out[why] = out[why] | own if why in out else own
        seen = seen | ids
    return out


def cut_counts(project_db) -> list[tuple[str, int]]:
    """Excluded molecules by reason, largest first: a reason is a cut to undo."""
    return sorted(((why, len(ids)) for why, ids in by_reason(project_db).items()), key=lambda item: (-item[1], item[0]))


def undo(project_db, reason: str) -> int:
    """Re-include every molecule showing ``reason``, whatever other cut also holds it; how many."""
    ids = by_reason(project_db).get(reason)
    return include(project_db, ids) if ids else 0


def members(project_db) -> IdSet:
    """Every molecule some set holds."""
    from ms_flow.artifacts import ArtifactRegistry
    from ms_flow.core.data.overlays import ACTIVE, ENTITY_SET_KIND
    from ms_flow.strata import read_entity_set_bits

    rows = [row for row in ArtifactRegistry(project_db).find(entity_kind=ENTITY_SET_KIND, status=ACTIVE)
            if str(row.artifact_kind).startswith("set:")]
    key = (str(exclusions._root(project_db)), tuple(sorted(int(row.id) for row in rows)))
    if key not in _SETS:
        out = IdSet()
        for row in rows:
            out = out | read_entity_set_bits(project_db, str(row.artifact_kind))
        _SETS.clear()  # ponytail: one project's union kept
        _SETS[key] = out
    return _SETS[key]


class Marks:
    """The active cuts and set members, read once, applied to many batches."""

    def __init__(self, project_db, fields: Iterable[str]):
        fields = set(fields)
        self.cuts = cuts(project_db) if fields & {"excluded", "exclusion_reason"} else []
        self.excluded = excluded(project_db) if "excluded" in fields else None
        self.members = members(project_db) if "in_set" in fields else None
        self.reasons = "exclusion_reason" in fields

    def hides(self, entry) -> bool:
        """Whether the cuts hide every row of a container shard (an index entry): it need not be read."""
        if not self.excluded:
            return False
        meta = json.loads(entry["meta"] or "{}")
        n = int(entry["n_records"])
        if "first_id" not in meta or entry["n_dropped"] or meta["last_id"] - meta["first_id"] + 1 != n:
            return False  # ids not dense: which rows a cut names is not known without reading
        return self.excluded.count(meta["first_id"], meta["last_id"] + 1) == n

    def apply(self, data: dict) -> None:
        """Set the mark columns of ``data`` (column name -> array, with ``id``) in place."""
        ids = np.asarray(data["id"].to_numpy(zero_copy_only=False), dtype=np.int64)
        if self.excluded is not None:
            data["excluded"] = pa.array(self.excluded.contains(ids))
        if self.members is not None:
            data["in_set"] = pa.array(self.members.contains(ids))
        if self.reasons:
            reason = np.full(len(ids), "", dtype=object)
            for _cut, why, bits in reversed(self.cuts):  # newest last: it wins
                reason[bits.contains(ids)] = why
            data["exclusion_reason"] = pa.array(reason, type=pa.string())
