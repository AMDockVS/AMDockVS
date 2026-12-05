"""The saved filter verdicts and the descriptors calculated to reach them."""
from __future__ import annotations

import json
from contextlib import closing, contextmanager

import pyarrow as pa
import pyarrow.compute as pc

from amdockvs.core.payloads import molecule_payload_id
from amdockvs.core.record_fields import BASIC_DESCRIPTOR_FIELDS
from amdockvs.project.ipc_scan import ShardLookup
from amdockvs.project.strata_store import MOLECULE_STATE_SCHEMA


OUTCOMES = "outcomes.arrows"
_PROPERTIES = pa.struct([MOLECULE_STATE_SCHEMA.field(name)
                         for name in ("n_atoms", *BASIC_DESCRIPTOR_FIELDS, "pains_matches_json")])
OUTCOME_SCHEMA = pa.schema([("id", pa.int64()), ("verdict", pa.int8()),
                            ("payload", pa.int64()), ("properties", _PROPERTIES)])
PREPARED_SCHEMA = OUTCOME_SCHEMA.append(pa.field("graph", pa.binary()))


def outcome_table(results, computed, deferred=None):
    ids, verdicts, payloads, properties = [], [], [], []
    graphs = []
    for mid, verdict, *rest in results:
        payload, values = computed.get(mid, (None, None))
        graph = None
        if deferred is not None and mid in deferred:
            payload, graph = deferred[mid]
            verdict = rest[-1] if rest else -2  # A row removed by the updated scope has no verdict.
        if verdict != -1 or values is not None or graph is not None:
            ids.append(mid)
            verdicts.append(verdict)
            payloads.append(payload)
            properties.append(values)
            if deferred is not None:
                graphs.append(graph)
    if deferred is not None:
        return pa.Table.from_arrays([ids, verdicts, payloads, properties, graphs], schema=PREPARED_SCHEMA)
    return pa.Table.from_arrays([ids, verdicts, payloads, properties], schema=OUTCOME_SCHEMA)


def _current_payloads(batch):
    return dict(zip(batch["id"].to_pylist(), map(molecule_payload_id,
                                               batch.select(["current_payload_id", "stored_payload_id"]).to_pylist())))


def calculated_values(rows, batch):
    """``{id: computed values}`` of outcome ``rows`` whose structure is still the one in ``batch``."""
    rows = rows.filter(pc.is_valid(rows["properties"]))
    if not rows.num_rows:
        return {}
    current = _current_payloads(batch)
    return {mid: {name: value for name, value in values.items() if value is not None}
            for mid, payload, values in zip(*(rows[name].to_pylist() for name in ("id", "payload", "properties")))
            if mid in current and current[mid] == payload}


class _IPCPreview(ShardLookup):
    def ids(self, ids, verdict):
        rows = self.lookup(ids)
        keep = pc.is_valid(rows["properties"]) if verdict is None else pc.equal(rows["verdict"], verdict)
        return rows["id"].filter(keep)

    def calculated(self, batch):
        return calculated_values(self.lookup(batch["id"]), batch)


class _LegacyPreview:
    def __init__(self, db, verdict):
        self.db = db
        self.table = {None: "computed", 0: "failed", 1: "passed"}[verdict]

    def overlaps(self, low, high):
        return self.db.execute(f"SELECT 1 FROM {self.table} WHERE id BETWEEN ? AND ? LIMIT 1",
                               (low, high)).fetchone() is not None

    def ids(self, ids, verdict):
        table = {None: "computed", 0: "failed", 1: "passed"}[verdict]
        rows = self.db.execute(f"SELECT {table}.id FROM json_each(?) JOIN {table} ON {table}.id=value",
                               (json.dumps(ids.to_pylist()),))
        return pa.array([mid for mid, in rows], type=pa.int64())

    def calculated(self, batch):
        current = _current_payloads(batch)
        return {mid: json.loads(values) for mid, payload, values in self.db.execute(
            "SELECT computed.id, computed.payload, computed.properties FROM json_each(?)"
            " JOIN computed ON computed.id=value", (json.dumps(list(current)),),
        ) if current[mid] == payload}


@contextmanager
def open_preview_index(path, *, verdict=None):
    if path.suffix == ".db":
        import sqlite3

        with closing(sqlite3.connect(f"{path.resolve().as_uri()}?mode=ro", uri=True)) as db:
            yield _LegacyPreview(db, verdict)
    else:
        count = {None: "computed", 0: "nonmatched", 1: "matched"}[verdict]
        yield _IPCPreview(path, include=lambda meta: meta[count] > 0)
