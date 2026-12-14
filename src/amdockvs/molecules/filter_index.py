"""The saved filter verdicts and the descriptors calculated to reach them."""
from __future__ import annotations

from contextlib import contextmanager

import pyarrow as pa
import pyarrow.compute as pc

from ms_flow.strata import ShardLookup

from amdockvs.core.record_fields import BASIC_DESCRIPTOR_FIELDS
from amdockvs.project.strata_store import MOLECULE_STATE_SCHEMA


OUTCOMES = "outcomes.arrows"
_PROPERTIES = pa.struct([MOLECULE_STATE_SCHEMA.field(name)
                         for name in ("n_atoms", *BASIC_DESCRIPTOR_FIELDS, "pains_matches_json")])
OUTCOME_SCHEMA = pa.schema([("id", pa.int64()), ("verdict", pa.int8()),
                            ("payload", pa.int64()), ("properties", _PROPERTIES)])
PREPARED_SCHEMA = OUTCOME_SCHEMA.append(pa.field("graph", pa.binary()))


def outcome_table(results, computed, deferred=None):
    """The saved outcome of an evaluation table (``id``, ``verdict``, optional ``cheap``): the rows
    that got a verdict or had properties calculated. ``computed``: ``{id: (payload, values)}``;
    ``deferred``: ``{id: (payload, graph)}`` whose PAINS run later (their verdict is ``cheap``, -2
    when the scope no longer holds them)."""
    ids, verdict = results["id"], pc.cast(results["verdict"], pa.int8())
    touched = sorted(computed.keys() | (deferred or {}).keys())
    touched_ids = pa.array(touched, pa.int64())
    if deferred:
        cheap = (pc.cast(results["cheap"], pa.int8()) if "cheap" in results.column_names
                 else pa.scalar(-2, pa.int8()))
        verdict = pc.if_else(pc.is_in(ids, value_set=pa.array(list(deferred), pa.int64())), cheap, verdict)
    keep = pc.or_(pc.not_equal(verdict, -1), pc.is_in(ids, value_set=touched_ids))
    ids, verdict = ids.filter(keep), verdict.filter(keep)
    # The few calculated rows join by id: payload, properties (and graph) are null elsewhere.
    at = pc.index_in(ids, value_set=touched_ids)
    payloads = [deferred[mid][0] if deferred and mid in deferred else computed[mid][0] for mid in touched]
    properties = [computed[mid][1] if mid in computed else None for mid in touched]
    columns = [ids, verdict, pa.array(payloads, pa.int64()).take(at), pa.array(properties, _PROPERTIES).take(at)]
    if deferred is not None:
        graphs = [deferred[mid][1] if mid in deferred else None for mid in touched]
        return pa.Table.from_arrays([*columns, pa.array(graphs, pa.binary()).take(at)], schema=PREPARED_SCHEMA)
    return pa.Table.from_arrays(columns, schema=OUTCOME_SCHEMA)


def structure_versions(project, batch):
    """``{id: StructureStore.versions}`` of a molecule batch; None for an inline record (it never changes)."""
    from amdockvs.project.strata_store import StructureStore

    flags = pc.or_kleene(pc.fill_null(batch["has_stored"], False), pc.fill_null(batch["has_current"], False))
    held = batch["id"].filter(flags).to_pylist()
    versions = StructureStore(project).versions(held) if held else {}
    return {mid: versions.get(mid) for mid in batch["id"].to_pylist()}


class _IPCPreview(ShardLookup):
    def ids(self, ids, verdict):
        rows = self.lookup(ids)
        keep = pc.is_valid(rows["properties"]) if verdict is None else pc.equal(rows["verdict"], verdict)
        return rows["id"].filter(keep)

@contextmanager
def open_preview_index(path, *, verdict=None):
    count = {None: "computed", 0: "nonmatched", 1: "matched"}[verdict]
    yield _IPCPreview(path, include=lambda meta: meta[count] > 0)
