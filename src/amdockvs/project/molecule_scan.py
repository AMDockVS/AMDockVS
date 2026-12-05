"""Bounded Strata reads for operations that scan a whole molecule library."""
from __future__ import annotations

import json
from bisect import bisect_left
from contextlib import ExitStack, closing, contextmanager
from functools import lru_cache
from itertools import batched, chain
from pathlib import Path
from struct import unpack_from
from tempfile import TemporaryDirectory

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from ms_flow.core.data import catalog, container
from ms_flow.core.data.overlays import ACTIVE, ENTITY_SET_KIND, ROLE_OVERRIDE_KIND
from ms_flow.query import QuerySpec, db_pages

from amdockvs.project.ipc_scan import ShardLookup, encode_shard, sort_batches
from amdockvs.project.strata_store import StrataMoleculeStore


def sidecar_batches(project_db, kind, *, key=None):
    filters = {"entity_kind": kind, "status": ACTIVE}
    if key is not None:
        filters["artifact_kind"] = key
    spec = QuerySpec(table="ms_artifacts", fields=("id", "path", "metadata_json"), filters=filters)
    root = Path(project_db.db_path).parent
    for row in db_pages(project_db, spec):
        with pa.memory_map(str(root / row["path"]), "r") as source:
            reader = pa.ipc.open_file(source, options=pa.ipc.IpcReadOptions(use_threads=False))
            metadata = json.loads(row["metadata_json"] or "{}")
            size = metadata.get("n_members", metadata.get("n_overrides", 0))
            if "bits" in reader.schema.names:  # an ms_flow IdSet: ids in windows of 1M slots
                from ms_flow.strata import IdSet

                bits = IdSet.from_table(reader.read_all())
                for lo in range(bits.base, bits.end, 1 << 20):
                    ids = pa.table({"entity_id": bits.ids(lo, lo + (1 << 20)).astype(np.uint64)})
                    yield from ids.to_batches(max_chunksize=8192)
            elif size > 8192:
                yield from _stream_integer_sidecar(source, reader.schema)
            else:
                for i in range(reader.num_record_batches):
                    yield reader.get_batch(i)


def _flatbuffer_field(data, table, field):
    vtable = table - unpack_from("<i", data, table)[0]
    entry = vtable + 4 + 2 * field
    if entry < vtable + unpack_from("<H", data, vtable)[0]:
        offset = unpack_from("<H", data, entry)[0]
        if offset:
            return table + offset
    return None


def _stream_integer_sidecar(source, schema):
    """Read the ID/mask buffers of legacy MolSuite sidecars with one giant compressed batch."""
    def pointer(data, offset):
        return offset + unpack_from("<I", data, offset)[0]

    source.seek(8)  # Arrow file magic and padding before the IPC stream.
    for message in pa.ipc.MessageReader.open_stream(source):
        if message.type != "record batch":
            continue
        metadata = message.metadata
        header = pointer(metadata, _flatbuffer_field(metadata, unpack_from("<I", metadata)[0], 2))
        length_field = _flatbuffer_field(metadata, header, 0)
        length = unpack_from("<q", metadata, length_field)[0] if length_field is not None else 0
        vectors = pointer(metadata, _flatbuffer_field(metadata, header, 2)) + 4
        compression = _flatbuffer_field(metadata, header, 3)
        codec = None
        if compression is not None:
            codec_field = _flatbuffer_field(metadata, pointer(metadata, compression), 0)
            codec = "zstd" if codec_field is not None and metadata[codec_field] == 1 else "lz4"
        with ExitStack() as stack:
            streams = []
            for i, field in enumerate(schema):
                # The overlay schemas contain only valid, fixed-width integers.
                if not pa.types.is_unsigned_integer(field.type):
                    raise ValueError(f"Invalid integer sidecar column {field.name!r}.")
                offset, size = unpack_from("<qq", metadata, vectors + (2 * i + 1) * 16)
                data = message.body.slice(offset, size)
                encoded = codec and size and unpack_from("<q", data)[0] != -1
                stream = stack.enter_context(pa.BufferReader(data.slice(8) if codec and size else data))
                if encoded:
                    stream = stack.enter_context(pa.CompressedInputStream(stream, codec))
                streams.append(stream)
            for offset in range(0, length, 8192):
                count = min(8192, length - offset)
                arrays = []
                for field, stream in zip(schema, streams):
                    data = stream.read_buffer(count * (field.type.bit_width // 8))
                    arrays.append(pa.Array.from_buffers(field.type, count, [None, data], null_count=0))
                yield pa.record_batch(arrays, schema=schema)


def _delta_batches(store, fields, *, ids=None):
    role = store.state.name
    version = catalog.active_version_id(store.db, role)
    if version is None:
        return
    spec = catalog.shard_spec(role=role, generation_id=version, location="", status__in=list(catalog.LIVE))
    wanted = sorted(ids) if ids is not None else None

    def intersects(entry):
        if wanted is None or entry["stat_min"] is None or entry["stat_max"] is None:
            return True
        at = bisect_left(wanted, entry["stat_min"])
        return at < len(wanted) and wanted[at] <= entry["stat_max"]

    for file in catalog.files(store.db, spec):
        path = file["path"]
        info, entries = container.read_index(path)
        live = [e for e in entries[:file["n_rows"]] if not e["retired"] and intersects(e)]
        for group in batched(live, 128):
            yield container.read_table(path, info, group, fields)


def page_state(store, columns, *, ids=None, sort_ids=False):
    """Read a narrow state projection, or hydrate just the IDs of a displayed page."""
    fields = list(dict.fromkeys(("id", *columns, "__seq", "__deleted")))
    batches = _delta_batches(store, fields, ids=ids)
    if ids is not None:
        wanted = pa.array(ids, type=pa.int64())
        batches = (batch.filter(pc.is_in(batch["id"], value_set=wanted)) for batch in batches)
    tables = [batch for batch in batches if batch.num_rows]
    if not tables:
        return None, None
    latest = store.state._latest(tables)
    gone = pc.fill_null(latest["__deleted"], False)
    dead = latest.filter(gone)["id"].combine_chunks()
    live = latest.filter(pc.invert(gone)).drop_columns(["__seq", "__deleted"])
    if sort_ids:
        live = live.sort_by("id")
        dead = pc.take(dead, pc.sort_indices(dead))
    return live if live.num_rows else None, dead if len(dead) else None


_VISIBILITY: dict = {}  # (project, state files as committed, baseline) -> visibility_state_matches


def _state_signature(store):
    """The state overlay's files as the catalog committed them: any write to it changes this."""
    role = store.state.name
    version = catalog.active_version_id(store.db, role)
    spec = catalog.shard_spec(role=role, generation_id=version, location="", status__in=list(catalog.LIVE))
    files = catalog.files(store.db, spec) if version is not None else ()
    return str(store.db.db_path), version, tuple((f["id"], f["n_rows"], f["n_retired"], f["end"]) for f in files)


def visibility_state_matches(store, baseline):
    """Stream the overlay and check whether its visibility fields agree with a common base facet.
    Remembered per committed state (every table refresh asks; reading the overlay is ~50 ms per
    660k edits)."""
    key = None
    if store.db.publication is None:
        key = (_state_signature(store), tuple(sorted(baseline.items())))
        if (known := _VISIBILITY.get(key)) is not None:
            return known
    matches = _visibility_state_matches(store, baseline)
    if key is not None:
        if len(_VISIBILITY) >= 64:  # ponytail: wholesale reset, an LRU if many projects stay open
            _VISIBILITY.clear()
        _VISIBILITY[key] = matches
    return matches


def _visibility_state_matches(store, baseline):
    for batch in _delta_batches(store, [*baseline, "__deleted"]):
        if pc.any(batch["__deleted"]).as_py():
            return False
        for name, value in baseline.items():
            if pc.any(pc.fill_null(pc.not_equal(batch[name], value), True)).as_py():
                return False
    return True


def molecule_state_record_count(project_db):
    role = "molecule_state"
    version = catalog.active_version_id(project_db, role)
    if version is None:
        return 0
    return catalog.record_count(project_db, catalog.shard_spec(role=role, generation_id=version), whole=True)


def _write_overlay(path, schema, batches, order, check):
    source = iter(batches)
    first = next(source, None)
    if first is None:
        return
    writer = container.Appender.create(path, schema, durable=False)
    previous = None
    with closing(sort_batches(chain((first,), source), first.schema, order, path.parent / "sort")) as sorted_rows:
        def shards():
            nonlocal previous
            for batch in sorted_rows:
                check()
                ids = batch["id"]
                if not len(ids):
                    continue
                keep = pa.concat_arrays([
                    pa.array([ids[0].as_py() != previous]),
                    pc.not_equal(ids.slice(1), ids.slice(0, len(ids) - 1)),
                ])
                previous = ids[-1].as_py()
                unique = batch.select(schema.names).filter(keep)
                if unique.num_rows:
                    yield encode_shard(pa.Table.from_batches([unique], schema=schema))

        writer.commit(shards())


def prepare_scan(project, path, columns, *, roles=False, set_id=None, all_members=False, check=lambda: None):
    """Project and sort overlay data once. Workers share its immutable Strata shards."""
    path.mkdir(exist_ok=True)
    store = StrataMoleculeStore(project)
    fields = [name for name in store.state.storage_schema.names if name == "id" or name in columns]
    state_schema = pa.schema([store.state.storage_schema.field(name) for name in (*fields, "__deleted")])

    def state_batches():
        for table in _delta_batches(store, [*fields, "__deleted", "__seq"]):
            for batch in table.to_batches(max_chunksize=8192):
                check()
                yield batch

    _write_overlay(path / "state.arrows", state_schema, state_batches(), "id, __seq DESC", check)

    if roles:
        schema = pa.schema([("id", pa.uint64()), ("mask", pa.uint8())])
        source_schema = schema.append(pa.field("priority", pa.int64()))

        def role_batches():
            for priority, batch in enumerate(sidecar_batches(project, ROLE_OVERRIDE_KIND)):
                check()
                key = "record_id" if "record_id" in batch.schema.names else "entity_id"
                yield pa.record_batch([
                    pc.cast(batch[key], pa.uint64()), pc.cast(batch["role_mask"], pa.uint8()),
                    pa.repeat(pa.scalar(priority, type=pa.int64()), batch.num_rows),
                ], schema=source_schema)

        _write_overlay(path / "roles.arrows", schema, role_batches(), "id, priority DESC", check)

    members_schema = pa.schema([("id", pa.uint64())])

    def member_batches(key):
        for batch in sidecar_batches(project, ENTITY_SET_KIND, key=key):
            check()
            yield pa.record_batch([pc.cast(batch["entity_id"], pa.uint64())], schema=members_schema)

    if set_id is not None:
        _write_overlay(path / "members.arrows", members_schema, member_batches(f"set:{set_id}"), "id", check)
    if all_members:
        _write_overlay(path / "all_members.arrows", members_schema, member_batches(None), "id", check)


class _ScanOverlays:
    def __init__(self, snapshot):
        self.indexes = {path.stem: ShardLookup(path) for path in snapshot.glob("*.arrows")}

    def members(self, name, ids):
        if (index := self.indexes.get(name)) is None:
            return pa.array([], type=pa.int64())
        return pc.cast(index.lookup(pc.cast(ids, pa.uint64()))["id"], pa.int64())

    def __call__(self, ids, entities):
        state = deleted = None
        if (index := self.indexes.get("state")) is not None:
            rows = index.lookup(ids)
            if rows.num_rows:
                gone = pc.fill_null(rows["__deleted"], False)
                state = rows.filter(pc.invert(gone)).drop_columns(["__deleted"])
                deleted = rows["id"].filter(gone).combine_chunks()
        overrides = {}
        if (index := self.indexes.get("roles")) is not None:
            for keys in (pc.cast(ids, pa.uint64()), entities):
                found = index.lookup(keys)
                overrides.update(zip(found["id"].to_pylist(), found["mask"].to_pylist()))
        return state, deleted, overrides


@lru_cache(maxsize=4)
def _shared_scan(snapshot):
    return _ScanOverlays(snapshot)


@contextmanager
def molecule_scan(project, columns, *, snapshot=None, **options):
    """Apply one batch's projected state, roles and set membership from disk."""
    store = StrataMoleculeStore(project)
    if snapshot is not None:
        yield store, _shared_scan(snapshot)
        return
    root = Path(store.db.db_path).parent / "tmp"
    root.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="molecule-scan-", dir=root) as scratch:
        path = Path(scratch) / "scan"
        prepare_scan(project, path, columns, **options)
        yield store, _ScanOverlays(path)
