"""Versioned Strata tables for saved clustering plots and member rankings."""
from __future__ import annotations

import json

import pyarrow as pa

from ms_flow.strata import Table


def _snapshots(db):
    return Table.snapshots(db, role_prefix="clustering", key_prefix="amdock:clustering:")


def list_run_ids(db) -> list[str]:
    return _snapshots(db).names()


def exists(db, run_id: str) -> bool:
    return _snapshots(db).exists(run_id)


def _arrow(frame) -> pa.Table:
    return _with_attrs(pa.Table.from_pandas(frame, preserve_index=False), frame.attrs)


def _with_attrs(table, attrs):
    meta = {
        **(table.schema.metadata or {}),
        b"amdock:evr": json.dumps(attrs.get("evr") or []).encode(),
    }
    for key in ("method", "fp_type"):
        if attrs.get(key):
            meta[f"amdock:{key}".encode()] = str(attrs[key]).encode()
    return table.replace_schema_metadata(meta)


def stage(folder, table, **attrs):
    return Table.stage_snapshot(folder, _with_attrs(table, attrs))


def publish(db, run_id: str, parts) -> None:
    _snapshots(db).publish(run_id, parts)


def write(db, run_id: str, frame) -> None:
    _snapshots(db).publish(run_id, _arrow(frame))


def read(db, run_id: str, *, columns=None):
    table = _snapshots(db).read(run_id, columns)
    if table is None:
        return None
    frame = table.to_pandas()
    meta = table.schema.metadata or {}
    frame.attrs["evr"] = json.loads(meta.get(b"amdock:evr", b"[]"))
    for key in ("method", "fp_type"):
        if (value := meta.get(f"amdock:{key}".encode())) is not None:
            frame.attrs[key] = value.decode()
    return frame


def remove(db, run_id: str) -> None:
    _snapshots(db).clear(run_id)
