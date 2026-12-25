"""Bytes a row holds: a task returns `structure_payload(...)` (an `ms_flow.payloads.Payload`) in
its row and the sink stores it, a molecule's structure in the `StructureStore`, anything else in the
`BlobStore` (the row keeps `<role>_payload_id`, the blob's `kind` is its format: "sdf", "pdbqt"...).
No path to a molecule exists anywhere: a program that only reads paths gets
`ms_flow.payloads.scratch_file` or `BlobStore.materialize`.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping

from ms_flow.payloads import Payload, PayloadPart

from amdockvs.core.constants import SERIES_MOLECULES, SERIES_RECEPTORS


class ProjectFile:
    """Native file returned by older QSAR workers and retained in their job journals."""

    __slots__ = ("path", "data")

    def __init__(self, path: str, data: bytes):
        self.path, self.data = str(path), bytes(data)


# The container a sink writes compresses its rows together: compressing each value in the worker
# only makes the sink undo it first (twice the work, the same disk).
CODEC = "none"


def structure_payload(data: bytes | str, kind: str, series: str = SERIES_MOLECULES) -> Payload:
    """Bytes (or text) of one structure in format `kind` ("sdf", ".PDB"...), as a sink stores them."""
    return Payload(data.encode() if isinstance(data, str) else bytes(data), kind=kind.lstrip(".").lower(),
                   series=series, codec=CODEC)


def structure_pair(value: Any) -> tuple[bytes | None, str | None]:
    """(bytes, format) of a structure as a row brings it: a Payload, a part of a group, a pair or None."""
    if value is None:
        return None, None
    if isinstance(value, Payload):  # its raw bytes: the container compresses them
        return value.raw(), str(value.kind or "")
    if isinstance(value, PayloadPart):
        return bytes(value.data), str(value.group.kind or "")
    data, kind = value
    return (data.encode() if isinstance(data, str) else bytes(data)), str(kind or "").lstrip(".").lower()


def series_for(role: str | None) -> str:
    """Receptors live apart from ligands: their lifetime and size differ (contract, Columns)."""
    return SERIES_RECEPTORS if str(role or "").strip().lower() == "receptor" else SERIES_MOLECULES


def has_structure(row: Mapping[str, Any] | Any) -> bool:
    """Whether a molecule row has a structure in the `StructureStore` (current or stored); else
    it is its inline `record`, if any (`chemistry.structures.molecule_structure` reads either)."""
    get = row.get if isinstance(row, Mapping) else lambda key: getattr(row, key, None)
    return bool(get("has_current") or get("has_stored"))


_INLINE_KIND = {"smiles": "smi"}  # a stored format -> the kind (file suffix) a reader knows it by


def inline_structure(row: Any) -> tuple[bytes | None, str]:
    """(bytes, kind) of a molecule's inline imported structure, for a row with no payload."""
    get = row.get if isinstance(row, Mapping) else lambda key: getattr(row, key, None)
    fmt = str(get("format") or "")
    return get("record") or None, _INLINE_KIND.get(fmt, fmt)


def payload_store(project: Any):
    """The `BlobStore` (bytes a row holds by id) of a runtime, workspace, project store or job `project`."""
    from amdockvs.project.strata_store import BlobStore

    return BlobStore(project)


def far_from_disk(config: Mapping[str, Any]) -> bool:
    """Whether a job's executor runs where this machine's disk is not seen (`shared` False: a
    cluster's queue, Ray over other hosts). Its rows then say where each payload is
    (`with_places`) instead of carrying the bytes, and ms_flow sends the containers whole, once to
    each host."""
    from amdockvs.core.jobs import workspaces

    try:
        lookup = workspaces.get(config.get("project_db"))
        executor = lookup().engine.executor(config.get("executor_name") or "local")
    except (AttributeError, KeyError, TypeError, ValueError):  # no workspace here, or the executor is gone
        return False
    return getattr(executor, "shared", True) is False


def placed(reference) -> list:
    """A `BlobStore.references` entry as it travels: its container a `File`, which ms_flow sends
    to a host that does not see this disk; `read_placed` reads it there."""
    from ms_flow.engine import File

    path, *place = reference
    return [File(str(path)), *place]


def placed_column(place, column: str) -> list:
    """A `Table.grouped(...).places` entry as it travels (`placed`), naming the column `read_placed` reads."""
    return [*placed(place), column]


def with_places(project: Any, rows, id_key: str, key: str, *, kinds: bool = False, window: int = 512):
    """`rows` with `key` saying where the payload `row[id_key]` is (`placed`), not holding its
    bytes; with `kinds`, its format in `<key>_kind`. A row with no payload id passes as it is."""
    from itertools import batched

    store = payload_store(project)
    for batch in batched(rows, window):
        ids = [int(row[id_key]) for row in batch if row.get(id_key)]
        found = store.references(ids) if ids else {}
        formats = store.kinds(ids) if kinds and ids else {}
        for row in batch:
            if row.get(id_key):
                row = {**row, key: placed(found[int(row[id_key])])}
                if kinds:
                    row[f"{key}_kind"] = formats.get(int(row[id_key]), "")
            yield row


def read_placed(items, key: str) -> list:
    """`items` (dicts) with each `key` that is a place (`placed`) read into its bytes, from the
    container files alone: a worker's side of `with_places`."""
    if isinstance(items, bytes):
        from ms_flow.table import unpack_table

        items = unpack_table(items).to_pylist()
    items = list(items)
    places = {at: tuple(item[key]) for at, item in enumerate(items) if isinstance(item.get(key), (list, tuple))}
    if not places:
        return items
    from ms_flow.strata import read_places

    found: dict = {}
    by_column: dict[str, dict] = {}
    for at, place in places.items():  # (container, shard, row, column): a keyed column (`placed_column`)
        by_column.setdefault(place[3], {})[at] = place[:3]
    for column, these in by_column.items():
        found.update(read_places(these, column))
    return [{**item, key: found[at]} if at in found else item for at, item in enumerate(items)]


PAYLOAD_CACHE = Path("cache") / "payloads"


def payload_file(project: Any, payload_id: int | None) -> Path | None:
    """A stored structure as `<project>/cache/payloads/<id>.<kind>`, for a reader that only takes
    paths (PyMOL, RDKit's file readers, ms_contactmap). Written once and never stale: payload ids
    are never reused."""
    if not payload_id:
        return None
    from ms_flow.api import resolve_project_store

    root = Path(resolve_project_store(project).db_path).parent
    return Path(payload_store(project).materialize(int(payload_id), root / PAYLOAD_CACHE))


def read_structure(project: Any, payload_id: int) -> tuple[str, str]:
    """(text, kind) of one stored structure."""
    store = payload_store(project)
    return store.get(payload_id).decode(), store.kinds([payload_id]).get(payload_id, "")


__all__ = ["CODEC", "PAYLOAD_CACHE", "far_from_disk", "inline_structure", "has_structure", "payload_file", "payload_store",
           "placed", "read_placed", "read_structure", "series_for", "structure_pair", "structure_payload", "with_places"]
