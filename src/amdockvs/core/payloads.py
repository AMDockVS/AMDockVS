"""Structures as payloads: the bytes live in Strata (ms_flow.payloads), a catalog row keeps
`<role>_payload_id`, and the payload's `kind` is its format ("sdf", "pdb", "pdbqt"...).

A task returns `structure_payload(...)` in its row and the sink stores it; a reader asks the
project's store. No path to a molecule exists anywhere: a program that only reads paths gets
`ms_flow.payloads.scratch_file` or `PayloadStore.materialize`.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping

from ms_flow.payloads import Payload

from amdockvs.core.constants import SERIES_MOLECULES, SERIES_RECEPTORS


def structure_payload(data: bytes | str, kind: str, series: str = SERIES_MOLECULES) -> Payload:
    """Bytes (or text) of one structure in format `kind` ("sdf", ".PDB"...), as a sink stores them."""
    return Payload(data.encode() if isinstance(data, str) else bytes(data), kind=kind.lstrip(".").lower(),
                   series=series)


def series_for(role: str | None) -> str:
    """Receptors live apart from ligands: their lifetime and size differ (contract, Columns)."""
    return SERIES_RECEPTORS if str(role or "").strip().lower() == "receptor" else SERIES_MOLECULES


def molecule_payload_id(row: Mapping[str, Any] | Any) -> int | None:
    """The structure a molecule is now: its current form, else what was imported."""
    get = row.get if isinstance(row, Mapping) else lambda key: getattr(row, key, None)
    return get("current_payload_id") or get("stored_payload_id") or None


_INLINE_KIND = {"smiles": "smi"}  # a stored format -> the kind (file suffix) a reader knows it by


def inline_structure(row: Any) -> tuple[bytes | None, str]:
    """(bytes, kind) of a molecule's inline imported structure, for a row with no payload."""
    get = row.get if isinstance(row, Mapping) else lambda key: getattr(row, key, None)
    fmt = str(get("format") or "")
    return get("record") or None, _INLINE_KIND.get(fmt, fmt)


def payload_store(project: Any):
    """The `PayloadStore` of a runtime, workspace, project store or job `project`."""
    from ms_flow.core.database import resolve_project_store

    return resolve_project_store(project).payloads


PAYLOAD_CACHE = Path("cache") / "payloads"


def payload_file(project: Any, payload_id: int | None) -> Path | None:
    """A stored structure as `<project>/cache/payloads/<id>.<kind>`, for a reader that only takes
    paths (PyMOL, RDKit's file readers, ms_contactmap). Written once and never stale: payload ids
    are never reused."""
    if not payload_id:
        return None
    from ms_flow.core.database import resolve_project_store

    store = resolve_project_store(project)
    return Path(store.payloads.materialize(int(payload_id), Path(store.db_path).parent / PAYLOAD_CACHE))


def read_structure(project: Any, payload_id: int) -> tuple[str, str]:
    """(text, kind) of one stored structure."""
    store = payload_store(project)
    return store.get(payload_id).decode(), store.kinds([payload_id]).get(payload_id, "")


__all__ = ["PAYLOAD_CACHE", "inline_structure", "molecule_payload_id", "payload_file", "payload_store", "read_structure",
           "series_for", "structure_payload"]
