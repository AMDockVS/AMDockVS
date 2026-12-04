"""A molecule's structure between its payload bytes and an RDKit Mol.

A task gets the bytes from its job's `with_payloads` source; a reader outside a job asks the
project's store. A molecule with no payload holds its imported structure inline (`record`, in
`format`): that is what it is until something writes it a payload. Either way the format is the payload's kind, and `io.formats.read_mol` stays the
one reader: the bytes reach it as a scratch file that is gone when it returns.
"""
from __future__ import annotations

from itertools import batched
from typing import Any, Iterable

from amdockvs.core.constants import SERIES_MOLECULES
from amdockvs.core.payloads import inline_structure, molecule_payload_id, payload_store, structure_payload, with_places


def mol_from_bytes(data: bytes | str | None, kind: str | None, **options: Any):
    """One RDKit Mol from stored bytes in format `kind` ("sdf", "pdb"...), or None."""
    from ms_flow.payloads import scratch_file

    from amdockvs.io.formats import read_mol

    if not data or not kind:
        return None
    raw = data.encode() if isinstance(data, str) else bytes(data)
    with scratch_file(raw, f".{str(kind).lstrip('.').lower()}") as path:
        return read_mol(path, **options)


def molecule_structure(project: Any, row: Any) -> tuple[bytes | None, str]:
    """`(bytes, kind)` a molecule row (record or mapping) is now: its payload, else its inline
    `record` (read by id when the row was selected without it)."""
    payload_id = molecule_payload_id(row)
    if payload_id is not None:
        store = payload_store(project)
        return store.get(payload_id), store.kinds([payload_id]).get(payload_id, "")
    data, kind = inline_structure(row)
    get = row.get if isinstance(row, dict) else lambda key: getattr(row, key, None)
    if data is None and get("id") is not None:
        data, kind = inline_records(project, [int(get("id"))]).get(int(get("id")), (None, ""))
    return data, kind


def molecule_mol(project: Any, row: Any, **options: Any):
    """The structure a molecule row (record or mapping) is now, as an RDKit Mol, or None."""
    return mol_from_bytes(*molecule_structure(project, row), **options)


def with_structures(project: Any, rows: Iterable[dict], *, original: bool = False, places: bool = False):
    """A job's rows carrying the bytes they work on: `structure` and its format, `structure_kind`.

    The current structure, or with `original` the imported one. Rows are read a window at a time in
    disk order (`ms_flow.payloads.with_payloads`), so a task never sees a path. With `places` (an
    executor that does not see this disk, `core.payloads.far_from_disk`) `structure` says where the
    bytes are instead, and the task reads them there (`core.payloads.read_placed`).
    """
    from ms_flow.payloads import with_payloads

    def choose(source: Iterable[dict]):
        for row in source:
            imported = row.get("stored_payload_id") or row.get("current_payload_id")
            yield {**row, "structure_payload_id": imported if original else molecule_payload_id(row)}

    if places:
        return _Inline(project, with_places(project, choose(rows), "structure_payload_id", "structure", kinds=True))
    return _Inline(project, with_payloads(project, choose(rows), {"structure_payload_id": "structure"}, kinds=True))


def inline_records(project: Any, ids) -> dict[int, tuple[bytes | None, str]]:
    """`(record, kind)` of molecules whose structure is their imported record, by id (a pruned read)."""
    from amdockvs.project.strata_store import StrataMoleculeStore

    batches = StrataMoleculeStore(project)._molecule_batches(
        ids={int(i) for i in ids}, include_excluded=True, columns=("record", "format"))
    return {row["id"]: inline_structure(row) for batch in batches for row in batch.to_pylist()}


class _Inline:
    """`with_payloads` rows, a row with no payload given its inline `record` as its structure."""

    def __init__(self, project, rows) -> None:
        self._project, self._rows = project, rows

    def __getattr__(self, name: str):
        if name in ("open", "remaining", "reads"):  # what the engine asks of a source, passed through
            return getattr(self.__dict__["_rows"], name)
        raise AttributeError(name)

    def __iter__(self):
        # A row selected without its `record` column reads it here, 256 rows at a time.
        for rows in batched(self._rows, 256):
            missing = [row["id"] for row in rows if row.get("structure") is None and not row.get("record")
                       and row.get("id") is not None]
            records = inline_records(self._project, missing) if missing else {}
            for row in rows:
                if row.get("structure") is None:
                    found = inline_structure(row) if row.get("record") else records.get(row.get("id"))
                    if found and found[0] is not None:
                        row["structure"], row["structure_kind"] = found
                yield row


def sdf_payload(mol, *, conf_id: int = -1, series: str = SERIES_MOLECULES):
    """An RDKit Mol (one conformer of it) as the SDF payload a Build or an edit writes."""
    from rdkit import Chem

    return structure_payload(Chem.MolToMolBlock(mol, confId=conf_id) + "$$$$\n", "sdf", series)


__all__ = ["inline_records", "mol_from_bytes", "molecule_mol", "molecule_structure", "sdf_payload", "with_structures"]
