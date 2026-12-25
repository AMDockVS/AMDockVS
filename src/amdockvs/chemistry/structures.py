"""A molecule's structure between its bytes and an RDKit Mol.

The bytes live in the `StructureStore` (``stored``: what was imported, ``current``: what a Build or
an edit made), or inline in the molecule's `record` (a library import) until something writes it
a current one. A task gets them from `with_structures`; a reader outside a job asks
`molecule_structure`. `io.formats.read_mol` stays the one reader: the bytes reach it as a
scratch file that is gone when it returns.
"""
from __future__ import annotations

from itertools import batched
from pathlib import Path
from typing import Any, Iterable

from amdockvs.core.constants import SERIES_MOLECULES
from amdockvs.core.payloads import inline_structure, placed_column, structure_payload


def mol_from_bytes(data: bytes | str | None, kind: str | None, **options: Any):
    """One RDKit Mol from stored bytes in format `kind` ("sdf", "pdb"...), or None."""
    from ms_flow.payloads import scratch_file

    from amdockvs.io.formats import read_mol

    if not data or not kind:
        return None
    raw = data.encode() if isinstance(data, str) else bytes(data)
    with scratch_file(raw, f".{str(kind).lstrip('.').lower()}") as path:
        return read_mol(path, **options)


def molecule_structure(project: Any, row: Any, *, original: bool = False) -> tuple[bytes | None, str]:
    """`(bytes, kind)` a molecule row (record or mapping) is now: its current structure, else the
    stored one (`StructureStore`), else its inline `record` (read by id when the row was selected
    without it). With `original`, what was imported."""
    get = row.get if isinstance(row, dict) else lambda key: getattr(row, key, None)
    mid = get("id")
    if mid is not None and (get("has_stored") or (get("has_current") and not original)):
        from amdockvs.project.strata_store import StructureStore

        found = StructureStore(project).read([int(mid)], "stored" if original and get("has_stored") else None)
        if int(mid) in found:
            return found[int(mid)]
    data, kind = inline_structure(row)
    if data is None and mid is not None:
        data, kind = inline_records(project, [int(mid)]).get(int(mid), (None, ""))
    return data, kind


def molecule_structures(project: Any, rows: Iterable[Any]) -> dict[int, tuple[bytes | None, str]]:
    """Read one preview page in batches, using prepared coordinates for ligands without a structure."""
    from amdockvs.project.strata_store import StructureStore

    def get(row, key):
        return row.get(key) if isinstance(row, dict) else getattr(row, key, None)

    rows = list(rows)
    kept = [int(get(r, "id")) for r in rows if get(r, "has_stored") or get(r, "has_current")]
    out = StructureStore(project).read(kept) if kept else {}
    missing = []
    for row in rows:
        mid = int(get(row, "id"))
        if mid not in out:
            data, kind = inline_structure(row)
            if data is None:
                missing.append(mid)
            else:
                out[mid] = (data, kind)
    if missing:
        out.update(inline_records(project, missing))
        out.update(prepared_ligand_structures(project, [mid for mid in missing if not out.get(mid, (None, ""))[0]]))
    return out


def prepared_ligand_structures(project: Any, ids: Iterable[int]) -> dict[int, tuple[bytes, str]]:
    """Display coordinates for ligands whose only stored structure is the docking input."""
    from amdockvs.project.strata_store import LigandPrepStore

    wanted = list(ids)
    if not wanted:
        return {}
    return {mid: (data, "pdbqt") for mid, data in LigandPrepStore(project).pdbqt(wanted).items() if data}


def molecule_mol(project: Any, row: Any, **options: Any):
    """The structure a molecule row (record or mapping) is now, as an RDKit Mol, or None."""
    return mol_from_bytes(*molecule_structure(project, row), **options)


def with_structures(project: Any, rows: Iterable[dict], *, original: bool = False, places: bool = False):
    """A job's rows carrying the bytes they work on: `structure` and its format, `structure_kind`.

    The current structure, or with `original` the imported one, read a window at a time from the
    `StructureStore` (or the molecule's inline `record`), so a task never sees a path. With
    `places` (an executor that does not see this disk, `core.payloads.far_from_disk`) `structure`
    says where the bytes are instead, and the task reads them there (`core.payloads.read_placed`).
    """
    return _Inline(project, rows, original=original, places=places)


def structure_tables(project: Any, tables):
    """`with_structures` over tables with ``id has_stored has_current record format``: tables of
    ``molecule_id structure structure_kind``. An imported record passes from column to column; only
    a molecule with a structure of its own is looked up."""
    import pyarrow as pa
    import pyarrow.compute as pc

    for table in tables:
        own = pc.or_(pc.or_(pc.fill_null(table["has_stored"], False), pc.fill_null(table["has_current"], False)),
                     pc.is_null(table["record"]))
        rest = table.filter(own)
        table = table.filter(pc.invert(own))
        kind = pc.fill_null(table["format"], "")
        out = pa.table({"molecule_id": table["id"], "structure": table["record"].cast(pa.binary()),
                        "structure_kind": pc.if_else(pc.equal(kind, "smiles"), "smi", kind)})
        if rest.num_rows:
            found = [{"molecule_id": row["id"], "structure": row.get("structure"), "structure_kind": row.get("structure_kind")}
                     for row in with_structures(project, rest.to_pylist())]
            out = pa.concat_tables([out, pa.Table.from_pylist(found, schema=out.schema)]).sort_by("molecule_id")
        yield out


def inline_records(project: Any, ids) -> dict[int, tuple[bytes | None, str]]:
    """`(record, kind)` of molecules whose structure is their imported record, by id (a pruned read)."""
    from amdockvs.project.strata_store import StrataMoleculeStore

    batches = StrataMoleculeStore(project)._molecule_batches(
        ids={int(i) for i in ids}, include_excluded=True, columns=("record", "format"))
    return {row["id"]: inline_structure(row) for batch in batches for row in batch.to_pylist()}


class _Inline:
    """Rows given their structure (`with_structures`); what the engine asks of a source passes through."""

    def __init__(self, project, rows, *, original: bool = False, places: bool = False) -> None:
        self._project, self._rows, self._original, self._places = project, rows, original, places

    def __getattr__(self, name: str):
        if name in ("open", "remaining", "reads"):  # what the engine asks of a source, passed through
            return getattr(self.__dict__["_rows"], name)
        raise AttributeError(name)

    def __iter__(self):
        from amdockvs.project.strata_store import StructureStore

        store = StructureStore(self._project)
        for rows in batched(self._rows, 256):
            rows = [dict(row) for row in rows]
            stored = [row["id"] for row in rows if row.get("has_stored")]
            current = [] if self._original else [row["id"] for row in rows if row.get("has_current")]
            slot = "stored" if self._original else None
            held = sorted({*stored, *current})
            found = {}
            if held and self._places:
                found = {i: (placed_column(place, column), kind)
                         for i, (place, column, kind) in store.places(held, slot).items()}
            elif held:
                found = store.read(held, slot)
            # A row selected without its `record` column reads it here.
            missing = [row["id"] for row in rows if row.get("id") not in found and not row.get("record")
                       and row.get("id") is not None]
            records = inline_records(self._project, missing) if missing else {}
            for row in rows:
                hit = found.get(row.get("id"))
                if hit is None:
                    hit = inline_structure(row) if row.get("record") else records.get(row.get("id"))
                if hit and hit[0] is not None:
                    row["structure"], row["structure_kind"] = hit
                yield row


STRUCTURE_CACHE = Path("cache") / "structures"


def structure_file(project: Any, row: Any) -> Path | None:
    """A molecule's structure (`molecule_structure`) as `<project>/cache/structures/<id>-<digest>.<kind>`,
    for a reader that only takes paths (PyMOL, fpocket, ms_contactmap). Named by its content, so a
    later Build writes a new file and a cached path is never stale; its stem is also a change key."""
    import hashlib

    from ms_flow.api import resolve_project_store
    from ms_flow.payloads import materialize_file

    data, kind = molecule_structure(project, row)
    if data is None:
        return None
    get = row.get if isinstance(row, dict) else lambda key: getattr(row, key, None)
    digest = hashlib.sha1(data).hexdigest()[:12]
    path = Path(resolve_project_store(project).db_path).parent / STRUCTURE_CACHE / f"{get('id')}-{digest}.{kind or 'pdb'}"
    return Path(materialize_file(path, lambda: data))


def sdf_payload(mol, *, conf_id: int = -1, series: str = SERIES_MOLECULES):
    """An RDKit Mol (one conformer of it) as the SDF payload a Build or an edit writes."""
    from rdkit import Chem

    return structure_payload(Chem.MolToMolBlock(mol, confId=conf_id) + "$$$$\n", "sdf", series)


__all__ = ["STRUCTURE_CACHE", "inline_records", "mol_from_bytes", "molecule_mol", "molecule_structure", "sdf_payload",
           "structure_file", "with_structures"]
