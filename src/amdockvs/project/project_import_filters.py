"""Parallel project-import filtering. Workers stage candidates, then one writer publishes them."""
from __future__ import annotations

import json
from hashlib import sha256
from pathlib import Path
from shutil import rmtree
from uuid import UUID

import pyarrow as pa
from ms_flow.api import ProjectStore
from ms_flow.payloads import Payload
from ms_flow.strata import Table

from amdockvs.io.import_stats import write_import_stats
from amdockvs.io.payloads import validate_prefilter
from amdockvs.project.interchange import (
    _ROLES, _Candidate, _candidate_columns, _candidate_scan, import_project_ligands,
)
from amdockvs.project.molecule_schema import MOLECULE_COLLECTIONS
from amdockvs.project.storage import LAYOUT
from amdockvs.project.strata_store import StrataMoleculeStore, StructureStore


_STAGE_SCHEMA = pa.schema([
    ("row", pa.large_string()), ("places", pa.large_string()),
    ("unchanged", pa.bool_()), ("own", pa.bool_()),
    ("structure", pa.large_binary()), ("kind", pa.string()),
])


def stage_folder(destination, operation):
    return Path(destination).parent / "tmp" / f"project-import-{UUID(operation).hex}"


def _revision(source):
    # ProjectStore.change_stamp guards reads on one connection. The catalog and WAL identity
    # also have to agree across the coordinator and the processes reading the source.
    db = source.db_path
    stats = []
    for path in (db, db.with_name(db.name + "-wal")):
        try:
            info = path.stat()
        except FileNotFoundError:
            stats.append(None)
        else:
            stats.append((info.st_ino, info.st_size, info.st_mtime_ns))
    return sha256(repr(stats).encode()).hexdigest()[:24]


def _check_revision(source, revision):
    if _revision(source) != revision:
        raise ValueError("The source project changed during import. Retry once its jobs finish.")


def _windows(source, kind, folder, revision):
    collection, _ = MOLECULE_COLLECTIONS[kind]
    for file in Table.versioned(source, collection).files(role_mask_any=_ROLES):
        if not file["ready"] or not file["n_rows"]:
            continue
        shards = max(1, min(128, 4096 * file["n_rows"] // max(1, file["n_records"])))
        for start in range(0, file["n_rows"], shards):
            output = folder / f"{revision}-{file['id']}-{start}.arrows"
            yield dict(kind=kind, file=file, start=start, stop=min(start + shards, file["n_rows"]),
                       revision=revision, stage_path=str(output))


def filter_chunks(source_path, destination, operation):
    source = ProjectStore.open_readonly(source_path)
    try:
        if source.db_path.samefile(destination):
            raise ValueError("Choose a different source project.")
        if source.project_metadata("amdockvs.layout") != LAYOUT:
            raise ValueError("The source project uses an incompatible AMDockVS layout.")
        folder, revision = stage_folder(destination, operation), _revision(source)
        for kind in MOLECULE_COLLECTIONS:
            yield from _windows(source, kind, folder, revision)
        _check_revision(source, revision)
    finally:
        source.dispose()


def filter_chunk(payload, progress):
    source = ProjectStore.open_readonly(payload["source_path"])
    try:
        _check_revision(source, payload["revision"])
        stage = Table.file(payload["stage_path"])
        if stage.sidecar.exists():
            return
        options = payload["options"]
        kind, info = payload["kind"], payload["file"]
        file_id, file = int(info["id"]), Table.file(info["path"])
        entries = file.index.slice(payload["start"], payload["stop"] - payload["start"]).to_pylist()
        selected = options.get("molecule_ids")
        selected = None if selected is None else set(selected)
        ranges = options.get("molecule_ranges") or ()
        columns = _candidate_columns(options.get("include_descriptors", True), properties=True,
                                    marks=options.get("include_marks", True))
        scan = _candidate_scan(
            StructureStore(source), {file_id: info}, kind, selected, ranges,
            original=options.get("include_original", True), current=options.get("include_current", True),
            policy=validate_prefilter(options["prefilter"]),
        )
        batches = StrataMoleculeStore(source)._molecule_batches(
            role_mask_any=_ROLES, include_excluded=True, columns=columns, ids=selected if not ranges else None,
            sources=[(file_id, file, entries)], batch_shards=8, derive_ro5=False,
        )
        records, found, scanned = [], set(), 0
        total = max(1, sum(row["n_records"] for row in entries))
        for batch in batches:
            candidates, hits, examined = scan(batch)
            records.extend(_encode(candidate) for candidate in candidates)
            found.update(hits)
            scanned += examined
            progress(min(95, 95 * scanned / total))
        _check_revision(source, payload["revision"])
        schema = _STAGE_SCHEMA.with_metadata({"found": json.dumps(sorted(found)), "scanned": str(scanned)})
        table = pa.Table.from_pylist(records, schema=schema)
        Table.write_batches(stage.path, schema, [table])
        progress(100)
    finally:
        source.dispose()


def _encode(candidate):
    structure = candidate.structure
    return dict(row=json.dumps(candidate.row), places=json.dumps(candidate.places),
                unchanged=candidate.unchanged, own=candidate.own,
                structure=structure.raw() if structure is not None else None,
                kind=structure.kind if structure is not None else None)


def _decode(row):
    place = {slot: (tuple(loc), column, kind) for slot, (loc, column, kind) in json.loads(row["places"]).items()}
    structure = Payload(row["structure"], kind=row["kind"]) if row["structure"] is not None else None
    return _Candidate(json.loads(row["row"]), place, row["unchanged"], structure, row["own"])


class ProjectImportWriter:
    """Publish all filtered chunks together. Scratch parts survive until publication succeeds."""

    def __init__(self, params, config, stats_dir):
        self.params = params
        self.target = config["project_store"]
        self.stats_dir = stats_dir
        self.failed = False

    def write(self, results):
        pass  # Durable candidate parts are written by the workers and reopened in source order.

    def on_error(self, key, error):
        self.failed = True

    def flush(self):
        if self.failed or not self.params["options"].get("prefilter"):
            return
        operation = self.params["operation"]
        folder = stage_folder(self.target.db_path, operation)
        tally = {}

        def staged(source, kind):
            revision = _revision(source)
            for chunk in _windows(source, kind, folder, revision):
                path = Path(chunk["stage_path"])
                file = Table.file(path)
                if not file.sidecar.is_file():
                    raise ValueError("A filtered import part is missing or the source project changed.")
                meta = file.schema.metadata
                candidates = (_decode(row) for batch in file.batches() for row in batch.to_pylist())
                yield candidates, json.loads(meta[b"found"]), int(meta[b"scanned"])
            _check_revision(source, revision)

        import_project_ligands(self.target, self.params["source_path"], operation=operation,
                               tally=tally, staged=staged, **self.params["options"])
        write_import_stats(self.stats_dir, tally)
        if folder.is_dir():
            rmtree(folder)
