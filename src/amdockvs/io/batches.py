"""Import batches: one row per imported file, written when the import is submitted.

The job only carries the batch ids (`import_batch_ids` in its params), so a resumed job writes
into the same batches. `quick_hash` finds a file imported before without reading it whole.
"""
from __future__ import annotations

import hashlib
from datetime import datetime
from functools import lru_cache
from pathlib import Path
from typing import Any, Iterable, Mapping

from sqlalchemy import String, case, cast, func, insert, literal, or_, select, update
from sqlmodel import col

from amdockvs.core.normalize import resolved_path
from amdockvs.core.vocab import CODES, FileFormat, ImportKind
from amdockvs.io.parsers.readers import count_import_records
from amdockvs.io.formats import normalized_suffix
from amdockvs.models.molecules import ImportBatch, MoleculeRecord
from ms_flow.core.database.project_models import CatalogFile

_EDGE = 64 << 10  # bytes hashed at each end: a whole PDB fits in 1 MB, a proteome is 25k of them
_SMILES_SUFFIXES = {".smi", ".smiles", ".txt", ".csv", ".tsv"}


class DuplicateImportError(ValueError):
    """Every file named here was imported completely before; `force=True` imports them again."""

    def __init__(self, files: list[str]):
        super().__init__("Already imported: " + ", ".join(Path(f).name for f in files))
        self.files = files


def quick_hash(path: str | Path) -> str:
    """Size + first and last 64 KiB: constant time whatever the size. Two files that differ only in the
    middle collide — `n_records` is checked as well before calling a file a duplicate.
    Memoized on (path, size, mtime): one import asks for the same files more than once."""
    stat = Path(path).stat()
    return _quick_hash(str(path), stat.st_size, stat.st_mtime_ns)


@lru_cache(maxsize=1 << 16)
def _quick_hash(path: str, size: int, _mtime_ns: int) -> str:
    digest = hashlib.blake2b(str(size).encode(), digest_size=16)
    with open(path, "rb") as handle:
        digest.update(handle.read(_EDGE))
        if size > _EDGE:
            handle.seek(max(_EDGE, size - _EDGE))
            digest.update(handle.read(_EDGE))
    return digest.hexdigest()


def file_format_of(path: str | Path) -> str:
    suffix = normalized_suffix(Path(path))
    name = FileFormat.SMILES if suffix in _SMILES_SUFFIXES else suffix.lstrip(".")
    return name if name in CODES["file_format"] else FileFormat.UNKNOWN


def duplicate_imports(project_db, files: Iterable[str | Path]) -> list[str]:
    """Files imported completely before whose batches still contain their primary role or shards.

    Batch counters describe import history, so they survive deletion of the imported records.
    History alone must not prevent importing a deleted file again.
    """
    from amdockvs.project.strata_query import strata_query_rows

    digests = {f: quick_hash(f) for f in map(resolved_path, files)}
    if not digests:
        return []
    unique_hashes = list(set(digests.values()))
    batches: list[ImportBatch] = []
    shard_batches: set[int] = set()
    with project_db.get_session() as session:
        for part in _chunks(unique_hashes):
            batches.extend(
                session.execute(
                    select(ImportBatch).where(col(ImportBatch.quick_hash).in_(part))
                ).scalars().all()
            )
        if batches:
            # Find which batch IDs are still referenced by any ms_containers.scopes
            scope_rows = session.execute(select(CatalogFile.scopes)).scalars().all()
            for raw_scopes in scope_rows:
                for token in str(raw_scopes or "").split(","):
                    token = token.strip()
                    if token.isdigit():
                        shard_batches.add(int(token))
    if not batches:
        return []

    batch_ids = [int(b.id) for b in batches if b.id is not None]
    ph = ", ".join("?" for _ in batch_ids)
    mol_presence = strata_query_rows(
        project_db,
        f"SELECT import_batch_id, BOOL_OR(is_receptor) AS has_receptor "
        f"FROM amd_molecules WHERE import_batch_id IN ({ph}) GROUP BY import_batch_id",
        batch_ids,
    )
    by_batch = {int(r["import_batch_id"]): bool(r["has_receptor"]) for r in mol_presence if r.get("import_batch_id") is not None}

    read: dict[str, int] = {}
    for b in batches:
        bid = int(b.id)
        role = str((b.extra or {}).get("role") or "")
        alive = False
        if bid in shard_batches:
            alive = True
        elif bid in by_batch:
            alive = True if role != "receptor" else by_batch[bid]
        if alive:
            prev = read.get(b.quick_hash, 0)
            read[b.quick_hash] = max(prev, int(b.n_records or 0))
    return [f for f, d in digests.items() if d in read and int(read[d]) >= count_import_records(f)]


def _holds_batch(batch_id):
    """A catalog file with a shard of `batch_id`: its `scopes` list names it."""
    return (literal(",") + CatalogFile.scopes + literal(",")).like(
        literal("%,") + cast(batch_id, String) + literal(",%"))


def set_imported(project_db, batch_ids: Iterable[int], *, role: str, generation_id: int | None = None) -> None:
    """Each batch's `n_imported` = the rows its committed shards of ``role`` hold: read from the
    containers' indexes (no data block), so it is the same however often it is set."""
    import pyarrow.compute as pc
    from ms_flow.core.data import catalog, container

    wanted = {int(b) for b in batch_ids}
    if not wanted:
        return
    filters = {"role": role} if generation_id is None else {"role": role, "generation_id": int(generation_id)}
    counts = dict.fromkeys(wanted, 0)
    for row in catalog.files(project_db, catalog.shard_spec(**filters)):
        _info, index = container.read_index_table(row["path"])
        index = index.filter(pc.invert(index["retired"]))
        for scope, n in zip(index["scope"].to_pylist(), index["n_records"].to_pylist()):
            if scope in counts:
                counts[scope] += int(n or 0)
    with project_db.get_session() as session:
        for batch_id, n in counts.items():
            session.execute(update(ImportBatch).where(ImportBatch.id == batch_id).values(n_imported=int(n)))
        session.commit()


def _chunks(values: list, size: int = 30_000):
    """Pieces under SQLite's 32766 bound variables."""
    for start in range(0, len(values), size):
        yield values[start:start + size]


def register_batches(
    project_db,
    files: Iterable[str | Path],
    *,
    kind: str = ImportKind.ROWS,
    labels: Mapping[str, str] | None = None,
    extra: Mapping[str, Any] | None = None,
    force: bool = False,
) -> dict[str, int]:
    """One batch per file, keyed by its resolved path. Raises `DuplicateImportError` when any
    file was imported completely before, unless `force`; a partial import is not refused."""
    files = [resolved_path(f) for f in files]
    if not force and (done := duplicate_imports(project_db, files)):
        raise DuplicateImportError(done)
    labels = {resolved_path(k): str(v) for k, v in dict(labels or {}).items()}
    # Core insert, not ORM objects: a proteome is 25k batches, ~20x faster this way.
    rows = [
        {"source": labels.get(f) or f, "quick_hash": quick_hash(f), "n_records": 0, "n_imported": 0,
         "format": file_format_of(f), "kind": kind, "job_id": "", "extra": dict(extra or {}),
         "created_at": datetime.now()}
        for f in files
    ]
    ids: list[int] = []
    with project_db.get_session() as session:
        for part in _chunks(rows, 5_000):
            ids += session.execute(
                insert(ImportBatch).returning(ImportBatch.id, sort_by_parameter_order=True), part
            ).scalars().all()
        session.commit()
    return dict(zip(files, map(int, ids)))


def library_names(project_db) -> dict[int, str]:
    """batch id → the name its hits are called by (`<name>:<record id>`): the file stem."""
    with project_db.get_session() as session:
        rows = session.execute(select(ImportBatch.id, ImportBatch.source)).all()
    return {int(i): Path(str(source)).stem or "library" for i, source in rows}


def stamp_job(project_db, batch_ids: Iterable[int], job_id: str) -> None:
    with project_db.get_session() as session:
        for part in _chunks(list(batch_ids)):
            session.execute(update(ImportBatch).where(col(ImportBatch.id).in_(part)).values(job_id=str(job_id)))
        session.commit()


def finish_batches(project_db, batch_ids: Mapping[str, int], *, completed: bool) -> None:
    """Count what each batch wrote. A completed job read the whole file; one that stopped read
    up to its last written record — a floor, which is all `duplicate_imports` needs."""
    from amdockvs.project.strata_query import strata_query_rows

    bmap = dict(batch_ids or {})
    if not bmap:
        return
    ids = [int(bid) for bid in bmap.values() if bid is not None]
    counts_by_batch: dict[int, tuple[int, int | None]] = {}
    if ids:
        ph = ", ".join("?" for _ in ids)
        for row in strata_query_rows(
            project_db,
            f"SELECT import_batch_id, COUNT(*) AS cnt, MAX(source_index) AS last_idx "
            f"FROM amd_molecules WHERE import_batch_id IN ({ph}) GROUP BY import_batch_id",
            ids,
        ):
            bid = row.get("import_batch_id")
            if bid is not None:
                counts_by_batch[int(bid)] = (int(row["cnt"] or 0), row["last_idx"])

    with project_db.get_session() as session:
        for path, batch_id in bmap.items():
            batch = session.get(ImportBatch, int(batch_id))
            if batch is None:
                continue
            if batch.kind == ImportKind.SHARDS:
                written, last = batch.n_imported, None  # counted from the catalog (`set_imported`)
            else:
                written, last = counts_by_batch.get(int(batch.id), (0, None))
            batch.n_imported = int(written or 0)
            if completed and Path(path).is_file():
                batch.n_records = count_import_records(path)
            elif last is not None:
                batch.n_records = int(last) + 1
        session.commit()


def batch_field(model, name: str):
    """A column of the row's import batch, as a StrataExpr (for Strata models) or a correlated
    SQLAlchemy scalar subquery (for SQLite CatalogFile).
    """
    if model is not CatalogFile:
        from amdockvs.project.strata_query import StrataExpr

        col_name = "source" if name == "source" else "format"
        return StrataExpr(
            f"(SELECT b.{col_name} FROM amd_import_batches b WHERE b.id = main.import_batch_id LIMIT 1)",
            tables=("amd_import_batches",),
        )
    scopes = model.scopes
    listed = scopes + literal(",")
    first = cast(func.substr(listed, 1, func.instr(listed, ",") - 1), String)
    value = select(getattr(ImportBatch, name)).where(cast(ImportBatch.id, String) == first).scalar_subquery()
    if name != "source":
        return value
    more = func.length(scopes) - func.length(func.replace(scopes, ",", ""))
    return value + case((more > 0, literal(" (+") + cast(more, String) + literal(")")), else_=literal(""))


__all__ = [
    "DuplicateImportError",
    "set_imported",
    "batch_field",
    "duplicate_imports",
    "file_format_of",
    "finish_batches",
    "library_names",
    "quick_hash",
    "register_batches",
    "stamp_job",
]
