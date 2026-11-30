"""Versioned Strata tables for saved clustering plots and member rankings."""
from __future__ import annotations

from itertools import batched
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

from ms_flow.core.data import catalog, container


def _key(run_id: str) -> str:
    return f"amdock:clustering:{run_id}"


def _role(db, run_id: str) -> str | None:
    with db.engine.connect() as conn:
        return conn.exec_driver_sql("SELECT value FROM ms_project_meta WHERE key=?", (_key(run_id),)).scalar()


def legacy_path(db, run_id: str) -> Path:
    return Path(db.db_path).parent / "clustering_runs" / f"{run_id}.parquet"


def exists(db, run_id: str) -> bool:
    return _role(db, run_id) is not None or legacy_path(db, run_id).is_file()


def stage(folder, frame) -> list[Path]:
    import pyarrow as pa

    table = pa.Table.from_pandas(frame, preserve_index=False)
    table = table.replace_schema_metadata({**(table.schema.metadata or {}), b"amdock:evr": json.dumps(
        frame.attrs.get("evr") or []).encode()})
    pieces = table.to_batches(max_chunksize=8192) or [None]
    paths = []
    offset = 0
    for group in batched(pieces, 512):
        path = Path(folder) / f"graph-{uuid4().hex}.arrows"
        writer = container.Appender.create(path, table.schema, durable=False)
        entries = []
        for batch in group:
            count = batch.num_rows if batch is not None else 0
            entries.append(container.encode(table.schema, [] if batch is None else [batch],
                dict(base_id=offset, slot_count=count, n_records=count)))
            offset += count
        writer.commit(entries)
        paths.append(path)
    return paths


def publish(db, run_id: str, parts) -> None:
    role = f"clustering:{run_id}-{uuid4().hex[:12]}"
    parts = [Path(path) for path in parts]
    try:
        with catalog.ContainerWriter(db, parts[0].parent, role=role, generation_id=None) as writer:
            receipts = [catalog.file_row(path, generation_id=None, role=role, part=str(i))
                        for i, path in enumerate(parts)]
            for result in writer.commit_parts(receipts):
                if result.get("error"):
                    raise RuntimeError(result["error"])
        with db.engine.begin() as conn:
            conn.exec_driver_sql("BEGIN IMMEDIATE")
            previous = conn.exec_driver_sql("SELECT value FROM ms_project_meta WHERE key=?", (_key(run_id),)).scalar()
            conn.exec_driver_sql("INSERT INTO ms_project_meta VALUES (?,?) ON CONFLICT(key) DO UPDATE SET value=excluded.value",
                                 (_key(run_id), role))
    except BaseException:
        catalog.remove(db, role)
        raise
    if previous:
        catalog.remove(db, previous)


def write(db, run_id: str, frame) -> None:
    scratch = Path(db.db_path).parent / "tmp"
    scratch.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=scratch) as tmp:
        publish(db, run_id, stage(tmp, frame))


def read(db, run_id: str, *, columns=None, old_path=None):
    import pandas as pd
    import pyarrow as pa

    for _ in range(3):
        role = _role(db, run_id)
        if role is None:
            path = Path(old_path) if old_path else legacy_path(db, run_id)
            return pd.read_parquet(path, columns=columns) if path.is_file() else None
        tables = []
        try:
            for row in catalog.files(db, catalog.shard_spec(role=role, generation_id=None, location="")):
                info, entries = container.read_index(row["path"])
                tables.extend(container.iter_tables(row["path"], info, entries, columns))
            if not tables:
                raise FileNotFoundError(f"No data for snapshot {role}")
            break
        except FileNotFoundError:
            if _role(db, run_id) == role:
                raise
    else:
        raise RuntimeError(f"Clustering snapshot {run_id} changed while being read")
    table = pa.concat_tables(tables)
    frame = table.to_pandas()
    frame.attrs["evr"] = json.loads((table.schema.metadata or {}).get(b"amdock:evr", b"[]"))
    return frame


def remove(db, run_id: str) -> None:
    with db.engine.begin() as conn:
        role = conn.exec_driver_sql("DELETE FROM ms_project_meta WHERE key=? RETURNING value", (_key(run_id),)).scalar()
    if role:
        catalog.remove(db, role)
