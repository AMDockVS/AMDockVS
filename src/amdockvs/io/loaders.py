from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Any, Iterator, Mapping

from amdockvs.io._common import normalize_context, normalize_kind, normalize_molecule_kind, normalize_role
from amdockvs.io.parsers import iter_record_offsets, iter_record_spans
from amdockvs.io.payloads import ImportBatchPayload, ImportPrefilterPolicy

# Byte-based chunking: each chunk carries ~this many bytes of RAW input. Because
# chunks are sized by bytes (not molecule count), total_chunks ≈ file_size /
# IMPORT_CHUNK_BYTES is knowable O(1) up front, and progress tracks bytes
# consumed regardless of how many molecules survive filtering.
#
# 4MB (not 1MB): the single-threaded executor loop has a fixed per-chunk cost
# (payload encode + dispatch + result handling), so fewer/larger chunks raise
# molecule throughput and keep the CPU pool fed. Measured ~2.4x on a multi-file
# HDD import going 1MB→8MB; 4MB is the balance vs per-chunk memory/retry size.
IMPORT_CHUNK_BYTES = 4 * 1024 * 1024

# Ramp-up: the first chunks are deliberately tiny so the first molecules reach the table in
# well under a second. A full 1000-record chunk takes ~5-7s to parse+store, which is why an
# import used to look frozen at the start. Throughput is unaffected — only these first
# ~300 records are chunked small, the rest use the caller's batch_size.
IMPORT_RAMP_UP_SIZES = (32, 256)


def source_version(path: Path) -> list[int]:
    stat = path.stat()
    return [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]


def verify_source_version(path: Path, expected: list[int]) -> None:
    if source_version(path) != expected:
        raise ValueError(f"Import source changed since submission: {path}")


def _read_manifest_ranges(path: Path):
    with path.open(encoding="utf-8") as file:
        next(file)  # the parser configuration is in the header
        for line in file:
            yield json.loads(line)


def _import_range_plan(path, kind, cap, chunk_bytes, manifest_dir, version, record_limit, ramp):
    manifest = None
    if manifest_dir is not None and version is not None:
        verify_source_version(path, version)
        key = json.dumps([1, str(path), version, kind, record_limit, chunk_bytes, ramp]).encode()
        manifest = manifest_dir / f"{hashlib.sha256(key).hexdigest()}.jsonl"
        try:
            with manifest.open(encoding="utf-8") as file:
                input_format, parse_config = json.loads(file.readline())
            return input_format, parse_config, _read_manifest_ranges(manifest)
        except FileNotFoundError:
            pass

    input_format, parse_config, blocks = iter_record_offsets(kind=kind, file_path=path)
    if blocks is None:
        return input_format, parse_config, None
    ranges = _grouped(blocks, cap, chunk_bytes)
    if manifest is None:
        return input_format, parse_config, ranges

    manifest.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=manifest.parent, delete=False) as file:
        temporary = Path(file.name)
        try:
            file.write(json.dumps((input_format, parse_config)) + "\n")
            for span in ranges:
                file.write(json.dumps(span, separators=(",", ":")) + "\n")
            verify_source_version(path, version)
            file.flush()
            os.fsync(file.fileno())
            file.close()
            temporary.replace(manifest)
        finally:
            temporary.unlink(missing_ok=True)
    return input_format, parse_config, _read_manifest_ranges(manifest)


def estimate_total_chunks(file_size_bytes: int) -> int:
    return max(1, math.ceil(max(0, int(file_size_bytes)) / IMPORT_CHUNK_BYTES))


def estimate_record_chunks(records: int, batch_size: int, *, ramp: bool = True) -> int:
    """Chunks the record cap alone yields for ``records``, ramp-up included. This must not
    exceed what the feed really emits: a job whose declared total is unreachable never
    completes — so `ramp` here must match the `ramp` the feed runs with."""
    normalized_batch_size = max(1, int(batch_size))
    remaining = max(0, int(records))
    chunks = 0
    for ramp_size in (IMPORT_RAMP_UP_SIZES if ramp else ()):
        if remaining <= 0:
            break
        remaining -= min(remaining, normalized_batch_size, ramp_size)
        chunks += 1
    return max(1, chunks + math.ceil(remaining / normalized_batch_size))


def stream_import_payload_batches(
    *,
    kind: str,
    file_path: str | Path,
    storage_dir: str | Path,
    batch_size: int,
    primary_role: str = "",
    primary_context: str = "general",
    molecule_kind: str = "unknown",
    prefilter: ImportPrefilterPolicy | Mapping[str, Any] | None = None,
    extra_data_patch: Mapping[str, Any] | None = None,
    binding_site_specs: list[Mapping[str, Any]] | None = None,
    import_batch_id: int | None = None,
    chunk_bytes: int = IMPORT_CHUNK_BYTES,
    ramp: bool = True,
    manifest_dir: Path | None = None,
    expected_source_version: list[int] | None = None,
) -> Iterator[dict[str, Any]]:
    normalized_kind = normalize_kind(kind)
    source_path = Path(file_path).expanduser().resolve()
    if not source_path.exists() or not source_path.is_file():
        raise FileNotFoundError(f"Input file does not exist: {source_path}")

    normalized_batch_size = max(1, batch_size)
    normalized_storage_dir = Path(storage_dir).expanduser().resolve()
    normalized_prefilter = None if prefilter is None else ImportPrefilterPolicy.model_validate(prefilter)
    normalized_extra_data_patch = dict(extra_data_patch or {})
    normalized_binding_site_specs = [dict(item) for item in list(binding_site_specs or [])]
    # Only a cheap byte-level split here — RDKit parsing happens in the worker. And only the
    # offsets survive the split: the text is re-read from the file in the worker.
    def _cap(emitted: int) -> int:
        ramp_size = IMPORT_RAMP_UP_SIZES[emitted] if ramp and emitted < len(IMPORT_RAMP_UP_SIZES) else normalized_batch_size
        return min(normalized_batch_size, ramp_size)

    normalized_chunk_bytes = max(1, int(chunk_bytes))
    input_format, parse_config, ranges = _import_range_plan(
        source_path, normalized_kind, _cap, normalized_chunk_bytes, manifest_dir,
        expected_source_version, normalized_batch_size, ramp,
    )

    def _span(first: int, count: int, offset: int, end: int, records: list) -> dict[str, Any]:
        return ImportBatchPayload(
            kind=normalized_kind,
            file_path=source_path,
            storage_dir=normalized_storage_dir,
            input_format=input_format,
            primary_role=normalize_role(primary_role),
            primary_context=normalize_context(primary_context),
            molecule_kind=normalize_molecule_kind(molecule_kind, kind=normalized_kind),
            prefilter=normalized_prefilter,
            extra_data_patch=normalized_extra_data_patch,
            binding_site_specs=normalized_binding_site_specs,
            import_batch_id=import_batch_id,
            span_offset=offset,
            span_end=end,
            span_first_index=first,
            span_count=count,
            records=records,
            parse_config=dict(parse_config),
        ).model_dump(mode="json")

    def _payload(records: list[dict[str, Any]]) -> dict[str, Any]:
        spanned = [record for record in records if "offset" in record]
        if spanned:
            return _span(int(spanned[0]["source_index"]), len(spanned), int(spanned[0]["offset"]),
                         int(spanned[-1]["end"]), [])
        return _span(0, 0, -1, -1, list(records))

    if ranges is not None:
        for first, count, offset, end in ranges:
            yield _span(first, count, offset, end, [])
        return
    _fmt, _cfg, record_iter = iter_record_spans(kind=normalized_kind, file_path=source_path)
    batch: list[dict[str, Any]] = []
    batch_bytes = 0
    emitted = 0
    for record in record_iter:
        record_bytes = (
            int(record["end"]) - int(record["offset"])
            if "offset" in record
            else len(str(record.get("raw") or ""))
        )
        record_cap = _cap(emitted)
        # Whichever cap hits first closes the chunk. Which of the two is the *intended* one is
        # the caller's choice of values: the row import sizes by bytes (a chunk is a parse
        # task), a shard import sizes by records (a shard is a batch, and a batch must not be
        # split across two files) and leaves the byte budget as a guard against huge records.
        if batch and (batch_bytes + record_bytes > normalized_chunk_bytes or len(batch) >= record_cap):
            yield _payload(batch)
            emitted += 1
            batch = []
            batch_bytes = 0
        batch.append(dict(record))
        batch_bytes += record_bytes
    if batch:
        yield _payload(batch)


def _grouped(blocks, cap, chunk_bytes: int) -> Iterator[tuple[int, int, int, int]]:
    """(first index, count, offset, end) of each chunk from blocks of record (starts, ends): the
    caps of the per-record loop above (``cap(emitted)`` records, ``chunk_bytes`` of records, at
    least one), with a numpy step per chunk instead of a Python step per record."""
    import numpy as np

    starts = ends = np.empty(0, np.int64)
    index = emitted = 0
    blocks = iter(blocks)
    more = True
    while True:
        limit = cap(emitted)
        while more and len(starts) < limit:
            block = next(blocks, None)
            if block is None:
                more = False
            else:
                starts, ends = np.concatenate((starts, block[0])), np.concatenate((ends, block[1]))
        if not len(starts):
            return
        sizes = np.cumsum(ends[:limit] - starts[:limit])
        count = max(1, int(np.searchsorted(sizes, chunk_bytes, side="right")))
        yield index, count, int(starts[0]), int(ends[count - 1])
        starts, ends = starts[count:], ends[count:]
        index, emitted = index + count, emitted + 1


__all__ = [
    "stream_import_payload_batches",
    "estimate_total_chunks",
    "estimate_record_chunks",
    "IMPORT_CHUNK_BYTES",
    "IMPORT_RAMP_UP_SIZES",
]
