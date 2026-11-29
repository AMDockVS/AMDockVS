"""Read-only windows over the local IPC screening library."""
from __future__ import annotations

from array import array
from bisect import bisect_right
from dataclasses import dataclass
from itertools import accumulate
from operator import attrgetter
from pathlib import Path

from ms_flow.core.data import catalog, container
from ms_flow.core.data.shard import read_rows
from ms_flow.query import QuerySpec, db_pages
from ms_flow.strata import RecordRange, RecordRanges, record_id as resolve_id

from amdockvs.core.constants import TABLE_IMPORT_BATCHES
from amdockvs.core.vocab import FileFormat, MoleculeUsageClass
from amdockvs.io.shards import FORMAT_FOR_KIND, shard_key


@dataclass(frozen=True, slots=True)
class ShardMolecule:
    id: int
    name: str
    source: str
    format: str
    structure: tuple[bytes, str]
    container_path: str
    container_id: int
    shard_index: int
    strata_id: int | None = None

    is_ligand = True

    @property
    def display_id(self) -> int:
        return self.id if self.strata_id is None else self.strata_id
    usage_class = MoleculeUsageClass.GENERAL

    @property
    def preview_key(self) -> tuple[str, int]:
        return self.container_path, self.id


@dataclass(frozen=True, slots=True)
class _MoleculeShard:
    path: str
    container_id: int
    number: int
    count: int
    scope: int | None
    source: str
    input_format: str
    stored_format: str
    record_ids: array | None
    base_id: int
    slot_count: int
    ranges: tuple[RecordRange, ...]

    def read(self, offset: int, size: int, *, local_id: int | None = None) -> list[ShardMolecule]:
        table = read_rows(self.path, [self.number])
        if self.record_ids is not None:
            import pyarrow as pa
            import pyarrow.compute as pc

            table = table.filter(pc.is_in(table["id"], pa.array(self.record_ids, type=table["id"].type)))
        if table["record"].null_count:
            table = table.filter(table["record"].is_valid())
        if local_id is not None:
            import pyarrow.compute as pc

            table = table.filter(pc.equal(table["id"], local_id))
        records = table.slice(offset, size).to_pylist()
        if local_id is None and len(records) != size:
            raise ValueError("The shard changed. Reload the molecule list.")
        stem = Path(self.source).stem
        is_smiles = self.stored_format == FileFormat.SMILES
        kind = "smi" if is_smiles else self.stored_format
        rows = []
        for row in records:
            record_id, record = row["id"], row["record"]
            if isinstance(record, bytes):
                data = record
                text = record.decode("utf-8", "replace")
            else:
                data = record.encode("utf-8")
                text = record
            if is_smiles:
                parts = text.split(maxsplit=1)
                name = parts[1].strip() if len(parts) == 2 else ""
            else:
                name = text.partition("\n")[0].strip()
            if not name:
                source_index = row.get("source_index")
                name = f"{stem}_{source_index if source_index is not None else record_id}"
            # AMDock source shards have an import scope. Unscoped files still need disjoint UI ids.
            if self.scope is not None:
                key = shard_key(self.scope, record_id)
            else:
                shard_id = catalog.shard_id(self.container_id, self.number)
                key = (1 << 64) + (shard_id << 32) + record_id
            rows.append(ShardMolecule(
                key, name, self.source, self.input_format, (data, kind),
                self.path, self.container_id, self.number,
                resolve_id(self.ranges, record_id) if self.ranges else None,
            ))
        return rows


class ShardMoleculeIndex:
    """Snapshot of the active local shards, with cumulative counts for direct scrollbar jumps."""

    def __init__(self, project_db) -> None:
        shards = [row for row in catalog.shards(project_db) if row["n_records"]]
        batches = {
            row["id"]: (row["source"], row["format"])
            for row in db_pages(project_db, QuerySpec(
                table=TABLE_IMPORT_BATCHES, fields=("id", "source", "format")))
        } if shards else {}
        formats = {}
        self._ranges = RecordRanges(project_db)
        self._by_scope: dict[int, list[_MoleculeShard]] = {}
        self._shards: list[_MoleculeShard] = []
        for row in shards:
            path = row["path"]
            if path not in formats:
                info, _ = container.read_index_table(path)
                formats[path] = FORMAT_FOR_KIND.get((info.get("app") or {}).get("kind"), "")
            stored_format = formats[path]
            source, input_format = batches.get(row["scope"], (path, stored_format))
            ids = row.get("record_ids")
            scope = row["scope"]
            ranges = self._ranges.for_scope(scope)
            item = _MoleculeShard(
                path, row["file_id"], row["shard_index"], row["n_records"], row["scope"], source or path,
                input_format or stored_format, stored_format, array("Q", ids) if ids is not None else None,
                row["base_id"], row["slot_count"], ranges,
            )
            self._shards.append(item)
            if ranges:
                self._by_scope.setdefault(scope, []).append(item)
        for group in self._by_scope.values():
            group.sort(key=attrgetter("base_id"))
        # Offsets span the whole library. Each shard carries the container path it belongs to.
        self._ends = list(accumulate(shard.count for shard in self._shards))
        self.total = self._ends[-1] if self._ends else 0

    def by_strata_id(self, identifier: int) -> ShardMolecule | None:
        """Find an active molecule, or None for an unfilled or excluded position."""
        source = self._ranges.source(identifier)
        if source is None:
            return None
        scope, local_id = source
        group = self._by_scope.get(scope, ())
        index = bisect_right(group, local_id, key=attrgetter("base_id")) - 1
        if index < 0:
            return None
        shard = group[index]
        if local_id >= shard.base_id + shard.slot_count:
            return None
        rows = shard.read(0, 1, local_id=local_id)
        return rows[0] if rows else None

    def page(self, offset: int, size: int) -> list[ShardMolecule]:
        rows = []
        index = bisect_right(self._ends, offset)
        while index < len(self._shards) and len(rows) < size:
            start = self._ends[index - 1] if index else 0
            local = offset - start
            take = min(size - len(rows), self._ends[index] - offset)
            rows.extend(self._shards[index].read(local, take))
            offset += take
            index += 1
        return rows
