"""Read-only windows over the local IPC screening library."""
from __future__ import annotations

from array import array
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import accumulate
from operator import attrgetter
from pathlib import Path

from ms_flow.core.data import catalog, container
from ms_flow.core.data.exclusions import active_exclusions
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
    """Container counts first, with bounded lazy indexes for the containers visited."""

    def __init__(self, project_db) -> None:
        self._db = project_db
        self._cuts = active_exclusions(project_db)
        self._ranges = RecordRanges(project_db)
        self._containers = [
            row for row in catalog.files(project_db, catalog.shard_spec(
                location="", status__in=list(catalog.READABLE),
            )) if row["n_shards"] and row["n_active"]
        ]
        self._container_ends = list(accumulate(row["n_active"] for row in self._containers))
        self.total = self._container_ends[-1] if self._container_ends else 0
        self._load = lru_cache(maxsize=8)(self._load_container)

    def _load_container(self, index):
        file = self._containers[index]
        spec = catalog.shard_spec(id=file["id"], generation_id=file["generation_id"], role=file["role"])
        physical = catalog.shards(self._db, spec, whole=True)
        shards = [row for row in self._cuts.narrow(
            row for row in physical if not file["n_rows"] or row["shard_index"] < file["n_rows"]
        ) if row["n_records"]]
        scopes = {row["scope"] for row in shards if row["scope"] is not None}
        batches = {
            row["id"]: (row["source"], row["format"])
            for row in db_pages(self._db, QuerySpec(
                table=TABLE_IMPORT_BATCHES, fields=("id", "source", "format"),
                filters={"id__in": sorted(scopes)},
            ))
        } if scopes else {}
        info, _ = container.read_index_table(file["path"])
        stored_format = FORMAT_FOR_KIND.get((info.get("app") or {}).get("kind"), "")
        items = []
        by_scope = defaultdict(list)
        for row in shards:
            path = row["path"]
            source, input_format = batches.get(row["scope"], (path, stored_format))
            ids = row.get("record_ids")
            scope = row["scope"]
            ranges = self._ranges.for_scope(scope)
            item = _MoleculeShard(
                path, row["file_id"], row["shard_index"], row["n_records"], row["scope"], source or path,
                input_format or stored_format, stored_format, array("Q", ids) if ids is not None else None,
                row["base_id"], row["slot_count"], ranges,
            )
            items.append(item)
            if ranges:
                by_scope[scope].append(item)
        ends = list(accumulate(shard.count for shard in items))
        if (ends[-1] if ends else 0) != file["n_active"]:
            raise ValueError("The container changed. Reload the molecule list.")
        for group in by_scope.values():
            group.sort(key=attrgetter("base_id"))
        return items, ends, by_scope

    def by_strata_id(self, identifier: int) -> ShardMolecule | None:
        """Find an active molecule, or None for an unfilled or excluded position."""
        source = self._ranges.source(identifier)
        if source is None:
            return None
        scope, local_id = source
        prefix = str(scope)
        for index, file in enumerate(self._containers):
            if file["scopes"] and prefix not in file["scopes"].split(","):
                continue
            _, _, by_scope = self._load(index)
            group = by_scope.get(scope, ())
            position = bisect_right(group, local_id, key=attrgetter("base_id")) - 1
            if position >= 0:
                shard = group[position]
                if local_id < shard.base_id + shard.slot_count:
                    rows = shard.read(0, 1, local_id=local_id)
                    if rows:
                        return rows[0]
        return None

    def page(self, offset: int, size: int) -> list[ShardMolecule]:
        if offset < 0:
            raise ValueError("negative molecule offset")
        rows = []
        at = bisect_right(self._container_ends, offset)
        while at < len(self._containers) and len(rows) < size:
            start = self._container_ends[at - 1] if at else 0
            local = offset - start
            items, ends, _ = self._load(at)
            index = bisect_right(ends, local)
            while index < len(items) and len(rows) < size:
                shard_start = ends[index - 1] if index else 0
                take = min(size - len(rows), ends[index] - local)
                rows.extend(items[index].read(local - shard_start, take))
                offset += take
                local += take
                index += 1
            at += 1
        return rows
