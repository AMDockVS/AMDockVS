"""Linked input locations for local molecule rows. Results use the local stores."""
from __future__ import annotations

from collections import defaultdict

import pyarrow as pa
from ms_flow.strata import ContainerReferences, IdSet, Table, read_places

_LOCATION = pa.struct([
    pa.field("link", pa.string()), pa.field("file", pa.int64()),
    pa.field("shard", pa.int64()), pa.field("row", pa.int64()),
    pa.field("column", pa.string()), pa.field("kind", pa.string()),
])


def input_links(project, group: str):
    return Table.grouped(project, f"input_links:{group}", {group: [pa.field(group, _LOCATION)]},
                         folder=f"molecules/input_links/{group}")


def write_links(project, group: str, entries, retained: ContainerReferences):
    if not entries:
        return
    data = []
    for mid, (place, column, kind) in entries.items():
        link, number, shard, row = retained.keep(place)
        data.append({"id": mid, group: {"link": link, "file": number, "shard": shard, "row": row,
                                       "column": column, "kind": kind}})
    table = input_links(project, group)
    table.write(group, pa.Table.from_pylist(data, schema=table.schema_of(group)))


def linked_places(project, group: str, ids: IdSet):
    if not ids:
        return {}
    rows = input_links(project, group).read([group], ids=ids)
    entries = {mid: ref for mid, ref in zip(rows["id"].to_pylist(), rows[group].to_pylist()) if ref}
    if not entries:
        return {}
    resolved = ContainerReferences.resolve(project, {
        mid: (ref["link"], ref["file"], ref["shard"], ref["row"]) for mid, ref in entries.items()
    })
    return {mid: (place, entries[mid]["column"], entries[mid]["kind"]) for mid, place in resolved.items()}


def read_input_places(entries):
    by_column = defaultdict(dict)
    for mid, (place, column, _kind) in entries.items():
        by_column[column][mid] = place
    return {mid: value for column, places in by_column.items()
            for mid, value in read_places(places, column).items() if value}
