from __future__ import annotations

from typing import Any

from amdockvs.core.payloads import payload_store


def read_source_properties(project: Any, payload_id: int | None, source_index: int) -> dict[str, str]:
    """Load one molecule's imported SDF tags from its batch's payload
    (molecules.properties_payload_id, written by offload_source_properties).

    Filtered by source_index, so the batch's other molecules are skipped. Returns {} if the
    molecule had no tags — callers treat missing properties as "none", not an error.
    """
    if not payload_id:
        return {}

    store = payload_store(project)
    identifier = int(payload_id)
    data = store.get(identifier)
    if store.kinds([identifier]).get(identifier) == "arrow":
        import pyarrow.compute as pc
        import pyarrow.ipc as ipc

        with ipc.open_stream(data) as reader:
            table = reader.read_all()
        table = table.filter(pc.equal(table["source_index"], int(source_index)))
    else:
        import io

        import pyarrow.parquet as pq

        table = pq.read_table(io.BytesIO(data), columns=["key", "value"],
                              filters=[("source_index", "=", int(source_index))])
    return dict(zip(map(str, table.column("key").to_pylist()), map(str, table.column("value").to_pylist())))


__all__ = ["read_source_properties"]
