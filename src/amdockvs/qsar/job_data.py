"""Intermediate training tables passed to jobs as Strata files."""
from __future__ import annotations

import json
from pathlib import Path

from ms_flow.strata import Table


def stage_split(path, *, ids, y, is_test, folds, groups) -> None:
    import pyarrow as pa

    columns = {"ids": pa.array(ids, pa.int64()), "y": pa.array(y),
               "is_test": pa.array(is_test, pa.bool_()), "folds": pa.array(folds, pa.int64())}
    if groups is not None:
        columns["groups"] = pa.array([str(group) for group in groups])
    table = pa.table(columns)
    Table.write_batches(path, table.schema, table.to_batches(max_chunksize=8192))


def stage_design(path, *, split, index, rows, names, ad_fps, ad_radius, ad_nbits) -> None:
    import numpy as np
    import pyarrow as pa

    selected = {name: pa.array(split[name][index]) for name in ("ids", "y", "is_test", "folds")}
    if split["groups"].size:
        selected["groups"] = pa.array(split["groups"][index])
    selected["ad_fp"] = pa.array([ad_fps.get(int(mid)) for mid in split["ids"][index]],
                                 type=pa.binary((ad_nbits + 7) // 8))
    features = pa.float64() if names else pa.uint8()
    width = len(rows[0])
    schema = pa.schema([*(pa.field(name, column.type) for name, column in selected.items()),
                        pa.field("x", pa.list_(features, width))], metadata={
        "names": json.dumps(names), "ad_radius": str(ad_radius), "ad_nbits": str(ad_nbits),
    })

    def batches():
        for start in range(0, len(rows), 8192):
            chunk = np.asarray(rows[start:start + 8192], dtype=features.to_pandas_dtype())
            vectors = pa.FixedSizeListArray.from_arrays(pa.array(chunk.ravel(), type=features), width)
            yield pa.record_batch([*(col.slice(start, len(chunk)) for col in selected.values()), vectors],
                                  schema=schema)

    Table.write_batches(path, schema, batches())


def read_inputs(path, *, sidecar=None) -> dict:
    import numpy as np
    import pyarrow as pa

    if Path(path).suffix == ".npz":  # older job journals keep their NumPy inputs
        with np.load(path, allow_pickle=False) as old:
            return dict(old)

    file = Table.file(path, sidecar=sidecar)
    table = pa.Table.from_batches(file.batches(), schema=file.schema)
    data = {name: table[name].to_numpy() for name in ("ids", "y", "is_test", "folds")}
    data["groups"] = (np.asarray(table["groups"].to_pylist(), dtype=str) if "groups" in table.column_names
                      else np.empty(0, dtype=str))
    if "x" in table.column_names:
        vectors = table["x"].combine_chunks()
        data["x"] = vectors.values.to_numpy().reshape(len(vectors), vectors.type.list_size)
        meta = table.schema.metadata
        data["names"] = np.asarray(json.loads(meta[b"names"]))
        data["ad_radius"], data["ad_nbits"] = int(meta[b"ad_radius"]), int(meta[b"ad_nbits"])
        fingerprints = table["ad_fp"].drop_null().combine_chunks()
        width = fingerprints.type.byte_width
        data["ad_fp"] = np.frombuffer(fingerprints.buffers()[1], dtype=np.uint8,
                                      count=len(fingerprints) * width,
                                      offset=fingerprints.offset * width).reshape(-1, width)
    return data
