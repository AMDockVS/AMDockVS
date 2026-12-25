"""What the filter workers run. Light at import: no Qt, no SQL (see test_light_workers)."""
from __future__ import annotations

import json
from time import monotonic
from pathlib import Path
from typing import Any
from uuid import UUID

import pyarrow as pa
import pyarrow.compute as pc
from ms_flow.strata_layout import resolve_path
from pydantic import BaseModel

from amdockvs.chemistry import nvmolkit
from amdockvs.chemistry.filtering import (SmallMoleculeFilterCriteria, SmallMoleculeFilterOperator as OP,
                                           molecule_pains_matches)
from amdockvs.core.jobs import task
from amdockvs.molecules.scopes import MoleculeScope


class FilterJobParams(BaseModel):
    directory: str
    generation: str
    scope: dict[str, Any]
    criteria: dict[str, Any]
    exclusion_reason_prefix: str = ""
    compute_missing: bool = True
    persist_descriptors: bool = True
    action: str = ""
    reason: str = ""
    set_name: str = ""
    containers: list[tuple[int, str, int, int]] | None = None
    ipc_results: bool = True


def _root(project_db_path):
    return Path(project_db_path).parent / "cache" / "filter-previews"


def _work_dir(project_db_path, name):
    if Path(name).name != name or not name.startswith("molecule-filter-"):
        raise ValueError("Invalid filter preview directory.")
    return _root(project_db_path) / name


def _saved_index(directory):
    from amdockvs.molecules.filter_index import OUTCOMES

    marker = directory / "generation"
    return _outcomes(directory, marker.read_text()) if marker.is_file() else directory / OUTCOMES


def _outcomes(directory, generation):
    return directory / f"outcomes-{UUID(hex=generation).hex}.arrows"


def _write_json(path, value):
    partial = path.with_suffix(".partial.json")
    partial.write_text(json.dumps(value))
    partial.replace(path)


def _check_current(directory, params):
    marker = directory / "generation"
    if not marker.is_file() or marker.read_text() != params.generation or (directory / "cancelled").exists():
        raise RuntimeError("The filter job was cancelled or superseded.")


def _work(directory, params):
    return directory / f"work-{UUID(hex=params.generation).hex}"


def _scope_and_criteria(params):
    return MoleculeScope(**params.scope), SmallMoleculeFilterCriteria.from_mapping(params.criteria)


@task(executor="compute")
def preview_filter_part(payload, progress_cb):
    if "relay" in payload:
        return payload["relay"]
    if "pains_shards" in payload or "pains_parts" in payload:
        return _finish_pains(payload, progress_cb)
    from ms_flow.api import ProjectStore

    from ms_flow.strata import Table, encode_shard

    from amdockvs.molecules.filtering import build_preview_part

    project = ProjectStore.open_cached(payload["project_db_path"])
    params = FilterJobParams.model_validate(payload["params"])
    directory = _work_dir(project.db_path, params.directory)
    scope, criteria = _scope_and_criteria(params)
    cid, raw_path, start, stop = payload["span"]
    file_path = resolve_path(project, raw_path)
    number = payload["part"]

    def check():
        _check_current(directory, params)

    check()
    file = Table.file(file_path)
    index = file.index
    if stop > index.num_rows:
        raise RuntimeError("A molecule container changed during the filter preview.")
    entries = index.slice(start, stop - start).to_pylist()
    visited = sum(entry["n_records"] for entry in entries if not entry["retired"])
    counts, table = build_preview_part(
        project, scope, criteria, exclusion_reason_prefix=params.exclusion_reason_prefix,
        compute_missing=params.compute_missing, sources=[(cid, file, entries)],
        total=visited, check=check, progress=progress_cb,
        defer_pains=payload.get("defer_pains", False),
    )
    if "graph" in table.column_names:
        if table["graph"].null_count < table.num_rows:
            return {"prepared": encode_shard(table, base_id=number, meta={"visited": visited, **counts})}
        table = table.drop_columns(["graph"])
    return encode_shard(table, base_id=number, meta={"visited": visited, **counts})


def _finish_pains(payload, progress):
    from ms_flow.strata import decode_shard, encode_shard, unpack_table

    from amdockvs.molecules.filter_index import OUTCOME_SCHEMA, PREPARED_SCHEMA

    if "pains_shards" in payload:
        parts = [(attrs, decode_shard(PREPARED_SCHEMA, raw)) for attrs, raw in payload["pains_shards"]]
    else:  # already-journaled inputs contain a complete IPC stream
        parts = [(attrs, unpack_table(raw)) for attrs, raw in payload["pains_parts"]]
    graphs = pa.chunked_array([chunk for _, table in parts for chunk in table["graph"].chunks],
                              type=pa.binary()).drop_null()
    alerts = nvmolkit.pains_alerts(graphs) if payload["use_gpu"] else None
    backend = "nvMolKit" if alerts is not None else "RDKit"
    if alerts is None:
        from rdkit import Chem

        alerts = (molecule_pains_matches(Chem.Mol(graph.as_py())) for graph in graphs)

    matches = iter(alerts)
    operators = payload["pains_ops"]
    out = []
    for attrs, table in parts:
        counts = json.loads(attrs["meta"])
        has_graph = pc.is_valid(table["graph"]).combine_chunks()
        hits = [next(matches) for _ in range(table.num_rows - table["graph"].null_count)]
        passed = pa.array([all(bool(row) == (op == OP.HAS_ANY) for op in operators) for row in hits], pa.bool_())
        passed = pc.replace_with_mask(pa.repeat(pa.scalar(False), table.num_rows), has_graph, passed)
        verdict = table["verdict"]
        evaluated = pc.and_(has_graph, pc.fill_null(pc.not_equal(verdict, -2), True))
        verdict = pc.if_else(evaluated, pc.if_else(passed, verdict, pa.scalar(0, pa.int8())),
                             pc.if_else(has_graph, pa.scalar(-1, pa.int8()), verdict))
        properties = table["properties"]
        counts["computed"] += pc.sum(pc.and_(has_graph, pc.is_null(properties))).as_py() or 0
        fields = {field.name: pc.struct_field(properties, field.name) for field in properties.type}
        updates = pa.array([json.dumps(list(row)) for row in hits], pa.string())
        fields["pains_matches_json"] = pc.replace_with_mask(fields["pains_matches_json"], has_graph, updates)
        properties = pa.StructArray.from_arrays([value.combine_chunks() for value in fields.values()],
                                                fields=list(properties.type),
                                                mask=pc.and_(pc.is_null(properties), pc.invert(has_graph)).combine_chunks())
        counts["matched"] += pc.sum(pc.and_(evaluated, pc.equal(verdict, 1))).as_py() or 0
        counts["nonmatched"] += pc.sum(pc.and_(evaluated, pc.equal(verdict, 0))).as_py() or 0
        counts["pains_backend"] = backend
        result = pa.Table.from_arrays([table["id"], verdict, table["payload"], properties], schema=OUTCOME_SCHEMA)
        out.append(encode_shard(result, base_id=attrs["base_id"], meta=counts))
        progress(100.0 * len(out) / len(parts))
    return {"finished": out}


@task(executor="thread")
def run_filter_application(payload):
    from ms_flow.api import ProjectStore
    from ms_flow.strata import Table

    from amdockvs.molecules.filtering import apply_preview

    path = Path(payload["project_db_path"])
    params = FilterJobParams.model_validate(payload)
    directory = _work_dir(path, params.directory)
    scope, criteria = _scope_and_criteria(params)

    def check():
        _check_current(directory, params)

    check()
    store = ProjectStore.open_at(path, storage_mode="strata")
    try:
        index = _saved_index(directory)
        if (directory / "applied.json").exists():
            return
        summary = json.loads((directory / "summary.json").read_text())
        total = summary["nonmatched" if params.action == "enrich" else "matched"]
        last = [0.0]

        def progress(done, force=False):  # what the Molecule Filter's bar polls, as in the preview
            if force or monotonic() - last[0] >= 0.25:
                last[0] = monotonic()
                _write_json(directory / "progress.json", {
                    "done": done, "total": total, "stage": "Applying", "visited": done, "library_total": total,
                    "percent": 100 * min(done, total) / max(1, total)})

        progress(0, force=True)
        result = apply_preview(store, index, scope, criteria, check=check, progress=progress,
                               exclusion_reason_prefix=params.exclusion_reason_prefix,
                               action=params.action, reason=params.reason, set_name=params.set_name)
        _write_json(directory / "applied.json", result)
        Table.file(index).unlink()
    finally:
        store.dispose()
