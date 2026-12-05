"""Molsuite jobs and project-local storage for disk-backed filter previews."""
from __future__ import annotations

import hashlib
import json
import shutil
from itertools import batched
from math import ceil
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic, sleep
from typing import Any
from uuid import UUID, uuid4

import pyarrow as pa
import pyarrow.compute as pc
from ms_flow.core.data import catalog, container
from ms_flow.core.database.project import ProjectStore
from ms_flow.strata_layout import resolve_path, store_path
from pydantic import BaseModel

from amdockvs.chemistry.filtering import (SmallMoleculeFilterCriteria, SmallMoleculeFilterField as F,
                                           SmallMoleculeFilterOperator as OP, molecule_pains_matches)
from amdockvs.chemistry import nvmolkit
from amdockvs.core.jobs import job, task, workspaces
from amdockvs.models import MoleculeRecord
from amdockvs.molecules.cut_tasks import reinclude_molecules
from amdockvs.molecules.filter_index import OUTCOME_SCHEMA, OUTCOMES, PREPARED_SCHEMA
from amdockvs.molecules.filtering import (
    apply_preview, build_preview_part, persist_outcome_properties, prepare_preview_scan, cut_ids,
)
from amdockvs.molecules.scopes import MoleculeScope
from amdockvs.project.ipc_scan import decode_shard, encode_shard
from amdockvs.project.molecule_schema import MOLECULE_COLLECTIONS
from amdockvs.project.strata_sinks import strata_graph_handler


SHARDS_PER_PART = 16
ROWS_PER_PART = 4096
GPU_PARTS = 24
PREPARE_WINDOW = 48
GPU_INPUT_BYTES = 24 << 20
PART_TOTALS = ("visited", "scanned", "matched", "nonmatched", "computed", "persisted")
# Parts held until their descriptors are saved, in one publication, before they are committed.
PERSIST_ROWS = 65536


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


class FilterPreview:
    """A saved index, identified by its scope, rules and descriptor preference."""

    def __init__(self, project_db, *, cached=True, **params):
        self.project_path = Path(project_db.db_path)
        root = _root(self.project_path)
        root.mkdir(parents=True, exist_ok=True)
        if cached:
            identity = json.dumps(params, sort_keys=True, separators=(",", ":"))
            digest = hashlib.sha256(identity.encode()).hexdigest()
            self.directory = root / f"molecule-filter-{digest}"
            self._temporary = None
        else:
            self._temporary = TemporaryDirectory(prefix="molecule-filter-", dir=root)
            self.directory = Path(self._temporary.name)
        self.params = {"directory": self.directory.name, **params}

    @property
    def index(self):
        return _saved_index(self.directory)

    def ready(self):
        index = self.index
        return (index.is_file() and (index.suffix == ".db" or container.index_path(index).is_file())
                and (self.directory / "summary.json").is_file() and not self._applied_exists())

    def _applied_exists(self):
        return (self.directory / "applied.json").is_file()

    def bind(self):
        self.params["generation"] = (self.directory / "generation").read_text()

    def begin(self):
        self.directory.mkdir(exist_ok=True)
        marker = self.directory / "generation"
        previous = UUID(hex=marker.read_text()).hex if marker.is_file() else None
        generation = uuid4().hex
        marker.write_text(generation)
        self.params["generation"] = generation
        if previous is not None:
            stale = self.directory / f"work-{previous}"
            if stale.is_dir():
                shutil.rmtree(stale)
            index = _outcomes(self.directory, previous)
            index.unlink(missing_ok=True)
            container.index_path(index).unlink(missing_ok=True)
            (self.directory / f"outcomes-{previous}.partial.db").unlink(missing_ok=True)
        for name in ("summary.json", "applied.json", "progress.json", "cancelled", "outcomes.db", "members.db"):
            (self.directory / name).unlink(missing_ok=True)

    def summary(self):
        return self._read("summary")

    def applied(self):
        return tuple(self._read("applied"))

    def progress(self):
        try:
            return self._read("progress")
        except FileNotFoundError:
            return {"done": 0, "total": 0, "percent": 0, "stage": "Queued"}

    def measured_items(self):
        progress = self.progress()
        return progress.get("visited", 0), progress.get("library_total", 0)

    def _read(self, name):
        return json.loads((self.directory / f"{name}.json").read_text())

    def discard(self):
        if self._temporary is not None:
            self._temporary.cleanup()
        elif self.directory.exists():
            shutil.rmtree(self.directory)


def _work_dir(project_db_path, name):
    if Path(name).name != name or not name.startswith("molecule-filter-"):
        raise ValueError("Invalid filter preview directory.")
    return _root(project_db_path) / name


def _saved_index(directory):
    marker = directory / "generation"
    path = _outcomes(directory, marker.read_text()) if marker.is_file() else directory / OUTCOMES
    legacy = directory / "outcomes.db"
    return legacy if not path.exists() and legacy.exists() else path


def _outcomes(directory, generation):
    return directory / f"outcomes-{UUID(hex=generation).hex}.arrows"


def _write_json(path, value):
    partial = path.with_suffix(".partial.json")
    partial.write_text(json.dumps(value))
    partial.replace(path)


def preview_containers(project_db):
    """Collect only container metadata on submission. Workers read their own shards."""
    files = []
    for role, _ in MOLECULE_COLLECTIONS.values():
        version = catalog.active_version_id(project_db, role)
        if version is None:
            continue
        for row in catalog.files(project_db, catalog.shard_spec(role=role, generation_id=version)):
            if row["n_records"] and row["status"] in catalog.READABLE:
                if row["location"]:
                    raise ValueError("Bring the molecule containers to this machine before previewing the filter.")
                files.append((row["id"], store_path(project_db, row["path"]), row["n_rows"], row["n_records"]))
    return files


def preview_part_count(files):
    return sum(ceil(n_shards / _part_span(n_shards, n_records)) for _, _, n_shards, n_records in files)


def _part_span(n_shards, n_records):
    typical_shard_size = max(1, ceil(n_records / max(1, n_shards)))
    return max(1, min(SHARDS_PER_PART, ROWS_PER_PART // typical_shard_size))


def _check_current(directory, params):
    marker = directory / "generation"
    if not marker.is_file() or marker.read_text() != params.generation or (directory / "cancelled").exists():
        raise RuntimeError("The filter job was cancelled or superseded.")


def _work(directory, params):
    return directory / f"work-{UUID(hex=params.generation).hex}"


def _prepared_path(work, part):
    return work / f"prepared-{part // PREPARE_WINDOW:06d}.arrows"


def _scope_and_criteria(params):
    return MoleculeScope(**params.scope), SmallMoleculeFilterCriteria.from_mapping(params.criteria)


def _progress(directory, stage, done, total, visited, library_total, percent):
    _write_json(directory / "progress.json", {
        "done": done, "total": total, "stage": stage, "percent": percent,
        "visited": visited, "library_total": library_total,
    })


@task(executor="compute")
def preview_filter_part(payload, progress_cb):
    if "relay" in payload:
        return payload["relay"]
    if "pains_parts" in payload:
        return _finish_pains(payload, progress_cb)
    project = ProjectStore.open_cached(payload["project_db_path"])
    params = FilterJobParams.model_validate(payload["params"])
    directory = _work_dir(project.db_path, params.directory)
    work = _work(directory, params)
    scope, criteria = _scope_and_criteria(params)
    cid, raw_path, start, stop = payload["span"]
    file_path = resolve_path(project, raw_path)
    number = payload["part"]

    def check():
        _check_current(directory, params)

    check()
    info, index = container.read_index_table(file_path)
    if stop > index.num_rows:
        raise RuntimeError("A molecule container changed during the filter preview.")
    entries = index.slice(start, stop - start).to_pylist()
    visited = sum(entry["n_records"] for entry in entries if not entry["retired"])
    counts, table = build_preview_part(
        project, scope, criteria, exclusion_reason_prefix=params.exclusion_reason_prefix,
        compute_missing=params.compute_missing, sources=[(cid, file_path, info, entries)],
        snapshot=work / "scan", total=visited, check=check, progress=progress_cb,
        defer_pains=payload.get("defer_pains", False),
    )
    if "graph" in table.column_names:
        if table["graph"].null_count < table.num_rows:
            return {"prepared": encode_shard(table, base_id=number, meta={"visited": visited, **counts})}
        table = table.drop_columns(["graph"])
    return encode_shard(table, base_id=number, meta={"visited": visited, **counts})


def _finish_pains(payload, progress):
    parts = [(attrs, container.unpack_table(raw)) for attrs, raw in payload["pains_parts"]]
    graphs = [graph for _, table in parts for graph in table["graph"].to_pylist() if graph is not None]
    alerts = nvmolkit.pains_alerts(graphs) if payload["use_gpu"] else None
    backend = "nvMolKit" if alerts is not None else "RDKit"
    if alerts is None:
        from rdkit import Chem

        alerts = (molecule_pains_matches(Chem.Mol(graph)) for graph in graphs)

    matches = iter(alerts)
    operators = payload["pains_ops"]
    out = []
    for attrs, table in parts:
        counts = json.loads(attrs["meta"])
        rows = table.to_pylist()
        for row in rows:
            graph = row.pop("graph")
            if graph is None:
                continue
            hits = next(matches)
            if row["properties"] is None:
                counts["computed"] += 1
                row["properties"] = {}
            row["properties"]["pains_matches_json"] = json.dumps(list(hits))
            verdict = row["verdict"]
            if verdict == -2:
                row["verdict"] = -1
                continue
            passed = all(bool(hits) == (operation == OP.HAS_ANY) for operation in operators)
            row["verdict"] = verdict if passed else 0
            counts["matched"] += row["verdict"] == 1
            counts["nonmatched"] += row["verdict"] == 0
        counts["pains_backend"] = backend
        out.append(encode_shard(pa.Table.from_pylist(rows, schema=OUTCOME_SCHEMA), base_id=attrs["base_id"], meta=counts))
        progress(100.0 * len(out) / len(parts))
    return {"finished": out}


class _PreviewWriter:
    """Append the workers' encoded shards directly to the preview container."""

    def __init__(self, params, config):
        self.params = FilterJobParams.model_validate(params)
        self.project = config["project_db"]
        self.directory = _work_dir(self.project.db_path, self.params.directory)
        self.work = _work(self.directory, self.params)
        self.index = _outcomes(self.directory, self.params.generation)
        self.expected = preview_part_count(self.params.containers or ())
        self.total = sum(row[3] for row in self.params.containers or ())
        self.last_progress = 0.0
        self.appender = None
        self.done = set()
        self.counts = dict.fromkeys(PART_TOTALS, 0)
        self.prepared = None
        self.prepared_ids = set()
        self.persist = self.params.compute_missing and self.params.persist_descriptors
        self.held = {}

    def _check(self):
        _check_current(self.directory, self.params)

    def _open(self):
        if self.appender is None:
            if container.index_path(self.index).exists():
                self.appender = container.Appender(self.index)
                for shard in self.appender.rows:
                    self._record(shard)
            else:
                self.index.unlink(missing_ok=True)
                self.appender = container.Appender.create(self.index, OUTCOME_SCHEMA)

    def _record(self, attrs):
        self.done.add(attrs["base_id"])
        meta = json.loads(attrs["meta"])
        for name in PART_TOTALS:
            self.counts[name] += meta.get(name, 0)

    def write(self, results):
        self._check()
        self._open()
        complete = []
        for result in results:
            if isinstance(result, dict) and "prepared" in result:
                self._stage(result["prepared"])
            elif isinstance(result, dict):
                complete.extend(result["finished"])
            else:
                complete.append(result)
        self.held.update((attrs["base_id"], (attrs, data)) for attrs, data in complete
                         if attrs["base_id"] not in self.done)
        if self.held and (not self.persist or sum(a["n_records"] for a, _ in self.held.values()) >= PERSIST_ROWS):
            self._commit()
        now = monotonic()
        if now - self.last_progress >= 0.25:
            visited = self.counts["visited"]
            stage = "Evaluating" if complete else "Preparing PAINS"
            _progress(self.directory, stage, visited, self.total, visited, self.total,
                      100 * min(visited, self.total) / max(1, self.total))
            self.last_progress = now

    def _commit(self):
        """Save the held parts' descriptors (when asked), then commit the parts: a part committed
        has its descriptors saved, and saving again only fills what is still missing."""
        pending, self.held = self.held, {}
        if self.persist:
            tables = {part: decode_shard(OUTCOME_SCHEMA, data) for part, (attrs, data) in pending.items()
                      if json.loads(attrs["meta"])["computed"]}
            saved = (persist_outcome_properties(self.project, pa.concat_tables(tables.values()))
                     if tables else pa.array([], type=pa.int64()))
            for part, (attrs, data) in pending.items():
                meta = json.loads(attrs["meta"])
                meta["persisted"] = (pc.sum(pc.is_in(tables[part]["id"], value_set=saved)).as_py() or 0
                                     if part in tables else 0)
                attrs["meta"] = json.dumps(meta, separators=(",", ":"))
        if pending:
            self.appender.commit(pending.values())
            for attrs, _ in pending.values():
                self._record(attrs)
            for group in {part // PREPARE_WINDOW for part in pending}:
                start = group * PREPARE_WINDOW
                staged = _prepared_path(self.work, start)
                if all(part in self.done for part in range(start, min(start + PREPARE_WINDOW, self.expected))):
                    if self.prepared is not None and self.prepared.path == staged:
                        self.prepared = None
                    staged.unlink(missing_ok=True)
                    container.index_path(staged).unlink(missing_ok=True)

    def _stage(self, part):
        number = part[0]["base_id"]
        if number in self.done:
            return
        path = _prepared_path(self.work, number)
        if self.prepared is None or self.prepared.path != path:
            self.prepared_ids.clear()
            if container.index_path(path).is_file():
                self.prepared = container.Appender(path)
                self.prepared_ids.update(row["base_id"] for row in self.prepared.rows)
            else:
                path.unlink(missing_ok=True)
                self.prepared = container.Appender.create(path, PREPARED_SCHEMA)
        if number not in self.prepared_ids:
            self.prepared.commit([part])
            self.prepared_ids.add(number)

    def on_error(self, key, error):
        if self.work.is_dir():
            _write_json(self.work / "failed.json", {"key": key, "error": error})

    def flush(self):
        self._check()
        published = self.directory / "summary.json"
        if published.exists():
            return
        prepared = self.work / "summary.json"
        if not prepared.exists():
            self._finish_index(prepared)
        self._check()
        result = json.loads(prepared.read_text())
        visited = result["visited"]
        _progress(self.directory, "Complete", visited, self.total, visited, self.total, 100)
        _write_json(published, result["counts"])
        shutil.rmtree(self.work)

    def _finish_index(self, prepared):
        self.work.mkdir(exist_ok=True)
        self._open()
        self._commit()
        if len(self.done) != self.expected:
            raise RuntimeError(f"Filter preview has {len(self.done)} of {self.expected} completed parts.")
        counts = self.counts.copy()
        visited = counts.pop("visited")
        counts["evaluable"] = counts["matched"] + counts["nonmatched"]
        counts["skipped"] = counts["scanned"] - counts["evaluable"]
        if not self.params.compute_missing:
            counts.pop("computed")
            counts.pop("persisted")
        _write_json(prepared, {"visited": visited, "counts": counts})


def _cancel_filter_job(params, config):
    if config["terminal_status"] == "canceled":
        directory = _work_dir(config["project_db"].db_path, params["directory"])
        generation = directory / "generation"
        if generation.is_file() and generation.read_text() == params["generation"]:
            (directory / "cancelled").touch()


def _committed(path):
    if not container.index_path(path).is_file():
        return None, {}
    try:
        info, entries = container.read_index(path)
    except FileNotFoundError:  # the writer can finish and retire a staging window
        return None, {}
    return info, {row["base_id"]: row for row in entries}


def _done_parts(path):
    if not container.index_path(path).is_file():
        return set()
    _, entries = container.read_index_table(path)
    return set(entries["base_id"].to_pylist())


def _part_payloads(params, project):
    worker_params = {**params.model_dump(), "containers": None}
    number = 0
    for cid, path, n_shards, n_records in params.containers or ():
        span = _part_span(n_shards, n_records)
        for start in range(0, n_shards, span):
            yield {
                "_key": f"{params.generation}:{number}", "part": number, "params": worker_params,
                "project_db_path": str(project.db_path),
                "span": (cid, path, start, min(n_shards, start + span)),
            }
            number += 1


def _preview_chunks(params, config, scope, criteria, work, check, plan):
    from ms_flow.engine import RayExecutor

    lookup = workspaces.get(config["project_db"])
    workspace = lookup() if lookup is not None else None
    engine = workspace.engine if workspace is not None else None
    executor_name = config.get("executor_name") or "local"
    try:
        executor = engine.executor(executor_name) if engine is not None else None
    except (KeyError, ValueError):
        executor = None  # The original executor can be absent when a job resumes elsewhere.
    ray = isinstance(executor, RayExecutor)
    head = executor.project_node() if ray else None
    safe_to_defer = (params.compute_missing and criteria.needs_pains()
                     and not any(key.split("__", 1)[0] in ("pains_matches", "pains_matches_json")
                                 for key in scope.filters))
    gpu_nodes = executor.probe_gpu_nodes(nvmolkit.probe) if ray and safe_to_defer else ()
    resources = engine.executor_node_resources(executor_name) if executor is not None and not ray else ()
    use_gpu = bool(gpu_nodes) if ray else (safe_to_defer and executor_name != "thread"
                                          and bool(resources) and resources[0][1] >= 1 and nvmolkit.probe())
    tasks = _part_payloads(params, config["project_db"])
    if not use_gpu:
        done = _done_parts(_outcomes(work.parent, params.generation))
        for payload in tasks:
            check()
            plan.input_left -= 1
            if payload["part"] in done:
                continue
            if head:
                payload["_ray_nodes"] = [head]
            elif ray:
                # The Ray head has zero CPUs in a remote-only executor. The source reads
                # the project here; downstream tasks receive only a bounded result shard.
                payload = {"_key": payload["_key"], "relay": preview_filter_part(payload, lambda _: None)}
            yield payload
        return

    operators = [rule.operator for rule in criteria.rules
                 if rule.field == F.PAINS_MATCHES and rule.operator in (OP.IS_EMPTY, OP.HAS_ANY)]
    final_path = _outcomes(work.parent, params.generation)
    plan.unplanned = plan.input_left
    inflight = []
    outstanding = (len(gpu_nodes) if ray else int(resources[0][1])) * 2
    for window in batched(tasks, PREPARE_WINDOW):
        ids = {payload["part"] for payload in window}
        prepared_path = _prepared_path(work, min(ids))
        done = _done_parts(final_path)
        _, staged = _committed(prepared_path)
        for payload in window:
            check()
            plan.input_left -= 1
            if payload["part"] in done or payload["part"] in staged:
                continue
            payload["defer_pains"] = True
            payload["_key"] += ":prepare"
            if head:
                payload["_ray_nodes"] = [head]
            elif ray:
                payload = {"_key": payload["_key"], "relay": preview_filter_part(payload, lambda _: None)}
            yield payload

        while True:
            check()
            _raise_chunk_error(work)
            info, staged = _committed(prepared_path)
            done = _done_parts(final_path)
            if ids <= staged.keys() | done:
                break
            sleep(0.05)

        groups = list(_gpu_groups(sorted((ids & staged.keys()) - done), staged))
        plan.unplanned -= len(ids)
        plan.scoring_left += len(groups)
        for group in groups:
            while len(inflight) >= outstanding:
                check()
                _raise_chunk_error(work)
                finished = _done_parts(final_path)
                inflight = [waiting for waiting in inflight if not waiting <= finished]
                if len(inflight) >= outstanding:
                    sleep(0.05)
            check()
            parts = [(staged[number], container.pack_table(container.read_table(prepared_path, info, [staged[number]])))
                     for number in group]
            inflight.append(set(group))
            plan.scoring_left -= 1
            yield {"_key": f"{params.generation}:pains:{group[0]}", "pains_parts": parts,
                   "pains_ops": operators, "use_gpu": True, "_gpu_required": 1,
                   **({"_ray_nodes": list(gpu_nodes)} if ray else {})}


def _raise_chunk_error(work):
    failure = work / "failed.json"
    if failure.is_file():
        raise RuntimeError(json.loads(failure.read_text())["error"])


def _gpu_groups(numbers, rows):
    group, size = [], 0
    for number in numbers:
        # The encoded Arrow stream is compressed. Leave headroom before transporting it.
        length = rows[number]["length"]
        if group and (len(group) == GPU_PARTS or size + length > GPU_INPUT_BYTES):
            yield group
            group, size = [], 0
        group.append(number)
        size += length
    if group:
        yield group


def _count_preview_inputs(params):
    return preview_part_count(params.get("containers") or ())


class _PreviewSource:
    """Expose the planned input chunks and estimated PAINS work to Molsuite."""

    def __init__(self, params, config):
        self.input_left = _count_preview_inputs(params)
        self.scoring_left = self.unplanned = 0
        self._source = _build_preview(params, config, self)

    def remaining(self):
        return self.input_left + self.scoring_left + ceil(self.unplanned / GPU_PARTS)

    def __iter__(self):
        return self

    def __next__(self):
        return next(self._source)


def _build_preview(raw_params, config, plan):
    project = config["project_db"]
    params = FilterJobParams.model_validate(raw_params)
    directory = _work_dir(project.db_path, params.directory)
    _check_current(directory, params)
    work = _work(directory, params)
    work.mkdir(exist_ok=True)
    (work / "failed.json").unlink(missing_ok=True)
    scope, criteria = _scope_and_criteria(params)

    def check():
        _check_current(directory, params)

    check()
    if (directory / "summary.json").exists():
        return
    files = params.containers or ()
    snapshot = work / "scan"
    if not snapshot.exists():
        library_total = sum(file[3] for file in files)
        _progress(directory, "Preparing filter", 0, library_total, 0, library_total, 0)
        partial = work / "scan.partial"
        if partial.exists():
            shutil.rmtree(partial)
        try:
            prepare_preview_scan(project, partial, scope, criteria,
                                 exclusion_reason_prefix=params.exclusion_reason_prefix,
                                 compute_missing=params.compute_missing, check=check)
            check()
            partial.replace(snapshot)
        finally:
            if partial.exists():
                shutil.rmtree(partial)
    yield from _preview_chunks(params, config, scope, criteria, work, check, plan)


@job(task=preview_filter_part, name="amdock_preview_molecule_filter_job", params_model=FilterJobParams,
     supported_executors=("hpc",), chunks_per_task=1, count_chunks=_count_preview_inputs,
     result_handler_factory=_PreviewWriter, finalize=_cancel_filter_job)
def preview_molecule_filter_job(raw_params, config):
    return _PreviewSource(raw_params, config)


@task(executor="thread")
def run_filter_application(payload):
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
        result = apply_preview(store, index, scope, criteria, check=check,
                               exclusion_reason_prefix=params.exclusion_reason_prefix,
                               action=params.action, reason=params.reason, set_name=params.set_name)
        _write_json(directory / "applied.json", result)
        index.unlink()
        container.index_path(index).unlink(missing_ok=True)
    finally:
        store.dispose()


@job(task=run_filter_application, name="amdock_apply_molecule_filter_job", params_model=FilterJobParams,
     executor="thread", finalize=_cancel_filter_job)
def apply_molecule_filter_job(params, config):
    return {**params, "project_db_path": str(config["project_db"].db_path)}


class UndoCutParams(BaseModel):
    reason: str


UNDO_CUT_CHUNK = 50_000
UNDO_CUT_HANDLER = strata_graph_handler(nodes=({
    "name": "molecules", "model": MoleculeRecord, "columns": ["id", "excluded", "exclusion_reason"],
    "write_mode": "upsert", "conflict_keys": ["id"],
},))


@job(task=reinclude_molecules, name="amdock_undo_molecule_cut_job", params_model=UndoCutParams,
     executor="thread", result_handler_factory=UNDO_CUT_HANDLER, store_results=False)
def undo_molecule_cut_job(params, config):
    # Ids first, all of them: the sink re-includes while this would still be reading.
    ids = cut_ids(config["project_db"], params["reason"])
    for start in range(0, len(ids), UNDO_CUT_CHUNK):
        yield {"ids": ids[start:start + UNDO_CUT_CHUNK]}
