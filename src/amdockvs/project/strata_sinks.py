"""Strata-native job result handlers replacing SQLite ``graph_sink`` and ``table_sink``.

Every job in AMDockVS passes ``result_handler_factory=strata_graph_handler(...)`` or
``result_handler_factory=strata_table_handler(...)`` instead of SQLite ``output_spec``.
Worker tasks remain completely unchanged: they emit dicts / ``{node: rows}`` carrying inline
``ms_flow.payloads.Payload`` / ``PayloadPart`` markers and ``$ref`` graph links. This module:

1. Materializes all inline ``Payload`` / ``PayloadPart`` objects into the ``BlobStore`` once per
   batch (deduplicating shared objects by Python ``id()``, identical to ``ProjectStore``).
2. Topologically orders graph nodes and resolves ``$ref`` -> allocated ID foreign keys across
   both Strata domain stores and the small SQLite control tables (e.g. ``amd_qsar_models``).
3. Batches writes per store so Strata containers stay compact without tiny-flush overhead.
"""
from __future__ import annotations

import logging
from collections import deque
from typing import Any, Callable, Iterable, Mapping, Sequence

import pyarrow as pa
from ms_flow.api import resolve_project_store
from ms_flow.payloads import Payload, PayloadPart
from ms_flow.strata import EncodedTable, encode_table, unpack_table

from amdockvs.project import molecule_marks
from amdockvs.project.strata_store import (
    ActivityStore,
    BindingSiteStore,
    ComplexStore,
    DescriptorBlockStore,
    DockingResultStore,
    FingerprintStore,
    InteractionStore,
    LigandPrepStore,
    MoleculeModelStore,
    MoleculeRepresentationStore,
    QSARModelMemberStore,
    QSARPredictionStore,
    ReceptorPrepStore,
    ScreeningTargetStore,
    StrataMoleculeStore,
    StructureStore,
)


# A molecule's structures (and a model's own) go to their stores as bytes, not to the BlobStore.
STRUCTURE_KEYS = frozenset({"stored_structure", "current_structure", "structure"})


def _put_payloads(project_db, rows: Iterable[dict[str, Any]], *, pose_segment: str = "") -> None:
    """Replace inline ``Payload`` / ``PayloadPart`` values with stored `BlobStore` ids."""
    from amdockvs.project.strata_store import BlobStore

    rows = list(rows)
    found = [
        (row, key)
        for row in rows
        for key, value in row.items()
        if isinstance(value, (Payload, PayloadPart)) and key not in STRUCTURE_KEYS
    ]
    if not found:
        return
    unique = list({id(row[key]) if isinstance(row[key], Payload) else (id(row[key].group), row[key].index): row[key]
                   for row, key in found}.items())
    stored = BlobStore(project_db).put([
        (value.raw(), value.kind, value.series) if isinstance(value, Payload)
        else (bytes(value.data), value.group.kind, value.group.series)
        for _, value in unique], pose_segment=pose_segment)
    ids = {key: blob for (key, _), blob in zip(unique, stored)}
    for row, key in found:
        value = row[key]
        row[key] = ids[id(value)] if isinstance(value, Payload) else ids[(id(value.group), value.index)]


def _normalize_target(node: Mapping[str, Any]) -> str:
    """Resolve canonical target name from ``table``, ``model.__tablename__``, or ``name``."""
    if node.get("table"):
        return str(node["table"]).strip()
    model = node.get("model")
    if model is not None:
        tname = getattr(model, "__tablename__", None)
        if tname:
            return str(tname).strip()
    return str(node.get("name") or "").strip()


def _topo_order(node_names: Sequence[str], relations: Sequence[Mapping[str, Any]]) -> list[str]:
    indeg: dict[str, int] = {n: 0 for n in node_names}
    edges: dict[str, list[str]] = {n: [] for n in node_names}
    for rel in relations:
        src = str(rel["source_node"])
        tgt = str(rel["target_node"])
        if src in indeg and tgt in indeg and src != tgt:
            edges[tgt].append(src)
            indeg[src] += 1
    q = deque(n for n in node_names if indeg[n] == 0)
    out: list[str] = []
    while q:
        cur = q.popleft()
        out.append(cur)
        for nxt in edges[cur]:
            indeg[nxt] -= 1
            if indeg[nxt] == 0:
                q.append(nxt)
    if len(out) != len(node_names):
        raise ValueError(f"Cycle detected in graph sink relations: {relations!r}")
    return out


_TABLE_STORES = {"amd_molecules": StrataMoleculeStore, "amd_fingerprint_records": FingerprintStore,
                 "amd_molecule_models": MoleculeModelStore}
_ENCODED_STORES = {"amd_ligand_preps": LigandPrepStore, "amd_molecule_structures": StructureStore}


def _tables(result: Any) -> list[bytes | EncodedTable]:
    """The tables a task returned for one node, packed (`pack_table`) or encoded as their container
    holds them (`EncodedTable`): one, or a list of them. [] when it returned rows."""
    if isinstance(result, (bytes, EncodedTable)):
        return [result]
    return result if isinstance(result, list) and result and isinstance(result[0], (bytes, EncodedTable)) else []


def _without(part: EncodedTable, gone) -> EncodedTable:
    """``part`` with no row of the ids in ``gone``: itself when it has none."""
    dead = gone.contains(part.keys)
    return encode_table(part.table().filter(pa.array(~dead)), group=part.group, span=part.span) if dead.any() else part


def _filter_columns(rows: list[dict[str, Any]], columns: Sequence[str] | None) -> list[dict[str, Any]]:
    if not columns:
        return rows
    allowed = set(columns)
    return [{k: v for k, v in r.items() if k in allowed} for r in rows]


def _write_sql_control_rows(
    project_db,
    *,
    model: type,
    rows: list[dict[str, Any]],
    pk_field: str = "id",
) -> list[Any]:
    """Insert catalog rows through the project store, applying the model defaults."""
    model_fields = model.model_fields
    records = [model(**{k: v for k, v in raw.items() if k in model_fields}) for raw in rows]
    return project_db.insert_rows(model, [record.model_dump(exclude_none=True) for record in records],
                                  returning=pk_field)


def _write_node(
    project_db,
    *,
    target: str,
    model: type | None,
    rows: list[dict[str, Any]],
    write_mode: str = "insert",
    columns: Sequence[str] | None = None,
    pk_field: str = "id",
    segment: str = "",
    molecule_writers: dict | None = None,
) -> list[Any]:
    """Persist ``rows`` for one target table into its Strata store (or SQLite control table).

    Returns a list of resolved primary-key values aligned 1:1 with ``rows`` (used for ``$ref``).
    """
    if not rows:
        return []
    mode = str(write_mode or "insert").strip().lower()
    t = target.strip().lower()
    # Map both short names and full amd_* table names
    aliases = {
        "molecules": "amd_molecules",
        "molecule_failures": "amd_molecules",
        "molecule_models": "amd_molecule_models",
        "molecule_representations": "amd_molecule_representations",
        "binding_sites": "amd_binding_sites",
        "complexes": "amd_complexes",
        "ligand_activities": "amd_ligand_activities",
        "fingerprints": "amd_fingerprint_records",
        "fingerprint_records": "amd_fingerprint_records",
        "descriptor_blocks": "amd_descriptor_blocks",
        "ligand_preps": "amd_ligand_preps",
        "receptor_preps": "amd_receptor_preps",
        "screening_targets": "amd_screening_targets",
        "docking_results": "amd_docking_results",
        "interaction_results": "amd_interaction_results",
        "qsar_model_members": "amd_qsar_model_members",
        "qsar_predictions": "amd_qsar_predictions",
        "qsar_models": "amd_qsar_models",
    }
    canonical = aliases.get(t, t)
    filtered = _filter_columns(rows, columns) if (columns and mode == "upsert") else rows

    if canonical == "amd_molecules":
        store = StrataMoleculeStore(project_db)
        if mode == "upsert":
            store.update(filtered)
            return [r.get(pk_field) for r in filtered]
        return store.append_records(rows, publishers=molecule_writers)

    if canonical == "amd_molecule_models":
        return MoleculeModelStore(project_db).upsert(rows)

    if canonical == "amd_molecule_representations":
        MoleculeRepresentationStore(project_db).upsert(rows)
        return [r.get(pk_field) for r in rows]

    if canonical == "amd_binding_sites":
        return BindingSiteStore(project_db).upsert(rows)

    if canonical == "amd_complexes":
        return ComplexStore(project_db).upsert(rows)

    if canonical == "amd_ligand_activities":
        store = ActivityStore(project_db)
        return store.upsert(rows) if mode == "upsert" else store.insert(rows)

    if canonical == "amd_fingerprint_records":
        FingerprintStore(project_db).upsert(rows)
        return [r.get("molecule_id") for r in rows]

    if canonical == "amd_descriptor_blocks":
        DescriptorBlockStore(project_db).upsert(rows)
        return [r.get("molecule_id") for r in rows]

    if canonical == "amd_ligand_preps":
        LigandPrepStore(project_db).upsert(rows)
        return [r.get("molecule_id") for r in rows]

    if canonical == "amd_receptor_preps":
        ReceptorPrepStore(project_db).upsert(rows)
        return [r.get("id") or r.get("receptor_molecule_id") for r in rows]

    if canonical == "amd_screening_targets":
        ScreeningTargetStore(project_db).upsert(rows)
        return [r.get("receptor_entity_id") for r in rows]

    if canonical == "amd_docking_results":
        store = DockingResultStore(project_db)
        # `poses`: the rows are already there and only their pose is new (`attach_poses`).
        return store.attach_poses(rows) if mode == "poses" else store.upsert(rows, segment=segment)

    if canonical == "amd_interaction_results":
        return InteractionStore(project_db).upsert(rows)

    if canonical == "amd_qsar_model_members":
        QSARModelMemberStore(project_db).upsert(rows)
        return [r.get("model_id") for r in rows]

    if canonical == "amd_qsar_predictions":
        QSARPredictionStore(project_db).upsert(rows)
        return [r.get("id") for r in rows]

    if canonical == "amd_qsar_models":
        from amdockvs.models import QSARModelRecord
        from amdockvs.qsar.artifacts import register_model

        ids = []
        for row in rows:
            if "artifact_bytes" in row:
                data = row["artifact_bytes"]
            else:
                data = row["model_path"].data  # serialized result of an older training worker
            record = QSARModelRecord(**{**row, "model_path": ""})
            ids.append(register_model(project_db, record, data).id)
        return ids

    # SQLite control table
    if model is not None and getattr(model, "__table__", None) is not None:
        return _write_sql_control_rows(project_db, model=model, rows=rows, pk_field=pk_field)

    raise ValueError(f"Unsupported Strata sink target '{target}' (canonical='{canonical}').")


class StrataGraphHandler:
    """Result handler persisting multi-node ``{node_name: [rows]}`` chunks into Strata stores."""

    def __init__(
        self,
        project_db,
        *,
        nodes: Sequence[Mapping[str, Any]],
        relations: Sequence[Mapping[str, Any]] = (),
        segment: str = "",
    ):
        """``segment``: a name of the job's own. Its many small writes (docking results and their
        poses, ligand preparations) wait there until they make whole shards (`_segmented`)."""
        self.db = resolve_project_store(project_db)
        self.nodes: dict[str, dict[str, Any]] = {
            str(n["name"]): dict(n) for n in nodes
        }
        self.relations: list[dict[str, Any]] = [dict(r) for r in relations]
        self.relations_by_source: dict[str, list[dict[str, Any]]] = {name: [] for name in self.nodes}
        for rel in self.relations:
            src = str(rel["source_node"])
            if src in self.relations_by_source:
                self.relations_by_source[src].append(rel)
        self.order = _topo_order(list(self.nodes.keys()), self.relations)
        self._batch_counter = 0
        self._segment = segment
        self._targets = {_normalize_target(node) for node in self.nodes.values()}
        self._molecule_writers: dict = {}  # the job's own folder names, by molecule type (`append_records`)

    def _merge_results(self, results: Sequence[Any]) -> dict[str, list[dict[str, Any]]]:
        """Merge a batch of chunk graph dicts while namespacing ``$ref`` per chunk item."""
        merged: dict[str, list[dict[str, Any]]] = {name: [] for name in self.nodes}
        for item in results:
            if not item or not isinstance(item, Mapping):
                continue
            prefix = f"__r{self._batch_counter}__"
            self._batch_counter += 1
            for node_name, node_cfg in self.nodes.items():
                raw_rows = item.get(node_name)
                if not raw_rows or _tables(raw_rows):  # `_write_tables`
                    continue
                row_list = [raw_rows] if isinstance(raw_rows, Mapping) else list(raw_rows)
                ref_field = str(node_cfg.get("ref_field") or "$ref")
                rel_ref_fields = [str(r["source_ref_field"]) for r in self.relations_by_source[node_name]]
                for raw in row_list:
                    row = dict(raw)
                    if row.get(ref_field) is not None:
                        row[ref_field] = f"{prefix}{row[ref_field]}"
                    for rf in rel_ref_fields:
                        if row.get(rf) is not None:
                            row[rf] = f"{prefix}{row[rf]}"
                    merged[node_name].append(row)
        return merged

    def write(self, results: list[Any]) -> None:
        with self.db.publish():
            self._write(results)
        self._fold()

    def write_batch(self, job_key, pairs) -> None:
        with molecule_marks.cut_by(job_key):
            self.db.publish_results(job_key, pairs, self._write)
        self._fold()

    def _segmented(self) -> list[tuple[Any, str]]:
        """The ``(table, group)`` pairs this job writes through its segment."""
        from amdockvs.project.strata_store import BlobStore

        out = []
        if "amd_docking_results" in self._targets:
            out += [(DockingResultStore(self.db).rows.store, "rows"), (BlobStore(self.db).tables["poses"], "data")]
        if "amd_ligand_preps" in self._targets:
            preps = LigandPrepStore(self.db).groups
            out += [(preps, group) for group in preps.groups]
        if "amd_molecule_structures" in self._targets:
            out.append((StructureStore(self.db).groups, "current"))
        return out

    def _fold(self) -> None:
        """The job's small writes go to their containers as they make whole shards."""
        if self._segment and self.db.publication is None:
            try:  # upkeep: the results are committed already, a failure here must not fail them
                for table, group in self._segmented():
                    table.fold_segments(group)
            except Exception:
                logging.getLogger(__name__).exception("folding the results of job segment %s failed", self._segment)

    def _write_tables(self, results: Sequence[Any]) -> None:
        """What the workers sent as tables, written without looking at a row. One keyed by molecule
        leaves out the molecules deleted while the job ran."""
        for name, cfg in self.nodes.items():
            parts = [part for item in results if isinstance(item, Mapping) for part in _tables(item.get(name))]
            if not parts:
                continue
            target = _normalize_target(cfg)
            if target in _ENCODED_STORES:
                gone = StrataMoleculeStore(self.db).state.deleted()
                if gone:
                    parts = [_without(part, gone) for part in parts]
                _ENCODED_STORES[target](self.db).groups.write_encoded(parts, segment=self._segment)
                continue
            store, alike = _TABLE_STORES[target](self.db), {}
            for table in map(unpack_table, parts):
                alike.setdefault(tuple(table.column_names), []).append(table)
            for tables in alike.values():
                store.write_table(pa.concat_tables(tables, promote_options="permissive"))

    def _write(self, results: list[Any]) -> None:
        self._write_tables(results)
        merged = self._merge_results(results)
        all_rows = [row for rows in merged.values() for row in rows]
        if not all_rows:
            return
        # Materialize all inline Payload / PayloadPart objects in one deduplicated transaction
        _put_payloads(self.db, all_rows, pose_segment=self._segment)

        ref_maps: dict[str, dict[str, Any]] = {name: {} for name in self.nodes}
        for node_name in self.order:
            rows = merged.get(node_name) or []
            if not rows:
                continue
            cfg = self.nodes[node_name]
            ref_field = str(cfg.get("ref_field") or "$ref")
            row_refs: list[str | None] = []
            resolved_rows: list[dict[str, Any]] = []
            for row in rows:
                rref = row.pop(ref_field, None)
                row_refs.append(None if rref is None else str(rref))
                for rel in self.relations_by_source[node_name]:
                    fk_field = str(rel["fk_field"])
                    src_ref_field = str(rel["source_ref_field"])
                    target_ref = row.pop(src_ref_field, None)
                    if row.get(fk_field) is not None or target_ref is None:
                        continue
                    target_node = str(rel["target_node"])
                    target_id = ref_maps[target_node].get(str(target_ref))
                    if target_id is None:
                        raise KeyError(
                            f"Graph node '{node_name}' references unknown ref '{target_ref}' "
                            f"from node '{target_node}' via '{src_ref_field}'."
                        )
                    row[fk_field] = target_id
                resolved_rows.append(row)

            pks = _write_node(
                self.db,
                target=_normalize_target(cfg),
                model=cfg.get("model"),
                rows=resolved_rows,
                write_mode=str(cfg.get("write_mode") or "insert"),
                columns=cfg.get("columns"),
                pk_field=str(cfg.get("pk_field") or "id"),
                segment=self._segment,
                molecule_writers=self._molecule_writers,
            )
            for rref, pk in zip(row_refs, pks):
                if rref is not None and pk is not None:
                    ref_maps[node_name][rref] = pk

    def handle(self, _chunk_id: str, result: Any) -> None:
        self.write([result])

    def flush(self) -> None:
        self._seal_segment()

    def on_job_terminal(self, _status: str) -> None:
        self._seal_segment()

    def _seal_segment(self) -> None:
        """The job ended, however it did: what its segment still holds goes too, whole or not. A
        process that dies first leaves it to the next opening of the project."""
        if self._segment:
            segmented = self._segmented()
            with self.db.publish():
                for table, group in segmented:
                    table.seal_segment(group, self._segment)
            try:  # as in `_fold`: sealed, idle upkeep takes what is left here
                for table, group in segmented:
                    table.compact_segments(group)
            except Exception:
                logging.getLogger(__name__).exception("emptying job segment %s failed", self._segment)
            self._segment = ""

    def close(self) -> None:
        pass


class StrataTableHandler:
    """Result handler persisting flat row / list-of-rows chunks into a single Strata store."""

    def __init__(
        self,
        project_db,
        *,
        table: str = "",
        model: type | None = None,
        write_mode: str = "insert",
        columns: Sequence[str] | None = None,
        pk_field: str = "id",
    ):
        self.db = resolve_project_store(project_db)
        self.target = table or (getattr(model, "__tablename__", "") if model is not None else "")
        self.model = model
        self.write_mode = write_mode
        self.columns = tuple(columns) if columns else None
        self.pk_field = pk_field

    def write(self, results: list[Any]) -> None:
        with self.db.publish():
            self._write(results)

    def write_batch(self, job_key, pairs) -> None:
        with molecule_marks.cut_by(job_key):
            self.db.publish_results(job_key, pairs, self._write)

    def _write(self, results: list[Any]) -> None:
        rows: list[dict[str, Any]] = []
        for item in results:
            if not item:
                continue
            if isinstance(item, Mapping):
                rows.append(dict(item))
            else:
                for sub in item:
                    if isinstance(sub, Mapping):
                        rows.append(dict(sub))
        if not rows:
            return
        _put_payloads(self.db, rows)
        _write_node(
            self.db,
            target=self.target,
            model=self.model,
            rows=rows,
            write_mode=self.write_mode,
            columns=self.columns,
            pk_field=self.pk_field,
        )

    def handle(self, _chunk_id: str, result: Any) -> None:
        self.write([result])

    def flush(self) -> None:
        pass

    def on_job_terminal(self, _status: str) -> None:
        pass

    def close(self) -> None:
        pass


def strata_graph_handler(
    *,
    nodes: Sequence[Mapping[str, Any]],
    relations: Sequence[Mapping[str, Any]] = (),
    segment: Callable[[dict], str] | None = None,
) -> Callable[[dict, dict], StrataGraphHandler]:
    """Build a ``result_handler_factory`` for a multi-node Strata graph job. ``segment(params)``:
    the name of the job's own segment ("": none), see `StrataGraphHandler`."""
    node_list = tuple(dict(n) for n in nodes)
    rel_list = tuple(dict(r) for r in relations)

    def _factory(params: dict, config: dict) -> StrataGraphHandler:
        project_db = (config or {}).get("project_db")
        if project_db is None:
            raise ValueError("strata_graph_handler requires project_db in config.")
        return StrataGraphHandler(project_db, nodes=node_list, relations=rel_list,
                                  segment=segment(params) if segment is not None else "")

    return _factory


def strata_table_handler(
    table: str = "",
    *,
    model: type | None = None,
    write_mode: str = "insert",
    columns: Sequence[str] | None = None,
    pk_field: str = "id",
) -> Callable[[dict, dict], StrataTableHandler]:
    """Build a ``result_handler_factory`` for a single-table Strata job."""
    col_tuple = tuple(columns) if columns else None

    def _factory(_params: dict, config: dict) -> StrataTableHandler:
        project_db = (config or {}).get("project_db")
        if project_db is None:
            raise ValueError("strata_table_handler requires project_db in config.")
        return StrataTableHandler(
            project_db,
            table=table,
            model=model,
            write_mode=write_mode,
            columns=col_tuple,
            pk_field=pk_field,
        )

    return _factory


__all__ = [
    "StrataGraphHandler",
    "StrataTableHandler",
    "strata_graph_handler",
    "strata_table_handler",
]
