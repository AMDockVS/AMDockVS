"""Entity-side queries for docking: scopes, molecule rows and preparation state.

What a docking run reads *before* it runs — which ligands and receptors are in scope,
whether they are prepared, which payloads they dock with. Result queries live in
:mod:`amdockvs.docking.results.repository`.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable, Iterator, Mapping

import pyarrow as pa
import pyarrow.compute as pc
from ms_flow.query import QuerySpec, filters_expr
from ms_flow.table import Expr, any_of, col, lookup

from amdockvs.core.constants import (
    RESOURCE_DOCKING_RESULTS,
    TABLE_BINDING_SITES,
    TABLE_COMPLEXES,
    TABLE_DOCKING_RESULTS,
    TABLE_DOCKING_RUNS,
    TABLE_MOLECULES,
)
from amdockvs.chemistry.structures import with_structures
from amdockvs.core.payloads import payload_store, placed_column
from amdockvs.docking.preparation.state import docking_input_payload_id
from amdockvs.binding_sites.repository import active_site, set_active
from amdockvs.models import BindingSite, MoleculeRecord
from amdockvs.models.docking import box_error, defined_box_filters
from amdockvs.models.molecules import sanitize_molecule_extra_data
from amdockvs.project.sets import (
    list_complex_set_ids,
    list_molecule_set_ids,
    molecule_set_spec,
    prepared_molecules_spec,
)
from amdockvs.project.strata_query import arrow_table, derived, derived_spec, plan_frame, strata_count, strata_pages, strata_rows
from amdockvs.project.strata_store import (
    BindingSiteStore,
    LigandPrepStore,
    ReceptorPrepStore,
    StrataMoleculeStore,
)


def resolve_docking_output_dir(params: Mapping[str, Any], config: Mapping[str, Any] | None) -> Path:
    explicit = str(params.get("output_dir") or "").strip()
    if explicit:
        path = Path(explicit).expanduser().resolve()
        path.mkdir(parents=True, exist_ok=True)
        return path
    resources = dict((config or {}).get("project_resources") or {})
    docking_resource = dict(resources.get(RESOURCE_DOCKING_RESULTS) or {})
    resource_path = str(docking_resource.get("path") or "").strip()
    if resource_path:
        path = Path(resource_path).expanduser().resolve()
        path.mkdir(parents=True, exist_ok=True)
        return path
    raise ValueError("output_dir is required when project resource 'docking_results' is not available.")


def inputs_dir(project_db) -> Path:
    """Where a docking job writes the receptors its programs read: a cache of payloads,
    `<id>.<kind>`, never stale since payload ids are never reused, under the project's cache/."""
    return project_db_path(project_db).parent / "cache" / "inputs"


def with_input_files(project_db, row: Mapping[str, Any], directory: str | Path) -> dict[str, Any]:
    """`row` with `input_path` (and `flex_path`, or "") as the files a docking program reads,
    each written once under `directory`: for receptors, which every pair of a job shares."""
    store = payload_store(project_db)
    flex = row.get("flex_payload_id")
    payload_id = docking_input_payload_id(row)
    return {
        **row,
        "input_payload_id": payload_id,
        "input_path": store.materialize(payload_id, directory),
        "flex_path": store.materialize(flex, directory) if flex else "",
    }


def _ligand_inputs(project_db, rows, family: str, prepared, structures, window: int = 512):
    """Ligand rows with `ligand` (what they dock with) from ``prepared(store, ids, family)`` for the
    prepared ones, else ``structures(rows)`` from the molecule's structure (`with_structures`)."""
    from itertools import batched

    store = LigandPrepStore(project_db)
    for batch in batched(rows, window):
        found = prepared(store, [int(row["id"]) for row in batch], family)
        rest = {int(row["id"]): row for row in structures([row for row in batch if int(row["id"]) not in found])}
        yield from ({**row, "ligand": found[i]} if (i := int(row["id"])) in found else rest[i] for row in batch)


def with_input_bytes(project_db, rows: Iterable[Mapping[str, Any]], family: str = "ad4"):
    """Ligand rows carrying the bytes they dock with (`ligand`, None without a structure): the
    family's PDBQT (`LigandPrepStore`), else the structure, read a window at a time. What travels
    in the pair, so a ligand is never a file of the project."""
    return _ligand_inputs(project_db, rows, family, LigandPrepStore.pdbqt,
                          lambda rest: _as_ligand(with_structures(project_db, rest)))


def with_input_references(project_db, rows: Iterable[Mapping[str, Any]], family: str = "ad4"):
    """`with_input_bytes`, but `ligand` says where the bytes are (`core.payloads.placed`): for an
    executor that does not see this disk, where the containers travel whole and a worker reads
    its ligands there (`docking.tasks.dock_pairs`)."""
    return _ligand_inputs(
        project_db, rows, family,
        lambda store, ids, fam: {i: placed_column(place, column)
                                 for i, (place, column, _kind) in store.inputs(ids, fam).items()},
        lambda rest: _as_ligand(with_structures(project_db, rest, places=True)))


def _as_ligand(rows):
    """`with_structures` rows with their `structure` as the `ligand` a pair docks (None without one)."""
    for row in rows:
        yield {**row, "ligand": row.pop("structure", None)}


def project_db_path(project_db) -> Path:
    db_path = getattr(project_db, "db_path", None)
    if db_path is None:
        raise ValueError("Docking repository requires project_db.db_path.")
    return Path(db_path).expanduser().resolve()


def _binding_site_payload(site: BindingSite | None) -> dict[str, Any] | None:
    if site is None or not site.is_defined:
        return None
    extra = sanitize_molecule_extra_data(site.extra_data)
    return {
        "engine": "vina",
        "binding_site_id": int(site.id or 0) or None,
        "center": [float(site.center_x or 0.0), float(site.center_y or 0.0), float(site.center_z or 0.0)],
        "size": [float(site.size_x or 0.0), float(site.size_y or 0.0), float(site.size_z or 0.0)],
        "spacing": float(extra.get("spacing") or 0.375),
    }


def _augment_molecule_rows(
    project_db,
    rows: list[dict[str, Any]],
    *,
    role_type: str,
    engine: str = "ad4",
) -> list[dict[str, Any]]:
    """Attach engine/grid state to a batch of rows from Strata stores."""
    wanted = [row for row in rows if int(row.get("id") or 0) > 0]
    if not wanted:
        return rows
    ids = sorted({int(row["id"]) for row in wanted})
    receptors = str(role_type).strip().lower() == "receptor"
    states: dict[int, Any] = {}  # molecule id -> the plain prepared payload (receptor) / True (ligand)
    # (molecule, site) -> (rigid, flex) of the preparation that carved that site's side chains out
    flex_preps: dict[tuple[int, int], tuple] = {}
    if receptors:
        for prep in ReceptorPrepStore(project_db).list(receptor_molecule_ids=ids, family=str(engine)):
            molecule_id = int(prep["receptor_molecule_id"])
            payload_id = prep.get("rigid_payload_id")
            site_id = int(prep.get("binding_site_id") or 0)
            if site_id:
                flex_preps[(molecule_id, site_id)] = (payload_id, prep.get("flex_payload_id"))
            else:
                states[molecule_id] = payload_id
    else:
        for prep in LigandPrepStore(project_db).list(molecule_ids=ids, family=str(engine)):
            states[int(prep["molecule_id"])] = True if prep.get("prepared") else None

    sites: dict[int, list[BindingSite]] = {}
    # Every active site: a receptor docks once per site, not once.
    for site in sorted(
        BindingSiteStore(project_db).list_records(molecule_ids=ids, is_active=True),
        key=lambda s: int(s.id or 0),
    ):
        sites.setdefault(int(site.molecule_id), []).append(site)

    prepared_flag_key = f"prepared_{str(engine).strip().lower()}"
    grid_flag_key = f"grid_{str(engine).strip().lower()}"
    grid_payload_key = f"{grid_flag_key}_payload"
    for row in rows:
        molecule_id = int(row.get("id") or 0)
        if molecule_id <= 0:
            continue
        prepared_id = states.get(molecule_id)
        molecule_sites = sites.get(molecule_id) or []
        site = molecule_sites[0] if molecule_sites else None
        payload = _binding_site_payload(site)
        prepared_ready = prepared_id is not None
        row["prepared_engine"] = prepared_ready
        row[prepared_flag_key] = prepared_ready
        # A ligand's PDBQT is no payload: `with_input_bytes` reads it from the preparation container.
        row["prepared_payload_id"] = prepared_id if receptors else None
        # One entry per active site: the box, and the inputs that site docks against (its own
        # flexible preparation when it has one, the plain rigid receptor otherwise).
        row["binding_sites"] = [
            {**site_payload,
             "flex_residues": [str(key) for key in (each.flex_residues or [])],
             **dict(zip(("prepared_payload_id", "flex_payload_id"),
                        flex_preps.get((molecule_id, int(each.id or 0)), (prepared_id, None))))}
            for each in molecule_sites
            for site_payload in [_binding_site_payload(each)] if site_payload is not None
        ]
        row["flex_payload_id"] = None
        grid_ready = bool(payload is not None)
        row["grid_engine"] = grid_ready
        row["grid_engine_payload"] = payload
        row[grid_flag_key] = grid_ready
        row[grid_payload_key] = payload
        row["metadata_json"] = json.dumps(sanitize_molecule_extra_data(row.get("extra_data")), ensure_ascii=True)
    return rows


def _augment_molecule_row(
    project_db,
    row: dict[str, Any],
    *,
    role_type: str,
    engine: str = "ad4",
) -> dict[str, Any]:
    return _augment_molecule_rows(project_db, [row], role_type=role_type, engine=engine)[0]


def _entity_scope_filters(
    entity_kind: str,
    filters: Mapping[str, Any] | None,
    *,
    engine: str,
) -> tuple[str, dict[str, Any], Any, Any]:
    """Split a scope into (kind, real column filters, prepared flag, grid flag).

    Everything left in the filter dict is compiled straight to SQL, so the virtual keys have
    to come out here: `prepared` / `prepared_engine_key` (how the molecules API spells it),
    `prepared_engine` / `grid_engine` and their per-engine variants. Leaking one of them
    produces "no such column: prepared".
    """
    normalized_kind = str(entity_kind).strip().lower()
    if normalized_kind not in {"ligand", "receptor"}:
        raise ValueError(f"Unsupported entity_kind: {entity_kind}")
    scope_filters = dict(filters or {})
    engine_key = str(engine).strip().lower()
    # The engine is fixed by the caller here, so a scope-level engine key is redundant; drop it
    # rather than second-guess a caller that asked about a different family.
    scope_filters.pop("prepared_engine_key", None)
    prepared_flag = next(
        (
            value
            for value in (
                scope_filters.pop(f"prepared_{engine_key}", None),
                scope_filters.pop("prepared_engine", None),
                scope_filters.pop("prepared", None),
            )
            if value is not None
        ),
        None,
    )
    grid_flag = next(
        (
            value
            for value in (
                scope_filters.pop(f"grid_{engine_key}", None),
                scope_filters.pop("grid_engine", None),
            )
            if value is not None
        ),
        None,
    )
    scope_filters.setdefault("excluded", False)
    scope_filters.setdefault("is_ligand" if normalized_kind == "ligand" else "is_receptor", True)
    if normalized_kind != "ligand":
        # Docking needs coordinates: a sequence-only protein (no file yet) is out of scope.
        scope_filters.setdefault("has_3d", True)
    return normalized_kind, scope_filters, prepared_flag, grid_flag


def docked_ligands_spec(
    *,
    receptor_id: int,
    engine: str,
    run_kind: str | None = None,
    protocol_hash: str | None = None,
    except_run: int | None = None,
    input_keys: Iterable[str] | None = None,
) -> QuerySpec:
    """Ligands already docked against this receptor — the "already computed" guard.

    `except_run` leaves one run's own results out: what the OTHERS had docked before it.
    `input_keys` counts only results docked against these inputs (`docking_input_key`): a
    result for another box or an older preparation of the receptor is not "already docked"."""
    filters: dict[str, Any] = {
        "receptor_molecule_id": int(receptor_id),
        "docking_run_id__in_subquery": _runs_spec(engine, run_kind, protocol_hash),
        "score__is_not_null": True,
    }
    if input_keys is not None:
        filters["input_key__in"] = [str(key) for key in input_keys]
    if except_run:
        filters["docking_run_id__ne"] = int(except_run)
    return QuerySpec(table=TABLE_DOCKING_RESULTS, fields=("ligand_molecule_id",), filters=filters)


def _runs_spec(engine: str, run_kind: str | None, protocol_hash: str | None) -> QuerySpec:
    # An empty engine means every program: the Results view knows only the protocol hash.
    runs: dict[str, Any] = {}
    if str(engine or "").strip():
        runs["engine"] = str(engine).strip().lower()
    if str(run_kind or "").strip():
        runs["run_kind"] = str(run_kind).strip()
    if str(protocol_hash or "").strip():
        runs["protocol_hash"] = str(protocol_hash).strip()
    return QuerySpec(table=TABLE_DOCKING_RUNS, fields=("id",), filters=runs)


def top_ligands_spec(
    *,
    receptor_id: int,
    engine: str,
    top_n: int,
    protocol_hash: str | None = None,
    ligand_scope: QuerySpec | None = None,
    max_score: float | None = None,
) -> QuerySpec:
    """The receptor's `top_n` best-scored ligands (pose 1) — the off-target funnel's input.

    `max_score` keeps only those at or below it (by-threshold selection; `top_n` is then the ceiling).

    Every screening run of the protocol counts, not only the latest: with skip_existing the
    target's earlier results live in older runs. `ligand_scope` ranks inside the current
    ligand scope, so a narrowed scope still yields N ligands, not N minus the ones outside it.

    Grouped by ligand, ranked by its best score: a receptor docked in three of its sites has
    three results per ligand, and the Top-N is N ligands, not N rows: a spec over
    :func:`best_scores_table`.
    """
    filters: dict[str, Any] = {}
    if ligand_scope is not None:
        filters["ligand_molecule_id__in_subquery"] = ligand_scope
    if max_score is not None:
        filters["best_score__lte"] = float(max_score)
    return derived_spec(best_scores_table, int(receptor_id), str(engine or "").strip().lower(),
                        str(protocol_hash or "").strip(),
                           fields=("ligand_molecule_id",), filters=filters,
                        order=("best_score", "ligand_molecule_id"), limit=int(top_n))


def best_scores_table(project_db, receptor_id: str, engine: str = "", protocol_hash: str = "") -> pa.Table:
    """Each ligand's best pose-1 score on the receptor, over every screening run of the program."""
    from ms_flow.table import col

    from amdockvs.molecules.scope_ids import relation_ids

    runs = relation_ids(project_db, _runs_spec(engine, "screening", protocol_hash))
    frame = plan_frame(project_db, TABLE_DOCKING_RESULTS, (col("receptor_molecule_id") == int(receptor_id))
                       & (col("pose_rank") == 1) & col("score").is_valid() & col("docking_run_id").in_ids(runs),
                       need=("ligand_molecule_id", "score"))[0]
    if not frame.num_rows:
        return pa.table({"ligand_molecule_id": pa.array([], pa.int64()), "best_score": pa.array([], pa.float64())})
    best = frame.group_by("ligand_molecule_id").aggregate([("score", "min")])
    return pa.table({"ligand_molecule_id": best["ligand_molecule_id"], "best_score": best["score_min"]})


def _add_subquery(filters: dict[str, Any], key: str, spec: QuerySpec) -> None:
    """AND one more subquery onto `filters[key]`."""
    existing = filters.get(key)
    filters[key] = spec if existing is None else [*(existing if isinstance(existing, list) else [existing]), spec]


def molecule_scope_spec(
    *,
    entity_kind: str,
    engine: str,
    set_id: int | None = None,
    filters: Mapping[str, Any] | None = None,
    extra_filters: Mapping[str, Any] | None = None,
    fields: tuple[str, ...] = ("id",),
    order: tuple[str, ...] = ("id",),
    limit: int | None = None,
    ignore_grid_filter: bool = False,
) -> QuerySpec:
    """The scope of list_entity_rows as a single QuerySpec, resolved entirely in SQL."""
    kind, scope_filters, prepared_flag, grid_flag = _entity_scope_filters(entity_kind, filters, engine=engine)
    if grid_flag is not None and not ignore_grid_filter:
        # A grid lives in binding_sites and is only resolved by the hydrating path.
        raise ValueError("molecule_scope_spec cannot filter by grid state - use list_entity_rows.")
    scope_filters.pop("_limit", None)
    has_box = scope_filters.pop("has_search_box", None)
    if has_box is not None:  # the molecules API's key, so a check's choice can narrow a job
        boxes = QuerySpec(table=TABLE_BINDING_SITES, fields=("molecule_id",),
                          filters={"is_active": True, **defined_box_filters()})
        _add_subquery(scope_filters, "id__in_subquery" if has_box else "id__not_in_subquery", boxes)
    if set_id is not None:
        _add_subquery(scope_filters, "id__in_subquery", molecule_set_spec(int(set_id)))
    if prepared_flag is not None:
        key = "id__in_subquery" if bool(prepared_flag) else "id__not_in_subquery"
        _add_subquery(scope_filters, key, prepared_molecules_spec(role_type=kind, engine=engine))
    for raw_key, value in (extra_filters or {}).items():
        existing = scope_filters.get(raw_key)
        scope_filters[raw_key] = (
            [*(existing if isinstance(existing, list) else [existing]), value]
            if existing is not None and raw_key.endswith("_subquery")
            else value
        )
    return QuerySpec(
        table=TABLE_MOLECULES,
        fields=fields,
        filters=scope_filters,
        order=order,
        limit=limit,
    )


def entity_ids(
    project_db,
    *,
    entity_kind: str,
    engine: str = "ad4",
    set_id: int | None = None,
    filters: Mapping[str, Any] | None = None,
    limit: int | None = None,
) -> list[int]:
    """Ids matching the same scope as list_entity_rows, WITHOUT hydrating each row.

    list_entity_rows opens a session and runs two queries per row to attach engine/grid
    state; for "how many?" / "which are missing?" over a million-ligand library that is a
    million round trips. Here it is one SELECT of one column.
    """
    return list(
        _iter_entity_ids(
            project_db, entity_kind=entity_kind, engine=engine, set_id=set_id, filters=filters, limit=limit
        )
    )


def _iter_entity_ids(
    project_db,
    *,
    entity_kind: str,
    engine: str,
    set_id: int | None,
    filters: Mapping[str, Any] | None,
    limit: int | None = None,
) -> Iterable[int]:
    from amdockvs.molecules import scope_ids

    spec = molecule_scope_spec(
        entity_kind=entity_kind,
        engine=engine,
        set_id=set_id,
        filters=filters,
        limit=limit,
    )
    try:
        ids = scope_ids.spec_ids(project_db, spec).ids()
    except scope_ids.Unsupported:
        pass
    else:
        yield from map(int, ids[:limit])
        return
    for row in strata_pages(project_db, spec, page_size=1000):
        value = int(row.get("id") or 0)
        if value > 0:
            yield value


def count_entity_rows(
    project_db,
    *,
    entity_kind: str,
    engine: str = "ad4",
    set_id: int | None = None,
    filters: Mapping[str, Any] | None = None,
    extra_filters: Mapping[str, Any] | None = None,
) -> int:
    """How many rows match the scope: bitsets and the page index; the table plan for what they can't."""
    from amdockvs.molecules import scope_ids

    spec = molecule_scope_spec(
        entity_kind=entity_kind, engine=engine, set_id=set_id, filters=filters,
        extra_filters=extra_filters, order=(),
    )
    try:
        return scope_ids.count(project_db, spec)
    except scope_ids.Unsupported:
        return strata_count(project_db, spec)


def iter_entity_rows(
    project_db,
    *,
    entity_kind: str,
    engine: str = "ad4",
    set_id: int | None = None,
    filters: Mapping[str, Any] | None = None,
    extra_filters: Mapping[str, Any] | None = None,
    fields: tuple[str, ...] = ("id", "has_stored", "has_current", "metadata_json"),
    order: tuple[str, ...] = ("id",),
    batch_size: int = 1000,
) -> Iterator[dict[str, Any]]:
    """Same scope as list_entity_rows, one row at a time.

    Set membership and preparation state are resolved by the database (subqueries in the
    scope spec). Only the grid filter stays post-hoc: it depends on the binding site
    hydration. Rows are hydrated per batch, so it is two queries per batch, not per row.
    """
    engine_key = str(engine).strip().lower()
    normalized_kind, _, _, grid_filter = _entity_scope_filters(entity_kind, filters, engine=engine_key)
    limit = dict(filters or {}).get("_limit")
    requested_fields = tuple(fields)
    model_fields = set(MoleculeRecord.model_fields)
    molecule_fields = tuple(
        dict.fromkeys(
            (
                "id",
                "has_stored",
                "has_current",
                "extra_data",
                *[field for field in requested_fields if field in model_fields],
            )
        )
    )
    spec = molecule_scope_spec(
        entity_kind=entity_kind,
        engine=engine_key,
        set_id=set_id,
        filters=filters,
        extra_filters=extra_filters,
        fields=molecule_fields,
        order=order,
        limit=None if limit is None else int(limit),
        ignore_grid_filter=True,
    )
    normalized_batch = max(1, int(batch_size))
    stream = strata_pages(project_db, spec, page_size=normalized_batch)
    batch: list[dict[str, Any]] = []
    for row in stream:
        batch.append(dict(row))
        if len(batch) < normalized_batch:
            continue
        yield from _emit_entity_rows(
            project_db, batch, role_type=normalized_kind, engine=engine_key,
            grid_filter=grid_filter, requested_fields=requested_fields,
        )
        batch = []
    if batch:
        yield from _emit_entity_rows(
            project_db, batch, role_type=normalized_kind, engine=engine_key,
            grid_filter=grid_filter, requested_fields=requested_fields,
        )


def _emit_entity_rows(
    project_db,
    batch: list[dict[str, Any]],
    *,
    role_type: str,
    engine: str,
    grid_filter: Any,
    requested_fields: tuple[str, ...],
) -> Iterator[dict[str, Any]]:
    for hydrated in _augment_molecule_rows(project_db, batch, role_type=role_type, engine=engine):
        if grid_filter is not None and bool(hydrated.get("grid_engine")) is not bool(grid_filter):
            continue
        yield {field: hydrated.get(field) for field in requested_fields}


def list_entity_rows(
    project_db,
    *,
    entity_kind: str,
    engine: str = "ad4",
    set_id: int | None = None,
    filters: Mapping[str, Any] | None = None,
    fields: tuple[str, ...] = ("id", "has_stored", "has_current", "metadata_json"),
    order: tuple[str, ...] = ("id",),
) -> list[dict[str, Any]]:
    return list(
        iter_entity_rows(
            project_db,
            entity_kind=entity_kind,
            engine=engine,
            set_id=set_id,
            filters=filters,
            fields=fields,
            order=order,
        )
    )


def list_complex_rows(
    project_db,
    *,
    set_id: int | None = None,
    purpose: str | None = None,
) -> list[dict[str, Any]]:
    rows = strata_rows(
        project_db,
        TABLE_COMPLEXES,
        order=("id",),
    )
    if purpose is not None:
        allowed = {
            value.strip()
            for value in str(purpose or "").split(",")
            if value.strip()
        }
        if allowed:
            rows = [row for row in rows if str(row.get("purpose") or "") in allowed]
    if set_id is None:
        return rows
    allowed_ids = set(list_complex_set_ids(project_db, int(set_id)))
    return [row for row in rows if int(row.get("id") or 0) in allowed_ids]


def get_molecule_rows_by_ids(project_db, molecule_ids: list[int], *, engine: str = "ad4") -> dict[int, dict[str, Any]]:
    if not molecule_ids:
        return {}
    normalized_ids = sorted({int(value) for value in molecule_ids if int(value) > 0})
    molecules = StrataMoleculeStore(project_db).get_many(normalized_ids)
    resolved: dict[int, dict[str, Any]] = {}
    ligands: list[dict[str, Any]] = []
    receptors: list[dict[str, Any]] = []
    for molecule_id, molecule in molecules.items():
        payload = molecule.model_dump(mode="python")
        if bool(getattr(molecule, "is_ligand", False)):
            ligands.append(payload)
        elif bool(getattr(molecule, "is_receptor", False)):
            receptors.append(payload)
        else:
            resolved[molecule_id] = payload
    if ligands:
        for row in _augment_molecule_rows(project_db, ligands, role_type="ligand", engine=engine):
            resolved[int(row["id"])] = row
    if receptors:
        for row in _augment_molecule_rows(project_db, receptors, role_type="receptor", engine=engine):
            resolved[int(row["id"])] = row
    return resolved


def get_receptor_metadata_json(project_db, *, receptor_id: int) -> str | None:
    receptor = StrataMoleculeStore(project_db).get(int(receptor_id))
    if receptor is None or not bool(getattr(receptor, "is_receptor", False)):
        return None
    return json.dumps(sanitize_molecule_extra_data(receptor.extra_data), ensure_ascii=True)


def update_receptor_metadata_json(project_db, *, receptor_id: int, metadata_json: str) -> None:
    store = StrataMoleculeStore(project_db)
    receptor = store.get(int(receptor_id))
    if receptor is None or not bool(getattr(receptor, "is_receptor", False)):
        raise ValueError(f"Receptor {receptor_id} does not exist in the active project.")
    try:
        extra_data = json.loads(str(metadata_json or "{}"))
    except json.JSONDecodeError:
        extra_data = {}
    store.update({int(receptor_id): {"extra_data": extra_data}})


def persist_receptor_grid(
    project_db,
    *,
    receptor_id: int,
    metadata_json: str,
    grid_payload: Mapping[str, Any],
) -> None:
    del metadata_json
    center = tuple(float(value) for value in (grid_payload.get("center") or ()))
    size = tuple(float(value) for value in (grid_payload.get("size") or ()))
    if len(center) != 3 or len(size) != 3:
        raise ValueError("Grid payload requires center and size with three coordinates each.")
    if (problem := box_error(center, size)) is not None:
        raise ValueError(problem)
    receptor = StrataMoleculeStore(project_db).get(int(receptor_id))
    if receptor is None or not bool(getattr(receptor, "is_receptor", False)):
        raise ValueError(f"Receptor {receptor_id} does not exist in the active project.")
    site = active_site(project_db, receptor)
    if site is None:
        site = BindingSite(
            molecule_id=int(receptor_id),
            name="Manual Site",
            source="manual",
        )
    site.center_x = float(center[0])
    site.center_y = float(center[1])
    site.center_z = float(center[2])
    site.size_x = float(size[0])
    site.size_y = float(size[1])
    site.size_z = float(size[2])
    site.extra_data = {
        "engine": str(grid_payload.get("engine") or "vina"),
        "spacing": float(grid_payload.get("spacing") or 0.375),
    }
    site_store = BindingSiteStore(project_db)
    saved_ids = site_store.upsert([site.model_dump(mode="python")])
    set_active(project_db, int(receptor_id), int(saved_ids[0]))


def list_receptor_ids_in_set(project_db, *, receptor_set_id: int) -> list[int]:
    return list_molecule_set_ids(project_db, int(receptor_set_id))




# -- Tables the preparation views look up (see `strata_query.derived`) ---------------------------

def prepared_ids_table(project_db, role_type: str, engine: str) -> pa.Table:
    """The molecules of ``role_type`` prepared for ``engine``'s family, from their bitset."""
    from amdockvs.molecules.scope_ids import relation_ids

    ids = relation_ids(project_db, prepared_molecules_spec(role_type=role_type, engine=engine))
    return pa.table({"id": pa.array(ids.ids(), pa.int64())})


def boxed_receptors_table(project_db) -> pa.Table:
    """The molecules with an active binding site whose box is defined."""
    sites = arrow_table(project_db, TABLE_BINDING_SITES)
    if not sites.num_rows:
        return pa.table({"id": pa.array([], pa.int64())})
    boxed = sites.filter(filters_expr({"is_active": True, **defined_box_filters()}).mask(sites))
    return pa.table({"id": pc.cast(pc.unique(boxed["molecule_id"]), pa.int64())})


def unprepared_expr(role_type: str, engines) -> Expr:
    """Molecules not ready for at least one of ``engines``."""
    return any_of(~lookup(col("id"), derived(prepared_ids_table, role_type, engine), "id", "id").is_valid()
                  for engine in engines)


def unboxed_expr() -> Expr:
    return ~lookup(col("id"), derived(boxed_receptors_table), "id", "id").is_valid()
