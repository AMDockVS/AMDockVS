from __future__ import annotations

import json
from itertools import batched, chain
from typing import Any, Iterable, Iterator, Mapping
from uuid import uuid4

import numpy as np
from pydantic import BaseModel, Field

from ms_flow.query import QuerySpec
from amdockvs.core.jobs import JobSpec
from amdockvs.docking.preparation.tasks import build_operations, prepare_entities, prepare_ligands_chain

from amdockvs.core.configuration import batch_size_for
from amdockvs.chemistry.structures import with_structures
from amdockvs.core.payloads import far_from_disk
from amdockvs.core.rows import BYTES_SPAN
from amdockvs.core.constants import AMDOCKVS_OFFLOADABLE_EXECUTORS
from amdockvs.core.constants import TABLE_BINDING_SITES, TABLE_RECEPTOR_PREPS
from amdockvs.docking.repository import count_entity_rows, iter_entity_rows, molecule_scope_spec
from amdockvs.chemistry.descriptors import BASIC_DESCRIPTOR_FIELDS
from amdockvs.models import LigandPrep, MoleculeModel, MoleculeRecord, ReceptorPrep
from amdockvs.project.strata_sinks import strata_graph_handler
from amdockvs.project.strata_query import strata_count, strata_pages


# A molecule the engine can't prepare is excluded with the reason (docking skips it, Filter's
# "Excluded" scope lists it and brings it back) instead of blocking the whole docking.
PREP_UPSERT = strata_graph_handler(
    nodes=(
        {
            "name": "ligand_preps",
            "model": LigandPrep,
            "columns": ["molecule_id", "family", "pdbqt", "error"],
            "pk_field": "molecule_id",
            "write_mode": "upsert",
            "conflict_keys": ["molecule_id", "family"],
        },
        {
            "name": "receptor_preps",
            "model": ReceptorPrep,
            # `warnings` is written NULL too, so a re-preparation clears what the last one said.
            "columns": ["receptor_molecule_id", "family", "binding_site_id", "rigid_payload_id",
                        "flex_payload_id", "error", "warnings"],
            "write_mode": "upsert",
            "conflict_keys": ["receptor_molecule_id", "family", "binding_site_id"],
        },
        {
            "name": "molecule_failures",
            "model": MoleculeRecord,
            "columns": ["id", "excluded", "exclusion_reason"],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
        },
        # What a ligand preparation built first (`built_ligands`): the molecule's new structure,
        # as Build writes it. extra_data is left as it is.
        {
            "name": "molecules",
            "model": MoleculeRecord,
            "columns": ["id", "has_3d", "has_hs", "is_minimized", "conformer_count",
                        *BASIC_DESCRIPTOR_FIELDS, "n_atoms"],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
        },
        {"name": "molecule_structures", "table": "amd_molecule_structures"},  # `encoded_structures`
        {"name": "molecule_models", "model": MoleculeModel},
    ),
    segment=lambda _params: uuid4().hex,
)


class PreparationJobParams(BaseModel):
    # None -> settings (batch_sizes.ligand / batch_sizes.receptor), resolved at chunk-build time.
    batch_size: int | None = Field(default=None, ge=1)
    ligand_set_id: int | None = Field(default=None, ge=1)
    receptor_set_id: int | None = Field(default=None, ge=1)
    ligand_filters: dict[str, Any] = Field(default_factory=dict)
    receptor_filters: dict[str, Any] = Field(default_factory=dict)
    engine: str = "ad4"
    force: bool = False
    # Receptors only: what import kept is not automatically what gets docked. Off by default,
    # so a receptor prepared today is the same dry structure it was before these existed.
    keep_waters: bool = False
    keep_cofactors: bool = False
    ion_charges: bool = False  # bare Mg/Mn/Ca/Fe/Cu at their formal charge, not 0 (zinc stays 0)
    # Ligands only: the steps before the engine's, for those that lack what they make, and the
    # settings those steps run with (Compute's own, or what the panel's Advanced section says).
    build_3d: bool = False
    add_hs: bool = False
    protonation: dict[str, Any] = Field(default_factory=dict)
    embedding: dict[str, Any] = Field(default_factory=dict)


def scope_spec(params: PreparationJobParams, *, entity_kind: str) -> QuerySpec:
    """The scope of a preparation, fully declared: the same WHERE that feeds the feed.

    With `force=False` it leaves out what is already prepared, so counting it gives the job's
    total. Receptors: the rigid preparations only; the flexible sites still pending are
    `pending_flex_sites_spec`.
    """
    return molecule_scope_spec(
        entity_kind=entity_kind,
        engine=params.engine,
        set_id=params.ligand_set_id if entity_kind == "ligand" else params.receptor_set_id,
        filters=unprepared_filters(
            params.ligand_filters if entity_kind == "ligand" else params.receptor_filters,
            entity_kind=entity_kind, engine=params.engine, force=bool(params.force)),
        fields=("id", "has_stored", "has_current", "has_3d"),
        order=("id",),
    )


def unprepared_filters(filters: Mapping[str, Any] | None, *, entity_kind: str, engine: str,
                       force: bool) -> dict[str, Any]:
    """`filters` narrowed to the molecules not yet prepared for `engine` (a receptor: its rigid
    preparation), unless `force`: the count that declares the job's total and the feed that
    makes its chunks read the same rows."""
    if force:
        return dict(filters or {})
    return {**(filters or {}), f"prepared_{str(engine).strip().lower()}": False}


def pending_flex_sites_spec(params: PreparationJobParams,
                            fields: tuple[str, ...] = ("id",)) -> QuerySpec:
    """The active binding sites of the receptor scope that picked flexible side chains and lack
    their own preparation (all of them with `force`).

    Carving a side chain out rewrites the rigid receptor too, so such a site needs a preparation
    of its own (`binding_site_id`); the plain rigid row stays, and it is what every other site
    docks against. A site id is unique, so "done" is one column.
    """
    family = str(params.engine).strip().lower()
    filters: dict[str, Any] = {
        "is_active": True,
        "flex_residues_json__is_not_null": True,
        "flex_residues_json__ne": "[]",
        # Scoped by the receptor filters, not by their rigid state: a prepared receptor can
        # still miss a site's flexible preparation.
        "molecule_id__in_subquery": molecule_scope_spec(
            entity_kind="receptor", engine=family, set_id=params.receptor_set_id,
            filters=params.receptor_filters, fields=("id",), order=()),
    }
    if not params.force:
        filters["id__not_in_subquery"] = QuerySpec(
            table=TABLE_RECEPTOR_PREPS, fields=("binding_site_id",),
            filters={"family": family, "binding_site_id__ne": 0, "rigid_payload_id__is_not_null": True})
    return QuerySpec(table=TABLE_BINDING_SITES, fields=fields, filters=filters, order=("molecule_id", "id"))


def count_receptor_units(project_db, params: PreparationJobParams) -> int:
    """How many receptor preparations a job runs: the rigid ones pending plus the flexible
    sites pending. It reads what the feed reads, so it is the job's exact total."""
    return count_entity_rows(
        project_db, entity_kind="receptor", engine=params.engine, set_id=params.receptor_set_id,
        filters=unprepared_filters(params.receptor_filters, entity_kind="receptor",
                                   engine=params.engine, force=bool(params.force)),
    ) + strata_count(project_db, pending_flex_sites_spec(params))


_ROW_FIELDS = ("id", "has_stored", "has_current", "has_3d", "has_hs", "prepared_payload_id")


def _rows_for_preparation(
    *,
    project_db,
    entity_kind: str,
    engine: str,
    set_id: int | None,
    filters: Mapping[str, Any] | None,
    force: bool,
    batch_size: int,
) -> Iterator[dict[str, Any]]:
    return iter_entity_rows(
        project_db,
        entity_kind=entity_kind,
        engine=engine,
        set_id=set_id,
        filters=unprepared_filters(filters, entity_kind=entity_kind, engine=engine, force=force),
        fields=_ROW_FIELDS,
        order=("id",),
        batch_size=batch_size,
    )


def _pending_flex_rows(project_db, params: PreparationJobParams, batch_size: int) -> Iterator[dict[str, Any]]:
    """One row per pending flexible site: its receptor's row, the site and its residues."""
    sites = strata_pages(project_db, pending_flex_sites_spec(params, ("id", "molecule_id", "flex_residues_json")),
                         page_size=batch_size)
    for page in batched(sites, batch_size):
        ids = sorted({int(site["molecule_id"]) for site in page})
        receptors = {int(row["id"]): row for row in iter_entity_rows(
            project_db, entity_kind="receptor", engine=params.engine, set_id=params.receptor_set_id,
            filters={**params.receptor_filters, "id__in": ids}, fields=_ROW_FIELDS, order=("id",),
            batch_size=batch_size)}
        for site in page:
            row = receptors.get(int(site["molecule_id"]))
            if row is not None:
                yield {**row, "binding_site_id": int(site["id"]),
                       "flexible_residues": [str(k) for k in json.loads(site["flex_residues_json"] or "[]")]}


def by_range(rows: Iterable[Mapping[str, Any]], size: int) -> Iterator[list]:
    """``rows`` in id order, up to ``size`` at a time. A piece of half that or more ends where a
    range of BYTES_SPAN ids does, so that what a task returns is a whole shard whenever it can be."""
    piece: list = []
    for row in rows:
        if piece and (len(piece) >= size or (
                2 * len(piece) >= size and int(row["id"]) // BYTES_SPAN != int(piece[-1]["id"]) // BYTES_SPAN)):
            yield piece
            piece = []
        piece.append(row)
    if piece:
        yield piece


def count_by_range(ids: np.ndarray, size: int) -> int:
    """How many pieces `by_range` makes of rows with these sorted ids."""
    n = at = 0
    while at < len(ids):
        end = min(at + size, len(ids))
        # the first end of a range the piece meets once it holds half of its rows
        half = at + max(1, -(-size // 2))
        if half < end:
            ranges = ids[half - 1:end] // BYTES_SPAN
            crossed = np.flatnonzero(ranges[1:] != ranges[:-1])
            if len(crossed):
                end = half + int(crossed[0])
        at, n = end, n + 1
    return n


def _iter_preparation_batches(
    *,
    project_db,
    entity_kind: str,
    params: PreparationJobParams,
    places: bool = False,
) -> Iterator[dict[str, Any]]:
    set_id = params.ligand_set_id if entity_kind == "ligand" else params.receptor_set_id
    filters = params.ligand_filters if entity_kind == "ligand" else params.receptor_filters
    batch_size = max(1, int(params.batch_size or batch_size_for(entity_kind)))
    rows_iter = _rows_for_preparation(
        project_db=project_db,
        entity_kind=entity_kind,
        engine=params.engine,
        set_id=set_id,
        filters=filters,
        force=bool(params.force),
        # A page is a few queries whatever its size: ligands are read by the page, not by the chunk.
        batch_size=batch_size if entity_kind == "receptor" else max(batch_size, 1024),
    )
    if entity_kind == "receptor":
        # Only what is pending, so the chunks are exactly the count the job declared.
        rows_iter = chain(rows_iter, _pending_flex_rows(project_db, params, batch_size))
    # Each row with the bytes it is prepared from (`structure`, `structure_kind`); with `places`,
    # where they are instead (`core.payloads.far_from_disk`).
    rows_iter = with_structures(project_db, rows_iter, places=places)

    def chunk(rows: list[dict[str, Any]]) -> dict[str, Any]:
        return {
            "entity_kind": entity_kind,
            "engine": params.engine,
            "rows": rows,
            "keep_waters": bool(params.keep_waters),
            "keep_cofactors": bool(params.keep_cofactors),
            "ion_charges": bool(params.ion_charges),
            "build": {"3d": bool(params.build_3d), "hs": bool(params.add_hs),
                      "protonate": dict(params.protonation), "embed": dict(params.embedding)},
        }

    emitted = False
    pieces = by_range(rows_iter, batch_size) if entity_kind == "ligand" else batched(rows_iter, batch_size)
    for batch in pieces:
        emitted = True
        yield chunk(list(batch))
    if not emitted:
        # MF still needs one chunk to close the job out cleanly when the scope is empty.
        yield chunk([])


def _build_preparation_chunks(
    *,
    params: dict,
    config: dict | None,
    entity_kind: str,
) -> Iterator[dict[str, Any]]:
    parsed = PreparationJobParams(**params)
    config_map = dict(config or {})
    project_db = config_map.get("project_db")
    if project_db is None:
        raise ValueError(f"prepare_{entity_kind}s_job requires project_db in config.")
    yield from _iter_preparation_batches(
        project_db=project_db,
        entity_kind=entity_kind,
        params=parsed,
        places=far_from_disk(config_map),
    )


def preparation_label(payload: dict) -> str:
    """What a preparation chunk goes by in the monitor: `ligands 12-340 (128)`."""
    ids = [int(row.get("id") or 0) for row in payload.get("rows") or ()]
    kind = f"{payload.get('entity_kind') or 'molecule'}s"
    return f"{kind} {min(ids)}-{max(ids)} ({len(ids)})" if ids else f"{kind} (none)"


class _PrepareEntitiesJobSpec(JobSpec):
    description = "Prepare ligands or receptors with a registered profile and persist their preparation rows."
    params_model = PreparationJobParams
    executor = "compute"
    supported_executors = AMDOCKVS_OFFLOADABLE_EXECUTORS
    result_handler_factory = staticmethod(PREP_UPSERT)
    task_label = staticmethod(preparation_label)

    run_chunk = staticmethod(prepare_entities)


class PrepareLigandsJobSpec(_PrepareEntitiesJobSpec):
    name = "amdock_prepare_ligands_job"
    task_name = "amdock_prepare_ligands_task"
    produces = ()
    run_chunk = prepare_ligands_chain

    @staticmethod
    def steps(params) -> tuple[str, ...]:
        """What a ligand goes through, with the settings the build steps were given: only the
        steps a ligand can actually need are listed."""
        parsed = params if isinstance(params, PreparationJobParams) else PreparationJobParams(**dict(params or {}))
        build = {"3d": parsed.build_3d, "hs": parsed.add_hs,
                 "protonate": parsed.protonation, "embed": parsed.embedding}
        from amdockvs.chemistry.pipeline import describe_step

        missing = build_operations({"has_3d": False, "has_hs": False}, build)
        return ("read the ligands (a PDBQT one is kept as it is)",
                *(f"what it lacks: {describe_step(name, step)}" for name, step in missing),
                "PDBQT: prepare_ligand_vina_pdbqt_from_mol (ms_adtools)",
                "store the new structures and a preparation row per ligand; one that failed is excluded")

    @staticmethod
    def build_chunks(params: dict, config: dict | None = None) -> Iterator[dict[str, Any]]:
        yield from _build_preparation_chunks(params=params, config=config, entity_kind="ligand")


class PrepareReceptorsJobSpec(_PrepareEntitiesJobSpec):
    name = "amdock_prepare_receptors_job"
    task_name = "amdock_prepare_receptors_task"
    produces = ()
    steps = ("read the receptors (a PDBQT one is kept as it is)",
             "PDBQT: prepare_receptor_vina_pdbqt (ms_adtools), its flexible residues apart",
             "store a preparation row per receptor")

    @staticmethod
    def build_chunks(params: dict, config: dict | None = None) -> Iterator[dict[str, Any]]:
        yield from _build_preparation_chunks(params=params, config=config, entity_kind="receptor")


prepare_ligands_job = PrepareLigandsJobSpec.to_job_definition()
prepare_receptors_job = PrepareReceptorsJobSpec.to_job_definition()
__all__ = [
    "PreparationJobParams",
    "PrepareLigandsJobSpec",
    "PrepareReceptorsJobSpec",
    "prepare_ligands_job",
    "prepare_receptors_job",
]
