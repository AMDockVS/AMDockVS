from __future__ import annotations

from itertools import batched
from typing import Any, Iterator, Mapping

from pydantic import BaseModel, Field

from ms_flow.query import QuerySpec
from amdockvs.core.jobs import JobSpec
from amdockvs.docking.preparation.tasks import build_operations, prepare_entities, prepare_ligands_chain

from amdockvs.core.configuration import DEFAULT_OUTPUT_FLUSH_EVERY, batch_size_for
from amdockvs.chemistry.structures import inline_records
from amdockvs.core.payloads import far_from_disk, inline_structure, molecule_payload_id, payload_store, placed
from amdockvs.core.constants import AMDOCKVS_OFFLOADABLE_EXECUTORS
from amdockvs.docking.repository import iter_entity_rows, molecule_scope_spec
from amdockvs.chemistry.descriptors import BASIC_DESCRIPTOR_FIELDS
from amdockvs.models import LigandPrep, MoleculeModel, MoleculeRecord, ReceptorPrep
from amdockvs.project.strata_sinks import strata_graph_handler
from amdockvs.project.strata_store import BindingSiteStore, ReceptorPrepStore


# A molecule the engine can't prepare is excluded with the reason (docking skips it, Filter's
# "Excluded" scope lists it and brings it back) instead of blocking the whole docking.
PREP_UPSERT = strata_graph_handler(
    nodes=(
        {
            "name": "ligand_preps",
            "model": LigandPrep,
            "columns": ["molecule_id", "family", "payload_id", "error"],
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
            "columns": ["id", "has_3d", "has_hs", "is_minimized", "conformer_count", "current_payload_id",
                        *BASIC_DESCRIPTOR_FIELDS, "n_atoms"],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
        },
        {"name": "molecule_models", "model": MoleculeModel},
    ),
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

    For ligands with `force=False` it leaves out the ones already prepared, so counting it gives
    the job's total. Receptors keep them: a flexible site can still be missing its own.
    """
    return molecule_scope_spec(
        entity_kind=entity_kind,
        engine=params.engine,
        set_id=params.ligand_set_id if entity_kind == "ligand" else params.receptor_set_id,
        filters=unprepared_filters(
            params.ligand_filters if entity_kind == "ligand" else params.receptor_filters,
            entity_kind=entity_kind, engine=params.engine, force=bool(params.force)),
        fields=("id", "stored_payload_id", "current_payload_id", "has_3d"),
        order=("id",),
    )


def unprepared_filters(filters: Mapping[str, Any] | None, *, entity_kind: str, engine: str,
                       force: bool) -> dict[str, Any]:
    """`filters` narrowed to the ligands not yet prepared for `engine`, unless `force`: the
    count that declares the job's total and the feed that makes its chunks read the same rows."""
    if force or entity_kind == "receptor":
        return dict(filters or {})
    return {**(filters or {}), f"prepared_{str(engine).strip().lower()}": False}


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
    # Receptors: `_expand_receptor_sites` decides what is missing, since a receptor whose
    # rigid row is ready can still be missing a site's flexible preparation.
    return iter_entity_rows(
        project_db,
        entity_kind=entity_kind,
        engine=engine,
        set_id=set_id,
        filters=unprepared_filters(filters, entity_kind=entity_kind, engine=engine, force=force),
        fields=("id", "stored_payload_id", "current_payload_id", "has_3d", "has_hs", "prepared_payload_id"),
        order=("id",),
        batch_size=batch_size,
    )


def _expand_receptor_sites(project_db, rows: list[dict[str, Any]], *, family: str,
                           force: bool) -> list[dict[str, Any]]:
    """`rows` plus one extra row per active site that picked flexible side chains, minus the
    preparations already done (unless `force`).

    Carving a side chain out rewrites the rigid receptor too, so a site with flexible residues
    needs a preparation of its own (`binding_site_id`); the plain rigid row stays, and it is
    what every other site docks against.
    """
    ids = [int(row.get("id") or 0) for row in rows]
    picks: dict[int, list[tuple[int, list]]] = {}
    if ids:
        for site in BindingSiteStore(project_db).list_records(molecule_ids=ids, is_active=True):
            keys = list(site.flex_residues or [])
            if keys and site.id is not None:
                picks.setdefault(int(site.molecule_id), []).append((int(site.id), keys))
    done: set[tuple[int, int]] = set()
    if not force and ids:
        for prep in ReceptorPrepStore(project_db).list(family=str(family), receptor_molecule_ids=ids):
            if prep.get("rigid_payload_id") is not None:
                done.add((int(prep["receptor_molecule_id"]), int(prep.get("binding_site_id") or 0)))
    expanded: list[dict[str, Any]] = []
    for row in rows:
        molecule_id = int(row.get("id") or 0)
        if (molecule_id, 0) not in done:
            expanded.append(row)
        for site_id, keys in picks.get(molecule_id, []):
            if (molecule_id, site_id) not in done:
                expanded.append({**row, "binding_site_id": site_id,
                                 "flexible_residues": [str(k) for k in keys]})
    return expanded


def _with_structures(project_db, rows: list[dict[str, Any]], places: bool = False) -> list[dict[str, Any]]:
    """Each row with the bytes it is prepared from (`structure`, `structure_kind`), read in disk
    order; with `places`, where they are instead (`core.payloads.far_from_disk`)."""
    for row in rows:
        row["structure_payload_id"] = molecule_payload_id(row)
    ids = {row["structure_payload_id"] for row in rows} - {None}
    store = payload_store(project_db)
    read = (lambda ids: {pid: placed(ref) for pid, ref in store.references(ids).items()}) if places else store.get_many
    found, kinds = (read(ids), store.kinds(ids)) if ids else ({}, {})
    inline = inline_records(project_db, [row["id"] for row in rows
                                         if row["structure_payload_id"] is None and not row.get("record")])
    for row in rows:
        if row["structure_payload_id"] is None:
            row["structure"], row["structure_kind"] = (inline_structure(row) if row.get("record")
                                                       else inline.get(row["id"], (None, "")))
            continue
        row["structure"] = found.get(row["structure_payload_id"])
        row["structure_kind"] = kinds.get(row["structure_payload_id"], "")
    return rows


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
        batch_size=batch_size,
    )

    def chunk(rows: list[dict[str, Any]]) -> dict[str, Any]:
        return {
            "entity_kind": entity_kind,
            "engine": params.engine,
            "rows": _with_structures(project_db, rows, places),
            "keep_waters": bool(params.keep_waters),
            "keep_cofactors": bool(params.keep_cofactors),
            "ion_charges": bool(params.ion_charges),
            "build": {"3d": bool(params.build_3d), "hs": bool(params.add_hs),
                      "protonate": dict(params.protonation), "embed": dict(params.embedding)},
        }

    emitted = False
    for batch in batched(rows_iter, batch_size):
        rows = list(batch)
        if entity_kind == "receptor":
            # Flexible side chains belong to a binding site: one extra preparation per site
            # that picked some, carrying its residues into the worker payload.
            rows = _expand_receptor_sites(project_db, rows, family=params.engine,
                                          force=bool(params.force))
        emitted = True
        yield chunk(rows)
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
    output_flush_every = DEFAULT_OUTPUT_FLUSH_EVERY
    store_results = False
    task_label = staticmethod(preparation_label)

    run_chunk = staticmethod(prepare_entities)


class PrepareLigandsJobSpec(_PrepareEntitiesJobSpec):
    name = "amdock_prepare_ligands_job"
    task_name = "amdock_prepare_ligands_task"
    required = ()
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
    required = ()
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
