from __future__ import annotations

from itertools import batched
from typing import Any, Iterator, Mapping

from pydantic import BaseModel, Field

from ms_flow.query import QuerySpec
from ms_flow.sinks import catalog_sink, graph_sink
from amdockvs.core.jobs import JobSpec
from amdockvs.docking.preparation.tasks import prepare_entities, prepare_ligand_shards

from amdockvs.core.configuration import DEFAULT_OUTPUT_FLUSH_EVERY, batch_size_for
from amdockvs.core.payloads import molecule_payload_id, payload_store
from amdockvs.core.worker_io import worker_file, worker_output_dir
from amdockvs.io.shards import shard_number
from amdockvs.core.constants import AMDOCKVS_OFFLOADABLE_EXECUTORS
from amdockvs.docking.repository import (
    iter_entity_rows,
    molecule_scope_spec,
)
from amdockvs.models import LigandPrep, MoleculeRecord, ReceptorPrep
from amdockvs.molecules.storage import prepared_dir, prepared_role


# A molecule the engine can't prepare is excluded with the reason (docking skips it, Filter's
# "Excluded" scope lists it and brings it back) instead of blocking the whole docking.
PREP_UPSERT = graph_sink(
    nodes=(
        {
            "name": "ligand_preps",
            "model": LigandPrep,
            # Explicit columns: model-derived ones drop the pk, which here is (molecule_id, family).
            "columns": ["molecule_id", "family", "payload_id", "error"],
            "pk_field": "molecule_id",
            "write_mode": "upsert",
            "conflict_keys": ["molecule_id", "family"],
            "validate_model": False,
        },
        {
            "name": "receptor_preps",
            "model": ReceptorPrep,
            # `warnings` is written NULL too, so a re-preparation clears what the last one said.
            "columns": ["receptor_molecule_id", "family", "binding_site_id", "rigid_payload_id",
                        "flex_payload_id", "error", "warnings"],
            "write_mode": "upsert",
            "conflict_keys": ["receptor_molecule_id", "family", "binding_site_id"],
            "validate_model": False,
        },
        {
            "name": "molecule_failures",
            "model": MoleculeRecord,
            "columns": ["id", "excluded", "exclusion_reason"],
            "write_mode": "upsert",
            "conflict_keys": ["id"],
            "validate_model": False,
        },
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


def scope_spec(params: PreparationJobParams, *, entity_kind: str) -> QuerySpec:
    """The scope of a preparation, fully declared: the same WHERE that feeds the feed.

    `db_count` over this spec gives the ceiling of the scope: with `force=False` the feed also
    drops rows already prepared, which this spec does not say. That is why this job does not
    declare `total_chunks` — over-declaring would leave it never completing.
    """
    return molecule_scope_spec(
        entity_kind=entity_kind,
        engine=params.engine,
        set_id=params.ligand_set_id if entity_kind == "ligand" else params.receptor_set_id,
        filters=params.ligand_filters if entity_kind == "ligand" else params.receptor_filters,
        fields=("id", "stored_payload_id", "current_payload_id", "has_3d"),
        order=("id",),
    )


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
    rows = iter_entity_rows(
        project_db,
        entity_kind=entity_kind,
        engine=engine,
        set_id=set_id,
        filters=filters,
        fields=("id", "stored_payload_id", "current_payload_id", "has_3d", "prepared_payload_id"),
        order=("id",),
        batch_size=batch_size,
    )
    if force or entity_kind == "receptor":
        # Receptors: `_expand_receptor_sites` decides what is missing, since a receptor whose
        # rigid row is ready can still be missing a site's flexible preparation.
        return rows

    return (row for row in rows if not row.get("prepared_payload_id"))


def _expand_receptor_sites(project_db, rows: list[dict[str, Any]], *, family: str,
                           force: bool) -> list[dict[str, Any]]:
    """`rows` plus one extra row per active site that picked flexible side chains, minus the
    preparations already done (unless `force`).

    Carving a side chain out rewrites the rigid receptor too, so a site with flexible residues
    needs a preparation of its own (`binding_site_id`); the plain rigid row stays, and it is
    what every other site docks against.
    """
    from sqlmodel import select

    from amdockvs.models import BindingSite

    ids = [int(row.get("id") or 0) for row in rows]
    with project_db.get_session() as session:
        picks: dict[int, list[tuple[int, list]]] = {}
        for site_id, molecule_id, keys in session.exec(
            select(BindingSite.id, BindingSite.molecule_id, BindingSite.flex_residues)
            .where(BindingSite.molecule_id.in_(ids))
            .where(BindingSite.is_active == True)  # noqa: E712 - SQL expression
            .order_by(BindingSite.id)
        ).all():
            if keys:
                picks.setdefault(int(molecule_id), []).append((int(site_id), list(keys)))
        done: set[tuple[int, int]] = set() if force else {
            (int(molecule_id), int(site_id)) for molecule_id, site_id in session.exec(
                select(ReceptorPrep.receptor_molecule_id, ReceptorPrep.binding_site_id)
                .where(ReceptorPrep.receptor_molecule_id.in_(ids))
                .where(ReceptorPrep.family == str(family), ReceptorPrep.rigid_payload_id.is_not(None))
            ).all()
        }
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


def _with_structures(project_db, rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Each row with the bytes it is prepared from (`structure`, `structure_kind`), read in disk order."""
    for row in rows:
        row["structure_payload_id"] = molecule_payload_id(row)
    ids = {row["structure_payload_id"] for row in rows} - {None}
    store = payload_store(project_db)
    found, kinds = (store.get_many(ids), store.kinds(ids)) if ids else ({}, {})
    for row in rows:
        row["structure"] = found.get(row["structure_payload_id"])
        row["structure_kind"] = kinds.get(row["structure_payload_id"], "")
    return rows


def _iter_preparation_batches(
    *,
    project_db,
    entity_kind: str,
    params: PreparationJobParams,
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
            "rows": _with_structures(project_db, rows),
            "keep_waters": bool(params.keep_waters),
            "keep_cofactors": bool(params.keep_cofactors),
            "ion_charges": bool(params.ion_charges),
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
    )


class _PrepareEntitiesJobSpec(JobSpec):
    description = "Prepare ligands or receptors with a registered profile and persist their preparation rows."
    params_model = PreparationJobParams
    executor = "compute"
    supported_executors = AMDOCKVS_OFFLOADABLE_EXECUTORS
    output_spec = PREP_UPSERT
    output_flush_every = DEFAULT_OUTPUT_FLUSH_EVERY
    store_results = False

    run_chunk = staticmethod(prepare_entities)


class PrepareLigandsJobSpec(_PrepareEntitiesJobSpec):
    name = "amdock_prepare_ligands_job"
    task_name = "amdock_prepare_ligands_task"
    required = ()
    produces = ()
    steps = ("read the ligands (a PDBQT one is kept as it is)",
             "check each has 3D coordinates: none is an error, run Generate 3D first",
             "PDBQT: prepare_ligand_vina_pdbqt_from_mol (ms_adtools)",
             "store a preparation row per ligand")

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


class PrepareLigandShardsJobParams(BaseModel):
    """The sharded twin of `PreparationJobParams`: no set, filters, or sub-batching."""

    engine: str = "ad4"
    force: bool = False
    file_ids: list[int] | None = None  # the library files to prepare; None = every file
    # The part ids' prefix, fixed at submit: a resume makes the same ids and skips what it
    # committed (trap 17); a new submission is a new run, so a forced redo is no replay.
    run: str = ""


def _shards_to_prepare(parsed: PrepareLigandShardsJobParams, config: dict | None) -> Iterator[dict[str, Any]]:
    """The source shards the job prepares: those of the picked files (all without a pick) that
    have no prepared twin yet, or every one with `force`."""
    from ms_flow.core.data import catalog

    project_db = dict(config or {}).get("project_db")
    if project_db is None:
        raise ValueError("prepare_ligand_shards_job requires project_db in config.")
    picked = None if parsed.file_ids is None else {int(value) for value in parsed.file_ids}
    # whole: prepared once for everything, so undoing an exclusion needs no re-prep.
    rows = (catalog.shards(project_db, whole=True) if parsed.force
            else catalog.underived(project_db, prepared_role(parsed.engine)))
    # ponytail: filtered here, the files table is small
    return (row for row in rows if picked is None or int(row["file_id"]) in picked)


class PrepareLigandShardsJobSpec(JobSpec):
    """Whole shards per chunk: molecules in, PDBQT text out, a part per shard, appended to the
    containers of role `prepared:<family>` as it arrives (`catalog_sink`): what a canceled job
    made is kept, and its shards are not made again. The catalog is the state: no table of its own."""

    name = "amdock_prepare_ligand_shards_job"
    task_name = "amdock_prepare_ligand_shards_task"
    description = "Prepare a sharded screening library with a registered profile."
    params_model = PrepareLigandShardsJobParams
    executor = "compute"
    supported_executors = AMDOCKVS_OFFLOADABLE_EXECUTORS
    output_spec = catalog_sink()
    output_flush_every = DEFAULT_OUTPUT_FLUSH_EVERY
    store_results = False
    steps = ("read the shard's molecules",
             "3D for the ones without coordinates: generate_ligand_3d (RDKit ETKDGv3, one embedding, not optimized)",
             "PDBQT: prepare_ligand_vina_pdbqt_from_mol (ms_adtools); a molecule that fails is dropped",
             "write a part per shard")
    required = ()
    produces = ()

    @staticmethod
    def count_chunks(params: dict, config: dict | None = None) -> int:
        """A chunk per shard to prepare, or the one that closes an empty job: the job's total."""
        return max(1, sum(1 for _ in _shards_to_prepare(PrepareLigandShardsJobParams(**params), config)))

    @staticmethod
    def build_chunks(params: dict, config: dict | None = None) -> Iterator[dict[str, Any]]:
        from uuid import uuid4

        from ms_flow.core.data import catalog
        from ms_flow.strata_layout import for_project

        parsed = PrepareLigandShardsJobParams(**params)
        project_db = dict(config or {}).get("project_db")
        role = prepared_role(parsed.engine)
        todo = list(_shards_to_prepare(parsed, config))
        layout = for_project(project_db)
        collection = layout.root(role) if layout else None
        staging = (layout.directory.parent / "tmp" / "preparation" / collection.parent.name
                   if collection is not None else None)
        folders = {row["path"]: staging or prepared_dir(row["path"], parsed.engine) for row in todo}
        # What a dead run published but never registered goes first. ponytail: a second prep job
        # of the same family running now would lose its unregistered files; the UI runs one.
        for folder in set(folders.values()):
            catalog.sweep(project_db, folder)
        emitted, run = False, parsed.run or uuid4().hex[:12]  # no run: a caller that is not the API
        for row in todo:
            emitted = True
            yield {"engine": parsed.engine, "role": role, "shards": [{
                "shard_id": int(row["id"]),
                "shard_path": worker_file(row["path"]),
                "shard": shard_number(row),
                "generation_id": row["generation_id"],
                "output_dir": worker_output_dir(folders[row["path"]]),
                "import_batch_id": row["scope"],
                "shard_index": int(row["shard_index"]),
                "part": f"{run}:{int(row['id'])}",
            }]}
        if not emitted:
            # MF still needs one chunk to close the job out cleanly when nothing is pending.
            yield {"shards": [], "engine": parsed.engine, "role": role}

    run_chunk = staticmethod(prepare_ligand_shards)


prepare_ligands_job = PrepareLigandsJobSpec.to_job_definition()
prepare_receptors_job = PrepareReceptorsJobSpec.to_job_definition()
prepare_ligand_shards_job = PrepareLigandShardsJobSpec.to_job_definition()


__all__ = [
    "PreparationJobParams",
    "PrepareLigandShardsJobParams",
    "PrepareLigandShardsJobSpec",
    "prepare_ligand_shards_job",
    "PrepareLigandsJobSpec",
    "PrepareReceptorsJobSpec",
    "prepare_ligands_job",
    "prepare_receptors_job",
]
