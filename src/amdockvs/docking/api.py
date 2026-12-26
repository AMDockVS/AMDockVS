from __future__ import annotations

import contextlib
from hashlib import blake2b
from dataclasses import dataclass
from itertools import batched, islice
from pathlib import Path
from typing import Any, Mapping
from uuid import uuid4

import numpy as np

from ms_flow.selection import Selection
from ms_flow.strata import IdSet

import amdockvs.docking.results.repository as results_repo
from amdockvs.core.configuration import DEFAULT_DOCKING_BATCH_SIZE, LIGAND_CHUNK_CAP, app_config, auto_chunk_size, batch_size_for
from amdockvs.core.rows import BYTES_SPAN
from amdockvs.core.constants import (
    DEFAULT_LOCAL_CPU_EXECUTOR,
    DEFAULT_VINA_COMMAND,
)
from amdockvs.docking.repository import (
    unboxed_expr,
    unprepared_expr,
    count_entity_rows,
    top_ligands_spec,
    entity_ids,
    get_molecule_rows_by_ids,
    iter_entity_rows,
    list_complex_rows,
    list_entity_rows,
    list_receptor_ids_in_set,
    molecule_scope_spec,
)


class MissingLigand3DError(RuntimeError):
    """Ligand preparation was asked for ligands with no 3D coordinates. `count` is how many,
    so a caller can offer to generate them instead of only reporting it."""

    def __init__(self, message: str, *, count: int) -> None:
        super().__init__(message)
        self.count = int(count)


# How many offending ids a requirement check reports. They exist to be read by a human in a
# dialog, and the caller gets the exact count separately.
MISSING_SAMPLE_SIZE = 10
from amdockvs.docking.engines.programs import (
    DockingEngineConfig,
    DockingProgramSpec,
    VINA_PROGRAM,
    get_docking_program,
    list_docking_programs,
)
from amdockvs.docking.pairs import site_targets
from amdockvs.docking.jobs import (
    count_pending_docking_pairs,
    count_pending_redocking_pairs,
    screening_input_keys,
    DockingJobParams,
    DockingJobSpec,
    RedockingJobParams,
    docking_job,
    redocking_job,
)
from amdockvs.docking.results.jobs import (
    DiagramJobParams,
    InteractionJobParams,
    diagram_job,
    interactions_job,
)
from amdockvs.docking.rescore_jobs import RescoreJobParams, rescore_job
from amdockvs.docking.rerun import (
    check_protocol_conflict, clear_previous_docking, resolved_protocol, stored_protocol_hash)
from amdockvs.docking.campaign import (
    dock_rows_campaign, pack_rows, transport_folder,
)
from amdockvs.docking.preparation.jobs import (
    PreparationJobParams,
    count_by_range,
    count_receptor_units,
    prepare_ligands_job,
    prepare_receptors_job,
    unprepared_filters,
)
from amdockvs.core.normalize import PathLike
from amdockvs.molecules import scope_ids
from amdockvs.molecules.scopes import MoleculeScope, is_molecule_scope, scope_payload
from amdockvs.binding_sites.repository import active_sites, site_payload
from amdockvs.docking.residues import residues_in_box
from amdockvs.chemistry.structures import molecule_structure, structure_file
from amdockvs.io.formats import as_pdb
from amdockvs.molecules.api import ensure_molecule_set_ref
from amdockvs.models import MoleculeRecord
from amdockvs.models.docking import box_error
from amdockvs.project.sets import ComplexSetRef, MoleculeSetRef, prepared_molecules_spec
from amdockvs.project.strata_query import StrataScope, strata_ids
from amdockvs.project.strata_store import (
    BindingSiteStore,
    DockingResultStore,
    ReceptorPrepStore,
    StrataMoleculeStore,
)
from amdockvs.workflows.rules import apply_workflow_filters


def _validated_engine_config(
    program: DockingProgramSpec,
    overrides: dict[str, Any] | None,
    **legacy,
) -> dict[str, Any]:
    values = {}
    for key, value in legacy.items():
        field = program.config_model.model_fields.get(key)
        shared = DockingEngineConfig.model_fields.get(key)
        if field is not None and (shared is None or field.default == shared.default or value != shared.default):
            values[key] = value
    values.update(overrides or {})
    return program.validate_config(values)


# The engine knobs every docking job carries as flat fields, with the type each one is stored as.
_ENGINE_FIELDS = {
    "exhaustiveness": int,
    "num_modes": int,
    "scoring_function": str,
    "vina_command": str,
    "vina_cpu": int,
    "seed": int,
    "spacing": float,
    "energy_range": float,
    "min_rmsd": float,
}


def _engine_fields(resolved: dict[str, Any], knobs: dict[str, Any]) -> dict[str, Any]:
    """The flat engine fields of a job: the validated config wins, the call's own knobs fill in
    what the program's config model does not know."""
    return {name: cast(resolved.get(name, knobs[name])) for name, cast in _ENGINE_FIELDS.items()}


def _scope_asks_prepared(filters: Mapping[str, Any], engine: str) -> bool:
    """Whether a scope already filters by "prepared", so it holds no unprepared molecule.
    Asking anyway would replace its flag (a scope keeps one preparation flag) and count the
    whole library instead of nothing."""
    engine_key = str(engine).strip().lower()
    return any(filters.get(key) for key in ("prepared", "prepared_engine", f"prepared_{engine_key}"))


def _requirements_message(program: str, check: Mapping[str, Any]) -> str:
    """What blocks a docking run, in words: how many of what, and which ids (a sample)."""
    counts, missing = dict(check.get("counts") or {}), dict(check.get("missing") or {})
    lines = []
    if not counts.get("ligands_total"):
        lines.append("no ligands in the scope")
    if not counts.get("receptors_total"):
        lines.append("no receptors in the scope")
    # `missing` holds capped samples, so the real numbers come from `counts`.
    for count, total, what, sample in (
        ("ligands_missing", "ligands_total", "ligands are not prepared", "ligands_prepared"),
        ("receptors_missing", "receptors_total", "receptors are not prepared", "receptors_prepared"),
        ("receptor_grids_missing", "receptors_total", "receptors have no grid box", "receptor_binding_sites"),
    ):
        if counts.get(count) and not (count == "ligands_missing" and counts.get("ligands_ready")):
            # Unprepared ligands are named only when none is ready: otherwise they do not block.
            ids = ", ".join(str(i) for i in missing.get(sample) or [])
            more = ", …" if counts[count] > len(missing.get(sample) or []) else ""
            lines.append(f"{counts[count]} of {counts[total]} {what} (ids {ids}{more})")
    return (
        f"Docking with {program} can't start: " + "; ".join(lines) + ". "
        "Prepare them (the Prep Status tab shows why one failed) or exclude them, and run again."
    )


def _recorded_cofactors(receptor: MoleculeRecord) -> tuple[str, ...] | None:
    """The cofactor codes import recorded for ``receptor`` (the kept ones), or None when it
    recorded none at all - which is not the same as recording an empty list."""
    components = ((receptor.extra_data or {}).get("structure") or {}).get("components")
    if not isinstance(components, Mapping) or not isinstance(components.get("cofactors"), list):
        return None
    return tuple(sorted({str(c.get("resname") or "").upper() for c in components["cofactors"]
                         if isinstance(c, Mapping) and c.get("resname")}))


@dataclass
class DockingAPI:
    runtime: Any

    def _project_db(self):
        self.runtime._require_active_project()
        return self.runtime.workspace.project_db

    def list_programs(self) -> tuple[DockingProgramSpec, ...]:
        return list_docking_programs()

    def check_protocol(
        self, *, program: str, engine_config: dict, protocol_metadata: dict | None = None,
        replace_existing: bool = False,
    ) -> dict:
        """Check the program's current configuration without deleting or submitting anything."""
        if not isinstance(replace_existing, bool):
            raise ValueError("replace_existing must be a boolean.")
        project_db = self._project_db()
        spec = self.get_program_spec(program)
        protocol = resolved_protocol(spec, spec.validate_config(engine_config), protocol_metadata)
        check_protocol_conflict(
            project_db, program=spec, protocol=protocol,
            replace_existing=replace_existing,
        )
        return protocol

    def stored_protocol_hash(self, *, program: str, protocol_hash: str) -> str:
        """The hash a run of this configuration will dock and skip under (`check_protocol` keeps an
        older project's hash for an unchanged configuration), without checking for a conflict."""
        return stored_protocol_hash(
            self._project_db(), program=self.get_program_spec(program), protocol_hash=str(protocol_hash or ""))

    def preparation_summary(
            self,
            scope: MoleculeScope,
            *,
            role_type: str,
            engine: str = "ad4",
    ) -> dict[str, int]:
        """Return total/ready/failed preparation counts for a molecule scope."""
        self.runtime._require_active_project()
        normalized_role = str(role_type or "").strip().lower()
        normalized_engine = str(engine or "ad4").strip().lower()
        if normalized_role not in {"ligand", "receptor"}:
            raise ValueError("role_type must be 'ligand' or 'receptor'.")
        # Count each side alone first: a family with no state row of that kind anywhere needs
        # no join with the scope (the common case before the first preparation).
        from amdockvs.molecules.api import _molecule_spec

        molecules = self.runtime.molecules
        flags = {"is_ligand" if normalized_role == "ligand" else "is_receptor": True, "prepared_engine_key": normalized_engine}

        def side(ready: bool):
            return (prepared_molecules_spec(role_type=normalized_role, engine=normalized_engine, is_ready=ready),
                    _molecule_spec(molecules.filter(scope, filters={**flags, "prepared": ready})))

        return self.runtime.read_data(preparation_counts, _molecule_spec(scope), side(True), side(False))

    def unprepared_molecules_clause(self, *, role_type: str, engines: list[str] | tuple[str, ...]):
        """Opaque SmartTable clause selecting molecules not ready for every engine family."""
        self.runtime._require_active_project()
        role = str(role_type or "").strip().lower()
        if role not in {"ligand", "receptor"}:
            raise ValueError("role_type must be 'ligand' or 'receptor'.")
        normalized_engines = tuple(
            dict.fromkeys(str(value or "").strip().lower() for value in engines if str(value or "").strip()))
        prepared = tuple(prepared_molecules_spec(role_type=role, engine=engine) for engine in normalized_engines)
        if not self.runtime.read(all_select_some, prepared):
            return None  # a family nothing is ready for leaves every row in: no anti-join to run
        if not normalized_engines:
            return None
        return StrataScope(unprepared_expr(role, normalized_engines), not_in_all=prepared)

    def receptor_setup_clause(self, *, engines: list[str] | tuple[str, ...]):
        """SmartTable clause for receptors needing preparation or an active search box."""
        unprepared = self.unprepared_molecules_clause(role_type="receptor", engines=engines)
        if unprepared is None:
            return None
        return StrataScope(unprepared.expr | unboxed_expr())

    def delete_results(self, result_ids: list[int] | tuple[int, ...], *, with_siblings: bool = False) -> int:
        """Delete results, their interactions and files. `with_siblings`: every pose of the same
        receptor, ligand, protocol and run as each id goes too — what a Results ligand row
        (its best pose) stands for."""
        self.runtime._require_active_project()
        from amdockvs.project.deletion import delete_docking_results, delete_results_where

        project_db = self.runtime.workspace.project_db
        if not with_siblings:
            return delete_docking_results(project_db, result_ids)
        seed_ids = {int(i) for i in result_ids if int(i) > 0}
        if not seed_ids:
            return 0
        all_rows = DockingResultStore(project_db).list()
        groups = {
            (
                int(r.get("receptor_molecule_id") or 0),
                int(r.get("ligand_molecule_id") or 0),
                int(r.get("docking_run_id") or 0),
            )
            for r in all_rows
            if int(r.get("id") or 0) in seed_ids
        }
        if not groups:
            return 0
        return delete_results_where(
            project_db,
            lambda r: (
                int(r.get("receptor_molecule_id") or 0),
                int(r.get("ligand_molecule_id") or 0),
                int(r.get("docking_run_id") or 0),
            ) in groups,
        )

    @staticmethod
    def get_program_spec(program: str | None = None) -> DockingProgramSpec:
        return get_docking_program(program)

    def pairs_per_task(self, program_spec: DockingProgramSpec, batch_size: int | None = None) -> int:
        """Pairs per docking task: `batch_size` when a caller gives one, else the program's own
        setting (`docking.<engine>.batch_size`)."""
        config = getattr(app_config(self.runtime).docking, program_spec.docking_engine, None)
        return max(1, int(batch_size or getattr(config, "batch_size", 0) or DEFAULT_DOCKING_BATCH_SIZE))

    def autobatch(self, program_spec: DockingProgramSpec, batch_size: int | None = None) -> int:
        """Tasks a docking job starts at, in its chunks, when the executor sizes them: the
        program's `docking.<engine>.autobatch` pairs, never under one chunk; 0 when it has none."""
        config = getattr(app_config(self.runtime).docking, program_spec.docking_engine, None)
        pairs = int(getattr(config, "autobatch", 0) or 0)
        return max(1, pairs // self.pairs_per_task(program_spec, batch_size)) if pairs else 0

    @staticmethod
    def _entity_filters_for_workflow(
            scope: dict[str, Any],
            *,
            role: str,
            workflow: str = VINA_PROGRAM.workflow_key,
    ) -> dict[str, Any]:
        filters = dict(scope.get("filters") or {})
        filters.setdefault("excluded", False)
        filters = apply_workflow_filters(filters, workflow=workflow, role=role)
        if scope.get("limit") is not None:
            filters["_limit"] = scope.get("limit")
        return filters

    def _program_scope_filters(
            self,
            scope: dict[str, Any],
            *,
            role: str,
            program: DockingProgramSpec,
    ) -> dict[str, Any]:
        filters = self._entity_filters_for_workflow(scope, role=role, workflow=program.workflow_key)
        if scope.get("limit") is not None:
            filters["_limit"] = scope.get("limit")
        return filters

    def _submit_preparation_job(
            self,
            job_def,
            *,
            params: PreparationJobParams,
            executor_name: str,
            depends_on: list[str] | None = None,
            total_chunks: int | None = None,
    ) -> str:
        self.runtime._require_active_project()
        return self.runtime.submit_job(
            job_def,
            params=params.model_dump(mode="python"),
            executor_name=executor_name,
            depends_on=depends_on,
            total_chunks=total_chunks,
        )

    def check_ligand_preparation_required(
            self,
            *,
            program: str = VINA_PROGRAM.key,
            ligand_set: MoleculeSetRef | MoleculeScope | int | None = None,
            force: bool = False,
    ) -> dict[str, Any]:
        self.runtime._require_active_project()
        program_spec = self.get_program_spec(program)
        ligand_set_ref = None if ligand_set is None or is_molecule_scope(ligand_set) else ensure_molecule_set_ref(
            self.runtime, ligand_set, name="prepare_ligands_check_input")
        ligand_scope = scope_payload(ligand_set) if is_molecule_scope(ligand_set) else {}
        ligand_filters = self._program_scope_filters(ligand_scope, role="ligand", program=program_spec)
        project_db = self.runtime.workspace.project_db
        set_id = None if ligand_set_ref is None else int(ligand_set_ref.id)
        prep_engine = program_spec.preparation_engine
        total = count_entity_rows(
            project_db, entity_kind="ligand", engine=prep_engine, set_id=set_id, filters=ligand_filters
        )
        # The offenders are only ever counted or shown to a user, so fetch a sample, not the
        # whole list: on a million-ligand library the full list is both the slow part and an
        # unreadable error message.
        # The program says whether it needs coordinates: Meeko does, DiffDock docks from the
        # SMILES. Asking anyway would block a program on a precondition it does not have.
        missing_has_3d: list[int] = []
        missing_total = 0
        # A scope that already asks for 3D (or for prepared ligands, which implies it) holds no
        # ligand without coordinates: flipping the flag would replace the scope's own filter.
        scope_has_3d = bool(ligand_filters.get("has_3d")) or (
            not force and _scope_asks_prepared(ligand_filters, prep_engine))
        if program_spec.requires_ligand_3d and not scope_has_3d:
            missing_filters = unprepared_filters(
                {**ligand_filters, "has_3d": False}, entity_kind="ligand", engine=prep_engine, force=force,
            )
            missing_has_3d = entity_ids(
                project_db,
                entity_kind="ligand",
                engine=prep_engine,
                set_id=set_id,
                filters=missing_filters,
                limit=MISSING_SAMPLE_SIZE + 1,
            )
            missing_total = (
                len(missing_has_3d)
                if len(missing_has_3d) <= MISSING_SAMPLE_SIZE
                else count_entity_rows(
                    project_db,
                    entity_kind="ligand",
                    engine=prep_engine,
                    set_id=set_id,
                    filters=missing_filters,
                )
            )
        return {
            "ready": bool(total) and not missing_has_3d,
            "operation": program_spec.operation_name("prepare_ligands"),
            "missing": {
                "ligands_has_3d": missing_has_3d[:MISSING_SAMPLE_SIZE],
            },
            "required_jobs": {
                "ligands_has_3d": "runtime.chemistry.generate_3d_ligands(...)",
            },
            "counts": {
                "ligands_total": total,
                "ligands_missing_has_3d": missing_total,
                "ligands_ready_has_3d": total - missing_total,
            },
        }

    def prepare_ligands(
            self,
            *,
            program: str = VINA_PROGRAM.key,
            ligands: MoleculeSetRef | MoleculeScope | Selection[MoleculeRecord] | int | None = None,
            ligand_set: MoleculeSetRef | MoleculeScope | int | None = None,
            batch_size: int | None = None,  # None -> automatic from the scope size
            force: bool = False,
            executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
            depends_on: list[str] | None = None,
            check_required: bool = True,
            build_3d: bool = True,
            add_hs: bool = True,
            protonation: Mapping[str, Any] | None = None,
            embedding: Mapping[str, Any] | None = None,
            skip_empty: bool = False,
    ) -> str | None:
        """`build_3d`/`add_hs`: a ligand without 3D gets it, one with no Hs gets them, in the same
        job before the engine's preparation; one that fails is excluded.

        `protonation`/`embedding` are the Compute settings those steps run with (method, pH,
        seed, timeout_s). Unset, they are Compute's defaults (explicit Hs, ETKDGv3). Protonation runs
        before the 3D, since embedding only adds generic Hs."""
        if ligands is not None:
            if ligand_set is not None:
                raise ValueError("Pass either ligands or ligand_set, not both.")
            ligand_set = ligands
        program_spec = self.get_program_spec(program)
        if not program_spec.requires_ligand_preparation:
            raise ValueError(f"Docking program '{program_spec.key}' does not require ligand preparation.")
        ligand_set_ref = None if ligand_set is None or is_molecule_scope(ligand_set) else ensure_molecule_set_ref(
            self.runtime, ligand_set, name="prepare_ligands_input")
        ligand_scope = scope_payload(ligand_set) if is_molecule_scope(ligand_set) else {}
        ligand_filters = self._program_scope_filters(ligand_scope, role="ligand", program=program_spec)
        # The count and the job's feed use the same scope, including the requested preparation family.
        to_prepare, batch_size, total_chunks = self.runtime.read(
            ligand_preparation_plan, program_spec.preparation_engine,
            None if ligand_set_ref is None else int(ligand_set_ref.id),
            unprepared_filters(ligand_filters, entity_kind="ligand", engine=program_spec.preparation_engine, force=force),
            batch_size, [flag for flag, wanted in (("has_3d", build_3d), ("has_hs", add_hs)) if wanted],
        )
        if skip_empty and not depends_on and not to_prepare:
            return None
        # In a deferred pipeline (workflow) prepare is submitted up-front to WAIT for the 3D job,
        # so a submit-time has_3d gate would always fail — pass check_required=False to skip it;
        # the prepare job's chunk build runs after its dependencies and sees the 3D ligands.
        if check_required and not build_3d:
            requirement_check = self.check_ligand_preparation_required(
                program=program_spec.key, ligand_set=ligand_set, force=force)
            if not bool(requirement_check.get("ready")):
                counts = requirement_check.get("counts") or {}
                sample = list((requirement_check.get("missing") or {}).get("ligands_has_3d") or [])
                total = int(counts.get("ligands_total") or 0)
                if total <= 0:
                    raise RuntimeError("prepare_ligands did not resolve any ligands to process.")
                missing_count = int(counts.get("ligands_missing_has_3d") or len(sample))
                shown = ", ".join(str(value) for value in sample)
                if missing_count > len(sample):
                    shown = f"{shown}, … (+{missing_count - len(sample)})"
                raise MissingLigand3DError(
                    f"Missing has_3d for {missing_count} ligand(s): {shown}. "
                    "Run runtime.chemistry.generate_3d_ligands(...) first.",
                    count=missing_count,
                )
        params = PreparationJobParams(
            batch_size=batch_size,
            ligand_set_id=None if ligand_set_ref is None else int(ligand_set_ref.id),
            ligand_filters=ligand_filters,
            engine=program_spec.preparation_engine,
            force=force,
            build_3d=build_3d,
            add_hs=add_hs,
            # Checked here, where the external tool can still be resolved (the worker only runs it).
            protonation=self.runtime.chemistry._step_params("protonate", dict(protonation or {})),
            embedding=self.runtime.chemistry._step_params("generate_3d", dict(embedding or {})),
        )
        return self._submit_preparation_job(
            prepare_ligands_job,
            params=params,
            executor_name=executor_name,
            depends_on=depends_on,
            total_chunks=total_chunks,
        )

    def prepare_receptors(
            self,
            *,
            program: str = VINA_PROGRAM.key,
            receptors: MoleculeSetRef | MoleculeScope | Selection[MoleculeRecord] | int | None = None,
            receptor_set: MoleculeSetRef | MoleculeScope | int | None = None,
            batch_size: int | None = None,  # None -> settings (batch_sizes.receptor)
            force: bool = False,
            keep_waters: bool = False,
            keep_cofactors: bool = False,
            ion_charges: bool = False,
            executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
            depends_on: list[str] | None = None,
            skip_empty: bool = False,
    ) -> str | None:
        if receptors is not None:
            if receptor_set is not None:
                raise ValueError("Pass either receptors or receptor_set, not both.")
            receptor_set = receptors
        program_spec = self.get_program_spec(program)
        if not program_spec.requires_receptor_preparation:
            raise ValueError(f"Docking program '{program_spec.key}' does not require receptor preparation.")
        receptor_set_ref = None if receptor_set is None or is_molecule_scope(receptor_set) else ensure_molecule_set_ref(
            self.runtime, receptor_set, name="prepare_receptors_input")
        receptor_scope = scope_payload(receptor_set) if is_molecule_scope(receptor_set) else {}
        receptor_filters = self._program_scope_filters(receptor_scope, role="receptor", program=program_spec)
        params = PreparationJobParams(
            batch_size=batch_size,
            receptor_set_id=None if receptor_set_ref is None else int(receptor_set_ref.id),
            receptor_filters=receptor_filters,
            engine=program_spec.preparation_engine,
            force=force,
            keep_waters=keep_waters,
            keep_cofactors=keep_cofactors,
            ion_charges=ion_charges,
        )
        # The rigid receptors and flexible sites still pending, read as the feed reads them: the
        # job's exact total, so the monitor knows it from the start.
        to_prepare = self.runtime.read(count_pending_receptor_units, params)
        if skip_empty and not depends_on and not to_prepare:
            return None
        batch = int(batch_size or batch_size_for("receptor"))
        return self._submit_preparation_job(
            prepare_receptors_job,
            params=params,
            executor_name=executor_name,
            depends_on=depends_on,
            total_chunks=max(1, -(-to_prepare // batch)),
        )

    def set_grid(
            self,
            *,
            receptor_id: int,
            center: tuple[float, float, float],
            size: tuple[float, float, float],
            spacing: float = 0.375,
            engine: str = "vina",
            metadata: dict[str, Any] | None = None,
            name: str = "Manual Site",
            source: str = "manual",
            source_ref: str = "",
    ) -> dict[str, Any]:
        """Save a box as the receptor's active site. A box drawn around a reference ligand says
        so (`source="ligand"`, `source_ref=str(ligand_id)`, e.g. `name="SAR405 site"`), as the
        sites found at import do; the default is a manual one."""
        self.runtime._require_active_project()
        if (problem := box_error(center, size, spacing)) is not None:
            raise ValueError(problem)
        engine_name = str(engine or "vina")
        site = self.runtime.binding_sites.save_site(
            molecule_id=int(receptor_id),
            name=str(name or "Manual Site"),
            source=str(source or "manual"),
            source_ref=str(source_ref or ""),
            center=tuple(float(value) for value in center),
            size=tuple(float(value) for value in size),
            binding_site_id=None,
            set_active=True,
            extra_data={
                **dict(metadata or {}),
                "engine": engine_name,
                "spacing": float(spacing),
            },
        )
        return {
            "receptor_id": int(receptor_id),
            "engine": engine_name,
            "binding_site_id": int(site.id or 0) or None,
            "center": [float(site.center_x or 0.0), float(site.center_y or 0.0), float(site.center_z or 0.0)],
            "size": [float(site.size_x or 0.0), float(site.size_y or 0.0), float(site.size_z or 0.0)],
            "spacing": float((site.extra_data or {}).get("spacing") or spacing),
        }

    def get_grid(self, *, receptor_id: int, engine: str = "vina",
                 binding_site_id: int | None = None) -> dict[str, Any] | None:
        """The box of one of the receptor's sites: `binding_site_id` picks it, else the first
        active one (a receptor may have several)."""
        self.runtime._require_active_project()
        engine_name = str(engine or "vina")
        project_db = self.runtime.workspace.project_db
        receptor = StrataMoleculeStore(project_db).get(int(receptor_id))
        if receptor is None or not bool(getattr(receptor, "is_receptor", False)):
            return None
        site = self._flex_site(project_db, int(receptor_id), binding_site_id)
        if site is None or not bool(site.is_defined):
            return None
        extra_data = dict(site.extra_data or {})
        return {
            "engine": engine_name,
            "binding_site_id": int(site.id or 0) or None,
            "center": [float(site.center_x or 0.0), float(site.center_y or 0.0), float(site.center_z or 0.0)],
            "size": [float(site.size_x or 0.0), float(site.size_y or 0.0), float(site.size_z or 0.0)],
            "spacing": float(extra_data.get("spacing") or 0.375),
        }

    @contextlib.contextmanager
    def _receptor_as_pdb(self, receptor):
        """The receptor's stored structure as a PDB file for the block, or None when it has none.
        The source structure is read, not the prepared one: preparation keeps its metals."""
        path = structure_file(self.runtime.workspace.project_db, receptor)
        if path is None:
            yield None
            return
        with as_pdb(path) as readable:
            yield readable

    def method_misfit_receptor_ids(self, *, method: str) -> list[int]:
        """Receptors whose active box does not fit the docking `method` (methods.py).
        Receptors without a box are not judged: the user still has to define one. The source
        structure is read: preparation keeps its metals."""
        import numpy as np
        from ms_flow.strata import Table

        from amdockvs.docking.methods import get_method

        zinc_site = get_method(method).zinc_site
        project_db = self._project_db()
        return Table.cached_read(
            project_db, ("receptor_method_misfits", zinc_site),
            lambda: np.asarray(self._method_misfits(project_db, zinc_site), dtype=np.int64),
        ).tolist()

    def _method_misfits(self, project_db, zinc_site: bool) -> list[int]:
        from amdockvs.docking.methods import atoms_in_box

        active = BindingSiteStore(project_db).list_records(is_active=True)
        store = StrataMoleculeStore(project_db)
        misfits: list[int] = []
        for group in batched(active, 256):
            receptors = store.get_many([int(site.molecule_id) for site in group])
            for site in group:
                receptor = receptors.get(int(site.molecule_id))
                if receptor is None or not receptor.is_receptor:
                    continue
                box = site_payload(site)
                if box is None:
                    continue
                atoms = self._receptor_zinc_atoms(project_db, receptor)
                if atoms is not None and atoms_in_box(atoms, box["center"], box["size"]) != zinc_site:
                    misfits.append(int(receptor.id))
        return misfits

    def _receptor_zinc_atoms(self, project_db, receptor):
        """The Zn atoms of a receptor's source structure, cached by content."""
        from amdockvs.docking.methods import zinc_atoms
        from ms_flow.payloads import scratch_file

        data, kind = molecule_structure(project_db, receptor)
        if data is None:
            return None
        key = kind, blake2b(data, digest_size=16).digest()
        cache = self.__dict__.setdefault("_zinc_by_payload", {})
        if key not in cache:
            if b"zn" not in data.lower():
                cache[key] = ()  # no Zn anywhere: skip the PDB rendering, the cost of this check
            else:
                with scratch_file(data, f".{kind or 'pdb'}") as path, as_pdb(path) as readable:
                    cache[key] = zinc_atoms(readable)  # mmCIF too: the Zn check reads PDB columns
        return cache[key]

    def receptor_cofactors(
            self,
            receptors: MoleculeScope | Selection[MoleculeRecord] | None = None,
            *,
            unprepared_for: tuple[str, ...] | list[str] = (),
    ) -> dict[int, tuple[str, tuple[str, ...]]]:
        """{receptor_id: (name, cofactor HET codes)} for the receptors in ``receptors`` (all of
        them when None) whose stored structure holds a cofactor; receptors with none are left out.

        These are the cofactors import kept, and exactly the ones `prepare_receptors` drops
        unless ``keep_cofactors=True``. Import records them per receptor (the preview's
        ``structure.components.cofactors``, written by the bulk path too), so a proteome costs
        one pass over its rows and no structure is read; only a receptor with no such record
        (made some other way) has its structure parsed. ``unprepared_for`` (engine families)
        leaves out the receptors already prepared for every one of them: the ones a run
        without ``force`` would not touch."""
        self.runtime._require_active_project()
        project_db = self._project_db()
        skip: set[int] = set()
        engines = [str(e).strip().lower() for e in unprepared_for if str(e).strip()]
        if engines:
            prep_store = ReceptorPrepStore(project_db)
            ready = [
                {
                    int(row["receptor_molecule_id"])
                    for row in prep_store.list(family=engine)
                    if row.get("rigid_payload_id") is not None
                }
                for engine in engines
            ]
            skip = set.intersection(*ready) if ready else set()
        found: dict[int, tuple[str, tuple[str, ...]]] = {}
        for receptor in self.runtime.molecules.filter(receptors, filters={"is_receptor": True}, order=("id",)):
            if int(receptor.id) in skip:
                continue
            codes = _recorded_cofactors(receptor)
            if codes is None:
                codes = self._receptor_cofactor_codes(project_db, receptor)
            if codes:
                found[int(receptor.id)] = (str(receptor.name or f"#{receptor.id}"), codes)
        return found

    def receptor_cofactor_summary(
            self, scope: MoleculeScope | Selection[MoleculeRecord],
    ) -> tuple[dict[int, tuple[str, tuple[str, ...]]], int]:
        """Cofactors and the size of the receptor scope, cached until the project changes."""
        stamp = self._project_db().change_stamp()
        signature = stamp, scope_payload(scope)
        cached = getattr(self, "_cofactor_summary", None)
        if stamp is not None and cached is not None and cached[0] == signature:
            return cached[1]
        found = self.receptor_cofactors(scope)
        summary = found, self.runtime.molecules.count(scope) if found else 0
        self._cofactor_summary = signature, summary
        return summary

    def _receptor_cofactor_codes(self, project_db, receptor) -> tuple[str, ...]:
        """`cofactor_codes` of a receptor's stored structure. Read once per payload, as
        `_receptor_zinc_atoms` is."""
        from amdockvs.docking.preparation.entities import cofactor_codes

        data, kind = molecule_structure(project_db, receptor)
        if data is None:
            return ()
        key = kind, blake2b(data, digest_size=16).digest()
        cache = self.__dict__.setdefault("_cofactors_by_payload", {})
        if key not in cache:
            cache[key] = cofactor_codes(data.decode(errors="replace"), kind or "pdb")
        return cache[key]

    def check_required(
            self,
            *,
            program: str = VINA_PROGRAM.key,
            ligand_set: MoleculeSetRef | MoleculeScope | int | None = None,
            receptor_set: MoleculeSetRef | MoleculeScope | int | None = None,
    ) -> dict[str, Any]:
        self.runtime._require_active_project()
        program_spec = self.get_program_spec(program)
        ligand_set_ref = None if ligand_set is None or is_molecule_scope(ligand_set) else ensure_molecule_set_ref(
            self.runtime, ligand_set, name="docking_check_ligand_input")
        receptor_set_ref = None if receptor_set is None or is_molecule_scope(receptor_set) else ensure_molecule_set_ref(
            self.runtime, receptor_set, name="docking_check_receptor_input")
        ligand_scope = scope_payload(ligand_set) if is_molecule_scope(ligand_set) else {}
        receptor_scope = scope_payload(receptor_set) if is_molecule_scope(receptor_set) else {}
        ligand_filters = self._program_scope_filters(ligand_scope, role="ligand", program=program_spec)
        receptor_filters = self._program_scope_filters(receptor_scope, role="receptor", program=program_spec)
        project_db = self.runtime.workspace.project_db
        # Ligands are counted, never listed: "prepared?" is a subquery, so a million-ligand
        # library costs two COUNTs and a sample. Receptors stay on list_entity_rows — there
        # are tens of them and the grid check needs the hydrated binding-site payload.
        ligand_scope = dict(
            entity_kind="ligand",
            engine=program_spec.preparation_engine,
            set_id=None if ligand_set_ref is None else int(ligand_set_ref.id),
        )
        ligands_total = count_entity_rows(project_db, **ligand_scope, filters=ligand_filters)
        unprepared_filters = {**ligand_filters, "prepared_engine": False}
        asks_prepared = _scope_asks_prepared(ligand_filters, program_spec.preparation_engine)
        missing_ligands = (
            entity_ids(project_db, **ligand_scope, filters=unprepared_filters, limit=MISSING_SAMPLE_SIZE + 1)
            if program_spec.requires_ligand_preparation and not asks_prepared
            else []
        )
        ligands_missing = (
            len(missing_ligands)
            if len(missing_ligands) <= MISSING_SAMPLE_SIZE
            else count_entity_rows(project_db, **ligand_scope, filters=unprepared_filters)
        )
        receptor_rows = list_entity_rows(
            project_db,
            entity_kind="receptor",
            engine=program_spec.preparation_engine,
            set_id=None if receptor_set_ref is None else int(receptor_set_ref.id),
            filters=receptor_filters,
            fields=("id", "prepared_engine", "grid_engine"),
            order=("id",),
        )
        receptor_ids = [int(row.get("id") or 0) for row in receptor_rows if int(row.get("id") or 0) > 0]
        ready_receptor_ids = {
            int(row.get("id") or 0)
            for row in receptor_rows
            if not program_spec.requires_receptor_preparation or bool(row.get("prepared_engine"))
        }
        ready_grid_receptor_ids = {
            int(row.get("id") or 0)
            for row in receptor_rows
            if not program_spec.requires_binding_site or bool(row.get("grid_engine"))
        }
        missing_receptors_prepared = [value for value in receptor_ids if value not in ready_receptor_ids]
        missing_receptor_grids = [value for value in receptor_ids if value not in ready_grid_receptor_ids]

        ready = (
                bool(ligands_total)
                and bool(receptor_ids)
                and not missing_ligands
                and not missing_receptors_prepared
                and not missing_receptor_grids
        )
        return {
            "ready": ready,
            "operation": program_spec.operation_name("run"),
            # Samples, not full lists: these end up in an error dialog.
            "missing": {
                "ligands_prepared": missing_ligands[:MISSING_SAMPLE_SIZE],
                "receptors_prepared": missing_receptors_prepared[:MISSING_SAMPLE_SIZE],
                "receptor_binding_sites": missing_receptor_grids[:MISSING_SAMPLE_SIZE],
            },
            "required_jobs": program_spec.required_jobs(),
            "counts": {
                "ligands_total": ligands_total,
                "ligands_ready": ligands_total - ligands_missing,
                "ligands_missing": ligands_missing,
                "receptors_total": len(receptor_rows),
                "receptors_ready": len(ready_receptor_ids),
                "receptors_missing": len(missing_receptors_prepared),
                "receptor_grids_ready": len(ready_grid_receptor_ids),
                "receptor_grids_missing": len(missing_receptor_grids),
            },
        }

    def list_box_residues(self, *, receptor_id: int, engine: str = "vina",
                          binding_site_id: int | None = None) -> list[dict[str, Any]]:
        """Residues with at least one atom inside one binding-site box of the receptor.

        Candidate set for flexible-residue selection — short because the box filters it.
        Returns [] when there's no active grid or the structure file is unavailable.
        """
        grid = self.get_grid(receptor_id=int(receptor_id), engine=engine, binding_site_id=binding_site_id)
        if grid is None:
            return []
        center = tuple(float(v) for v in grid.get("center") or [])
        size = tuple(float(v) for v in grid.get("size") or [])
        if len(center) != 3 or len(size) != 3:
            return []
        receptor = StrataMoleculeStore(self.runtime.workspace.project_db).get(int(receptor_id))
        if receptor is None:
            return []
        try:
            with self._receptor_as_pdb(receptor) as readable_receptor:
                if readable_receptor is None:
                    return []
                residues = residues_in_box(
                    readable_receptor.read_text(encoding="utf-8", errors="ignore"), center, size
                )
        except (OSError, ValueError):
            return []
        return [
            {"key": r.key, "label": r.label, "chain": r.chain, "resname": r.resname, "resnum": r.resnum}
            for r in residues
        ]

    def get_flexible_residues(self, *, receptor_id: int, binding_site_id: int | None = None) -> list[str]:
        """The flexible side chains of one site: a residue is flexible because it lines *this*
        pocket, so the pick belongs to the site, not to the receptor. Defaults to its first
        active site."""
        site = self._flex_site(self.runtime.workspace.project_db, receptor_id, binding_site_id)
        return [str(k) for k in (site.flex_residues if site else [])]

    @staticmethod
    def _flex_site(project_db, receptor_id: int, binding_site_id: int | None):
        if binding_site_id:
            site = BindingSiteStore(project_db).get(int(binding_site_id))
            if site is None or int(site.molecule_id) != int(receptor_id):
                raise ValueError(f"Binding site {binding_site_id} does not belong to receptor {receptor_id}.")
            return site
        sites = active_sites(project_db, int(receptor_id))
        return sites[0] if sites else None

    def set_flexible_residues(self, *, receptor_id: int, residue_keys: list[str],
                              binding_site_id: int | None = None) -> list[str]:
        keys = [str(k) for k in residue_keys]
        project_db = self.runtime.workspace.project_db
        if StrataMoleculeStore(project_db).get(int(receptor_id)) is None:
            raise ValueError(f"No receptor with id {receptor_id}.")
        site = self._flex_site(project_db, receptor_id, binding_site_id)
        if site is None:
            raise ValueError(f"Receptor {receptor_id} has no binding site to make flexible.")
        site.flex_residues = keys
        BindingSiteStore(project_db).upsert([site.model_dump(mode="python")])
        return keys

    def check_receptors(
            self,
            *,
            program: str = VINA_PROGRAM.key,
            receptor_set: MoleculeSetRef | MoleculeScope | int | None = None,
    ) -> dict[str, Any]:
        """Count receptor preparations and grids as their rows arrive in batches."""
        self.runtime._require_active_project()
        program_spec = self.get_program_spec(program)
        receptor_set_ref = (
            None
            if receptor_set is None or is_molecule_scope(receptor_set)
            else ensure_molecule_set_ref(self.runtime, receptor_set, name="docking_check_receptor_input")
        )
        receptor_scope = scope_payload(receptor_set) if is_molecule_scope(receptor_set) else {}
        receptor_filters = self._program_scope_filters(receptor_scope, role="receptor", program=program_spec)
        receptor_rows = iter_entity_rows(
            self.runtime.workspace.project_db,
            entity_kind="receptor",
            engine=program_spec.preparation_engine,
            set_id=None if receptor_set_ref is None else int(receptor_set_ref.id),
            filters=receptor_filters,
            fields=("id", "prepared_engine", "grid_engine"),
            order=("id",),
        )
        receptor_ids, missing_prepared, missing_grid = [], [], []
        for row in receptor_rows:
            receptor_id = int(row["id"])
            receptor_ids.append(receptor_id)
            if program_spec.requires_receptor_preparation and not row["prepared_engine"]:
                missing_prepared.append(receptor_id)
            if program_spec.requires_binding_site and not row["grid_engine"]:
                missing_grid.append(receptor_id)
        total = len(receptor_ids)
        return {
            "receptor_ids": receptor_ids,
            "missing": {
                "receptors_prepared": missing_prepared,
                "receptor_binding_sites": missing_grid,
            },
            "counts": {
                "receptors_total": total,
                "receptors_ready": total - len(missing_prepared),
                "receptor_grids_ready": total - len(missing_grid),
            },
        }

    def _grid_from_receptor_source(
            self,
            receptor_source,
            *,
            engine: str,
    ) -> tuple[tuple[float, float, float], tuple[float, float, float], float] | None:
        if receptor_source is None:
            return None
        if is_molecule_scope(receptor_source):
            receptor_ids = list(islice(self.runtime.molecules.stream_ids(receptor_source), 2))
        else:
            receptor_ids = list_receptor_ids_in_set(
                self.runtime.workspace.project_db,
                receptor_set_id=int(receptor_source.id),
            )
        if len(receptor_ids) != 1:
            return None
        grid = self.get_grid(receptor_id=receptor_ids[0], engine=engine)
        if not grid:
            return None
        center = tuple(float(value) for value in (grid.get("center") or []))
        size = tuple(float(value) for value in (grid.get("size") or []))
        if len(center) != 3 or len(size) != 3:
            return None
        return center, size, float(grid.get("spacing") or 0.375)

    def _output_dir(self, output_dir: PathLike | None) -> str:
        if output_dir is not None:
            return str(Path(output_dir).expanduser().resolve())
        return str(self.runtime.get_project_resource_path("docking_results"))

    def _set_ref(self, value, *, name: str) -> MoleculeSetRef | None:
        """A stored set for anything but a scope: a scope is applied as filters, not stored."""
        if value is None or is_molecule_scope(value):
            return None
        return ensure_molecule_set_ref(self.runtime, value, name=name)

    def supports_interactive_results(self, executor_name: str) -> bool:
        """Whether the destination is a local executor supported by segmented docking."""
        executors = self.runtime.workspace.settings_manager.settings.executors
        resolved = executor_name
        if resolved != "thread" and resolved not in executors:
            resolved = self.runtime._run_on(docking_job, executor_name)
        if resolved == "thread":
            return True
        destination = executors.get(resolved)
        return bool(destination and destination.kind == "loky" and destination.hosts == ["local"])

    def run(
            self,
            *,
            program: str = VINA_PROGRAM.key,
            ligands: MoleculeSetRef | MoleculeScope | Selection[MoleculeRecord] | int | None = None,
            receptors: MoleculeSetRef | MoleculeScope | Selection[MoleculeRecord] | int | None = None,
            ligand_set: MoleculeSetRef | MoleculeScope | int | None = None,
            receptor_set: MoleculeSetRef | MoleculeScope | int | None = None,
            output_dir: PathLike | None = None,
            batch_size: int | None = None,
            exhaustiveness: int = 8,
            num_modes: int = 9,
            box_center: tuple[float, float, float] | None = None,
            box_size: tuple[float, float, float] | None = None,
            scoring_function: str = "vina",
            vina_command: str = DEFAULT_VINA_COMMAND,
            vina_cpu: int = 1,
            seed: int = 0,
            spacing: float = 0.375,
            energy_range: float = 3.0,
            min_rmsd: float = 1.0,
            run_id: str | None = None,
            protocol_metadata: dict | None = None,
            engine_config: dict[str, Any] | None = None,
            executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
            depends_on: list[str] | None = None,
            check_required: bool = True,
            skip_existing: bool = True,
            compute_interactions: bool = False,
            hit_threshold: float | None = None,
            hit_cap: int = 0,
            selected_from_receptor_id: int | None = None,
            selected_top_n: int | None = None,
            selected_max_score: float | None = None,
            replace_existing: bool = False,
            queue_top_n: int = 0,
            interactive_results: bool = False,
    ) -> str:
        """Run docking over ligands (None = every ligand) against receptors.

        ``hit_threshold``/``hit_cap`` optionally stop the run once that many hits are found.
        ``compute_interactions`` finds each pose's interactions in the chunk that docked it.
        ``interactive_results`` gives a local job its own result segments: its small writes
        wait there until they make whole shards. Each task uses the engine's fixed pairs per task.
        An off-target stage sets ``selected_from_receptor_id``/``selected_top_n``: the other
        receptors dock only that receptor's Top-N ligands, read when the job starts — so it
        `depends_on` the target's job. ``selected_max_score`` keeps only those at or below it.
        ``queue_top_n`` applies on a cluster's queue only: the poses of that many ligands come
        back (0 = all of them), the scores of every pair always do.
        """
        if selected_top_n is not None and selected_from_receptor_id is None:
            raise ValueError("selected_top_n requires selected_from_receptor_id.")
        if ligands is not None:
            if ligand_set is not None:
                raise ValueError("Pass either ligands or ligand_set, not both.")
            ligand_set = ligands
        if receptors is not None:
            if receptor_set is not None:
                raise ValueError("Pass either receptors or receptor_set, not both.")
            receptor_set = receptors
        self.runtime._require_active_project()
        if interactive_results and not self.supports_interactive_results(executor_name):
            raise ValueError("Interactive docking results require a local executor.")
        knobs = dict(
            exhaustiveness=exhaustiveness,
            num_modes=num_modes,
            scoring_function=scoring_function,
            vina_command=vina_command,
            vina_cpu=vina_cpu,
            seed=seed,
            spacing=spacing,
            energy_range=energy_range,
            min_rmsd=min_rmsd,
        )
        if selected_from_receptor_id is not None and not selected_top_n:
            raise ValueError("An off-target stage over ligand rows requires selected_top_n.")
        if hit_cap and hit_threshold is None:
            raise ValueError(
                "docking.run needs hit_threshold when hit_cap is set: the threshold is the "
                "scientific criterion, the cap is only what makes the run end."
            )
        program_spec = self.get_program_spec(program)
        resolved_engine_config = _validated_engine_config(program_spec, engine_config, **knobs)
        protocol_metadata = self.check_protocol(
            program=program_spec.key, engine_config=resolved_engine_config,
            protocol_metadata=protocol_metadata, replace_existing=replace_existing,
        )
        reset_results = replace_existing and check_protocol_conflict(
            self.runtime.workspace.project_db, program=program_spec, protocol=protocol_metadata, replace_existing=True,
        )
        if reset_results and selected_from_receptor_id is not None:
            raise ValueError("Changing docking configuration requires rerunning the reference stage before off-target docking.")
        resolved_batch_size = self.pairs_per_task(program_spec, batch_size)
        ligand_set_ref = self._set_ref(ligand_set, name="docking_ligand_input")
        receptor_set_ref = self._set_ref(receptor_set, name="docking_receptor_input")
        ligand_scope = scope_payload(ligand_set) if is_molecule_scope(ligand_set) else {}
        receptor_scope = scope_payload(receptor_set) if is_molecule_scope(receptor_set) else {}
        ligand_filters = self._program_scope_filters(ligand_scope, role="ligand", program=program_spec)
        receptor_filters = self._program_scope_filters(receptor_scope, role="receptor", program=program_spec)
        if box_center is None or box_size is None:
            resolved_grid = self._grid_from_receptor_source(
                receptor_set if is_molecule_scope(receptor_set) else receptor_set_ref,
                engine=program_spec.preparation_engine,
            )
            if resolved_grid is not None:
                box_center, box_size, knobs["spacing"] = resolved_grid
        if (box_center is None) ^ (box_size is None):
            raise ValueError("docking.run requires both box_center and box_size when either one is provided.")
        if box_center is not None and (problem := box_error(box_center, box_size)) is not None:
            raise ValueError(problem)
        # Always resolve counts: they gate readiness (when requested) AND give the true
        # chunk total so progress is computed against the real pair count instead of
        # completed/emitted-so-far (a lazy generator otherwise leaves total_chunks unknown,
        # making progress hover near 50-60% regardless of actual completion).
        requirement_check = self.check_required(
            program=program_spec.key,
            ligand_set=ligand_set if is_molecule_scope(ligand_set) else ligand_set_ref,
            receptor_set=receptor_set if is_molecule_scope(receptor_set) else receptor_set_ref,
        )
        run_counts = dict(requirement_check.get("counts") or {})
        # Unprepared ligands do not block: the feed pairs only the prepared ones, so a run over a
        # library still being prepared docks what is ready. Receptors do - they are a handful, and
        # one without a prepared file or a box docks nothing.
        blocked = (
            not run_counts.get("ligands_ready")
            or not run_counts.get("receptors_ready")
            or run_counts.get("receptors_missing")
            or run_counts.get("receptor_grids_missing")
        )
        if check_required and blocked:
            raise RuntimeError(_requirements_message(program_spec.key, requirement_check))
        # The docking feed pairs every prepared ligand with every prepared receptor
        # (receptors without a grid still emit a failed-pair chunk), batched by batch_size.
        total_pairs = int(run_counts.get("ligands_ready") or 0) * int(run_counts.get("receptors_ready") or 0)
        if check_required and total_pairs <= 0:
            # Fail early and clearly instead of submitting a job whose feed yields no pairs
            # (which would otherwise complete silently with zero results).
            raise RuntimeError(
                f"docking.run has no valid ligand-receptor pairs to dock for docking.{program_spec.key}: "
                f"counts={run_counts}. Import and prepare at least one ligand and one receptor first."
            )
        # The feed applies skip_existing after resolving the scoped cross-product. Its declared
        # total must use that same filtered count; over-declaring makes Molsuite wait forever for
        # chunks that the feed intentionally never emits.
        pending_pairs = count_pending_docking_pairs(
            project_db=self.runtime.workspace.project_db,
            engine=program_spec.docking_engine,
            preparation_engine=program_spec.preparation_engine,
            ligand_set_id=None if ligand_set_ref is None else int(ligand_set_ref.id),
            receptor_set_id=None if receptor_set_ref is None else int(receptor_set_ref.id),
            ligand_filters=ligand_filters,
            receptor_filters=receptor_filters,
            protocol_metadata=protocol_metadata,
            skip_existing=False if reset_results else skip_existing,
            requires_ligand_preparation=program_spec.requires_ligand_preparation,
            requires_receptor_preparation=program_spec.requires_receptor_preparation,
            requires_binding_site=program_spec.requires_binding_site,
            box_center=box_center,
            box_size=box_size,
            spacing=_engine_fields(resolved_engine_config, knobs)["spacing"],
        )
        # The Top-N does not exist yet when an off-target stage is submitted: declare the most it
        # can be (its ceiling against each other receptor). A declared total is a floor that the
        # engine fixes when the feed ends, so an optimistic one only makes the bar jump forward.
        declared_pairs = (
            min(int(selected_top_n or 0), int(run_counts.get("ligands_ready") or 0))
            * max(0, int(run_counts.get("receptor_grids_ready") or 0) - 1)
            if selected_from_receptor_id is not None else pending_pairs
        )
        total_chunks = -(-declared_pairs // resolved_batch_size) if declared_pairs > 0 else 0
        params = DockingJobParams(
            output_dir=self._output_dir(output_dir),
            batch_size=resolved_batch_size,
            row_batch_size=batch_size_for("ligand", self.runtime),
            ligand_set_id=None if ligand_set_ref is None else int(ligand_set_ref.id),
            receptor_set_id=None if receptor_set_ref is None else int(receptor_set_ref.id),
            ligand_filters=ligand_filters,
            receptor_filters=receptor_filters,
            engine=program_spec.docking_engine,
            preparation_engine=program_spec.preparation_engine,
            requires_ligand_preparation=program_spec.requires_ligand_preparation,
            requires_receptor_preparation=program_spec.requires_receptor_preparation,
            requires_binding_site=program_spec.requires_binding_site,
            box_center=box_center,
            box_size=box_size,
            **_engine_fields(resolved_engine_config, knobs),
            run_id=str(run_id or uuid4().hex),
            result_segment=uuid4().hex if interactive_results else "",
            protocol_metadata=dict(protocol_metadata or {}),
            engine_config=resolved_engine_config,
            skip_existing=skip_existing,
            hit_threshold=hit_threshold,
            hit_cap=max(0, int(hit_cap)),
            interactions=bool(compute_interactions),
            selected_from_receptor_id=selected_from_receptor_id,
            selected_top_n=selected_top_n,
            selected_max_score=selected_max_score,
        )
        cpu = program_spec.resource_requirements(resolved_engine_config)["cpu_required"]
        if self.runtime.is_queue(executor_name):
            return self._run_rows_on_queue(params, executor_name=executor_name, cpu=cpu, depends_on=depends_on,
                                           reset_results=reset_results, program_spec=program_spec,
                                           top_n=max(0, int(queue_top_n or 0)))
        if reset_results:
            clear_previous_docking(self.runtime.workspace.project_db, program=program_spec)
        job_id = self.runtime.submit_job(
            docking_job,
            queue_behind="docking",
            params=params.model_dump(mode="python"),
            executor_name=executor_name,
            depends_on=depends_on,
            # Each docking chunk runs one engine process that uses `vina_cpu` threads
            # internally, so reserve that many CPU tokens from the pool to avoid
            # oversubscription (pool limits concurrency to floor(cpus / vina_cpu)).
            cpu_required=cpu,
            # Declare the real chunk total so progress = processed/total (not processed/emitted).
            total_chunks=total_chunks,
            autobatch=0 if interactive_results else self.autobatch(program_spec, batch_size),
        )
        if total_chunks:
            single = int(run_counts.get("receptors_ready") or 0) == 1
            self.runtime.track_chunk_items(job_id, declared_pairs, resolved_batch_size,
                                           unit="ligands" if single else "pairs")
        return job_id

    def _run_rows_on_queue(self, params: DockingJobParams, *, executor_name: str, cpu: int, depends_on,
                           reset_results: bool, program_spec, top_n: int = 0) -> str:
        """`run` over rows on a cluster's queue: the chunks of `docking_job`, made now, as one job of
        the queue (`dock_rows_campaign`). Made now, so it waits for no job: what it docks is what is
        prepared when it is submitted. With `top_n`, only the poses of its best `top_n` ligands
        travel back (the scores of every pair come either way)."""
        self._check_queue(params, depends_on)
        project_db = self.runtime.workspace.project_db
        if reset_results:
            clear_previous_docking(project_db, program=program_spec)
        values = params.model_dump(mode="python")
        # Planned here, no bytes read: each ligand is where it is, and its container travels whole.
        config = {"project_db": project_db, "ligand_refs": True,
                  "project_resources": self.runtime.workspace.get_project_resource_map()}
        manifest = pack_rows(DockingJobSpec.build_chunks(values, config), transport_folder(project_db), cpu=cpu)
        return self.runtime.submit_campaign(
            dock_rows_campaign, params={**values, "elements": str(manifest), "top_n": int(top_n)},
            executor_name=executor_name)

    def _check_queue(self, params: DockingJobParams, depends_on=None) -> None:
        """What keeps a run over rows from a cluster's queue, raised."""
        # An off-target stage reads the reference's Top-N when the run is packed, not while it runs:
        # on a queue the pairs are made now, so the reference has to be docked already.
        if params.selected_from_receptor_id is not None and not results_repo.count_docked_pairs(
                self._project_db(), engine=params.engine,
                receptor_ids=[int(params.selected_from_receptor_id)],
                protocol_hash=params.protocol_metadata.hash or None):
            raise ValueError("An off-target stage ranks the reference's results when it is submitted to a "
                             "cluster's queue: dock the reference first, then submit the off-targets there.")
        if params.interactions:
            raise ValueError("Interactions are not computed on a cluster's queue: compute them once the "
                             "results are back.")
        if params.hit_cap:
            raise ValueError("A hit cap over ligand rows stops a run here; on a cluster's queue every pair "
                             "is docked: leave it out.")
        if self.runtime.resolve_job_dependencies(docking_job, depends_on):
            raise ValueError("A run on a cluster's queue docks what is prepared when it is submitted: "
                             "wait for the preparation (or the job it depends on) to finish.")

    def move_to_queue(self, job_id: str, executor_name: str) -> str:
        """Continue a docking run over rows on a cluster's queue: it is stopped here (waited for,
        so not from a thread that cannot wait) and what it has not docked goes there as a run of
        its own (`_run_rows_on_queue`), with its run id. The id of that new job."""
        params = DockingJobParams(**self.runtime.workspace.origin(str(job_id))["params"])
        self._check_queue(params)  # before it is stopped here
        engine_id = self.runtime._engine_ids().get(str(job_id))
        if engine_id is not None:
            self.runtime.workspace.engine.cancel(engine_id)
            self.runtime.workspace.engine.wait(engine_id)
        program_spec = self.get_program_spec(params.protocol_metadata.program or params.engine)
        cpu = program_spec.resource_requirements(params.engine_config)["cpu_required"]
        return self._run_rows_on_queue(params.model_copy(update={"skip_existing": True}), executor_name=executor_name,
                                       cpu=cpu, depends_on=None, reset_results=False, program_spec=program_spec)

    def redock(
            self,
            *,
            program: str = VINA_PROGRAM.key,
            complex_set: ComplexSetRef | int | None = None,
            complex_ids: list[int] | None = None,
            purpose: str = "redocking,reference",
            output_dir: PathLike | None = None,
            batch_size: int | None = None,  # None -> the program's pairs per task
            exhaustiveness: int = 8,
            num_modes: int = 9,
            box_center: tuple[float, float, float] | None = None,
            box_size: tuple[float, float, float] | None = None,
            scoring_function: str = "vina",
            vina_command: str = DEFAULT_VINA_COMMAND,
            vina_cpu: int = 1,
            seed: int = 0,
            spacing: float = 0.375,
            energy_range: float = 3.0,
            min_rmsd: float = 1.0,
            run_id: str | None = None,
            protocol_metadata: dict | None = None,
            engine_config: dict[str, Any] | None = None,
            executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
            depends_on: list[str] | None = None,
            check_required: bool = True,
            skip_existing: bool = True,
    ) -> str:
        self.runtime._require_active_project()
        program_spec = self.get_program_spec(program)
        knobs = dict(
            exhaustiveness=exhaustiveness,
            num_modes=num_modes,
            scoring_function=scoring_function,
            vina_command=vina_command,
            vina_cpu=vina_cpu,
            seed=seed,
            spacing=spacing,
            energy_range=energy_range,
            min_rmsd=min_rmsd,
        )
        resolved_engine_config = _validated_engine_config(program_spec, engine_config, **knobs)
        complex_set_id = None if complex_set is None else int(
            complex_set.id if isinstance(complex_set, ComplexSetRef) else complex_set)
        explicit_complex_ids = sorted({int(value) for value in (complex_ids or []) if int(value) > 0})
        purpose_text = str(purpose or "redocking").strip() or "redocking"
        if check_required:
            complex_rows = list_complex_rows(
                self.runtime.workspace.project_db,
                set_id=complex_set_id,
                purpose=purpose_text,
            )
            if explicit_complex_ids:
                allowed = set(explicit_complex_ids)
                complex_rows = [row for row in complex_rows if int(row.get("id") or 0) in allowed]
            if not complex_rows:
                raise RuntimeError("docking.redock did not resolve any complexes to process.")
            molecule_ids: list[int] = []
            for row in complex_rows:
                receptor_id = int(row.get("receptor_molecule_id") or 0)
                ligand_id = int(row.get("ligand_molecule_id") or 0)
                if receptor_id > 0:
                    molecule_ids.append(receptor_id)
                if ligand_id > 0:
                    molecule_ids.append(ligand_id)
            molecule_rows = get_molecule_rows_by_ids(
                self.runtime.workspace.project_db,
                molecule_ids,
                engine=program_spec.preparation_engine,
            )
            missing = {
                "ligands_prepared": [],
                "receptors_prepared": [],
                "receptor_binding_sites": [],
            }
            for row in complex_rows:
                receptor_id = int(row.get("receptor_molecule_id") or 0)
                ligand_id = int(row.get("ligand_molecule_id") or 0)
                receptor_row = molecule_rows.get(receptor_id) or {}
                ligand_row = molecule_rows.get(ligand_id) or {}
                if program_spec.requires_ligand_preparation and not bool(ligand_row.get("prepared_engine")):
                    missing["ligands_prepared"].append(ligand_id)
                if program_spec.requires_receptor_preparation and not bool(receptor_row.get("prepared_engine")):
                    missing["receptors_prepared"].append(receptor_id)
                if (
                    program_spec.requires_binding_site
                    and (box_center is None or box_size is None)
                    and not bool(receptor_row.get("grid_engine"))
                ):
                    missing["receptor_binding_sites"].append(receptor_id)
            missing = {
                key: sorted({int(value) for value in values if int(value) > 0})
                for key, values in missing.items()
            }
            if any(missing.values()):
                required_jobs = program_spec.required_jobs()
                raise RuntimeError(
                    f"docking.redock requirements are not satisfied for docking.{program_spec.key}. "
                    f"missing={missing}; required_jobs={required_jobs}"
                )
        pending_pairs = count_pending_redocking_pairs(
            project_db=self.runtime.workspace.project_db,
            engine=program_spec.docking_engine,
            preparation_engine=program_spec.preparation_engine,
            complex_set_id=complex_set_id,
            complex_ids=explicit_complex_ids,
            purpose=purpose_text,
            protocol_metadata=protocol_metadata,
            skip_existing=skip_existing,
            box_center=box_center,
            box_size=box_size,
            spacing=_engine_fields(resolved_engine_config, knobs)["spacing"],
        )
        batch_size = self.pairs_per_task(program_spec, batch_size)
        total_chunks = (
            -(-pending_pairs // batch_size) if pending_pairs > 0 else 0
        )
        params = RedockingJobParams(
            output_dir=self._output_dir(output_dir),
            batch_size=batch_size,
            complex_set_id=complex_set_id,
            complex_ids=explicit_complex_ids,
            purpose=purpose_text,
            engine=program_spec.docking_engine,
            preparation_engine=program_spec.preparation_engine,
            requires_binding_site=program_spec.requires_binding_site,
            box_center=box_center,
            box_size=box_size,
            **_engine_fields(resolved_engine_config, knobs),
            run_id=str(run_id or uuid4().hex),
            protocol_metadata=dict(protocol_metadata or {}),
            engine_config=resolved_engine_config,
            skip_existing=skip_existing,
        )
        job_id = self.runtime.submit_job(
            redocking_job,
            queue_behind="docking",
            params=params.model_dump(mode="python"),
            executor_name=executor_name,
            depends_on=depends_on,
            cpu_required=program_spec.resource_requirements(resolved_engine_config)["cpu_required"],
            total_chunks=total_chunks,
            autobatch=self.autobatch(program_spec, batch_size),
        )
        if total_chunks:
            self.runtime.track_chunk_items(job_id, pending_pairs, batch_size, unit="complexes")
        return job_id

    def list_results(self, *, limit: int = 5000, offset: int = 0):
        return results_repo.list_results(self._project_db(), limit=limit, offset=offset)

    def result_stats(self):
        return results_repo.get_docking_results_stats(self._project_db())

    def has_results(self) -> bool:
        """Whether the project has docking results or completed screening fragments."""
        return results_repo.has_docking_results(self._project_db())

    def top_hits(self, *, limit: int = 25, receptor_id: int | None = None, only_completed: bool = True):
        return results_repo.list_top_hits(
            self._project_db(),
            limit=limit,
            receptor_id=receptor_id,
            only_completed=only_completed,
        )

    def ligand_summaries(
            self,
            *,
            limit: int = 200,
            offset: int = 0,
            receptor_id: int | None = None,
            only_completed: bool = False,
            score_lte: float | None = None,
            metric_key: str | None = None,
            metric_lte: float | None = None,
            metric_gte: float | None = None,
            metric_filters: list[tuple[str, str, float]] | None = None,
            protocol_hash: str | None = None,
            exclude_run_kind: str | None = "redocking",
    ):
        """(best pose, pose count) per ligand, one page at a time."""
        return results_repo.list_ligand_result_summaries(
            self._project_db(),
            limit=limit,
            offset=offset,
            receptor_id=receptor_id,
            only_completed=only_completed,
            score_lte=score_lte,
            metric_key=metric_key,
            metric_lte=metric_lte,
            metric_gte=metric_gte,
            metric_filters=metric_filters,
            protocol_hash=protocol_hash,
            exclude_run_kind=exclude_run_kind,
        )

    def filtered_hits(
            self,
            *,
            limit: int = 5000,
            receptor_id: int | None = None,
            ligand_id: int | None = None,
            only_completed: bool = False,
            score_lte: float | None = None,
            metric_key: str | None = None,
            metric_lte: float | None = None,
            metric_gte: float | None = None,
            metric_filters: list[tuple[str, str, float]] | None = None,
            run_kind: str | None = None,
            protocol_hash: str | None = None,
            exclude_run_kind: str | None = None,
            offset: int = 0,
    ):
        return results_repo.list_top_hits(
            self._project_db(),
            limit=limit,
            receptor_id=receptor_id,
            ligand_id=ligand_id,
            only_completed=only_completed,
            score_lte=score_lte,
            metric_key=metric_key,
            metric_lte=metric_lte,
            metric_gte=metric_gte,
            metric_filters=metric_filters,
            run_kind=run_kind,
            protocol_hash=protocol_hash,
            exclude_run_kind=exclude_run_kind,
            offset=offset,
        )

    def hit(self, *, result_id: int):
        return results_repo.get_hit(self._project_db(), result_id=int(result_id))

    def result_protocols(self, *, receptor_id: int | None = None, exclude_run_kind: str | None = "redocking"):
        return results_repo.list_result_protocols(
            self._project_db(),
            receptor_id=receptor_id,
            exclude_run_kind=exclude_run_kind,
        )

    def select_top_ligands(
        self,
        *,
        receptor_id: int,
        top_n: int,
        engine: str = "",
        protocol_hash: str = "",
        max_score: float | None = None,
        name: str = "",
    ):
        """The receptor's `top_n` best-scored ligands, saved as a molecule set.

        Ranked over the results already written, so a run that was interrupted — or one whose
        scores came back from a host before its poses did — is recovered the same way. The set
        is what an off-target run docks next, and the list of poses worth bringing back instead
        of every result. An empty `engine` ranks over every program of `protocol_hash`.
        """
        ids = strata_ids(self._project_db(), top_ligands_spec(
            receptor_id=int(receptor_id),
            engine=str(engine or ""),
            top_n=int(top_n),
            protocol_hash=protocol_hash or None,
            max_score=max_score,
        ), key="ligand_molecule_id")
        if not ids:
            raise ValueError("That receptor has no scored results to rank.")
        return self.runtime.molecules.create_set(
            ids, name=name or f"top{len(ids)}_receptor{int(receptor_id)}", kind="snapshot")

    def compute_interactions(
            self,
            *,
            result_ids: list[int] | None = None,
            run_id: str = "",
            receptor_id: int | None = None,
            score_lte: float | None = None,
            pose_rank: int | None = 1,
            method: str = "auto",
            chunk_size: int = 128,
            replace_existing: bool = True,
            executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
            depends_on: list[str] | None = None,
    ) -> str:
        self.runtime._require_active_project()
        params = InteractionJobParams(
            result_ids=[int(value) for value in (result_ids or []) if int(value) > 0],
            run_id=str(run_id or ""),
            receptor_id=receptor_id,
            score_lte=score_lte,
            pose_rank=pose_rank,
            method=str(method or "geometry"),
            chunk_size=max(1, int(chunk_size)),
            replace_existing=bool(replace_existing),
        )
        return self.runtime.submit_job(
            interactions_job,
            params=params.model_dump(mode="python"),
            executor_name=executor_name,
            depends_on=depends_on,
        )

    def compute_diagrams(
            self,
            *,
            result_ids: list[int] | None = None,
            run_id: str = "",
            receptor_id: int | None = None,
            score_lte: float | None = None,
            pose_rank: int | None = 1,
            fmt: str = "png",
            chunk_size: int = 64,
            replace_existing: bool = False,
            executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
            depends_on: list[str] | None = None,
    ) -> str:
        """Render 2D interaction diagrams for docking poses as a standalone job.

        Files land next to each pose (see ``diagram.diagram_path_for``); nothing
        is written to the DB, so re-run with ``replace_existing=True`` to refresh.
        """
        self.runtime._require_active_project()
        params = DiagramJobParams(
            result_ids=[int(value) for value in (result_ids or []) if int(value) > 0],
            run_id=str(run_id or ""),
            receptor_id=receptor_id,
            score_lte=score_lte,
            pose_rank=pose_rank,
            fmt=str(fmt or "png"),
            chunk_size=max(1, int(chunk_size)),
            replace_existing=bool(replace_existing),
        )
        return self.runtime.submit_job(
            diagram_job,
            params=params.model_dump(mode="python"),
            executor_name=executor_name,
            depends_on=depends_on,
        )

    def rescore_results(
            self,
            *,
            function: str = "vinardo",
            result_ids: list[int] | None = None,
            run_id: str = "",
            receptor_id: int | None = None,
            score_lte: float | None = None,
            pose_rank: int | None = None,
            chunk_size: int = 32,
            executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
            depends_on: list[str] | None = None,
    ) -> str:
        """Rescore poses the project already has with another scoring function.

        The rows the job writes are a protocol of their own — the docking program plus
        `function` — so the docking results stay where they are and both can be compared.
        Rescoring applied *with* a docking is not this: it is `rescoring` in the protocol of
        the docking job, and then only the rescored value is recorded.
        """
        self.runtime._require_active_project()
        params = RescoreJobParams(
            function=str(function or "vinardo"),
            result_ids=[int(value) for value in (result_ids or []) if int(value) > 0],
            run_id=str(run_id or ""),
            receptor_id=receptor_id,
            score_lte=score_lte,
            pose_rank=pose_rank,
            chunk_size=max(1, int(chunk_size)),
        )
        return self.runtime.submit_job(
            rescore_job,
            params=params.model_dump(mode="python"),
            executor_name=executor_name,
            depends_on=depends_on,
        )

    def diagram_path(self, *, pose_path: str, pose_rank: int = 1, fmt: str = "png") -> str:
        """Convention path for a pose's diagram (may not exist yet)."""
        from amdockvs.docking.results.diagram import diagram_path_for

        suffix = ".svg" if str(fmt).lower() == "svg" else ".png"
        return str(diagram_path_for(pose_path, pose_rank, suffix=suffix))

    def list_interactions(self, *, result_id: int):
        return results_repo.list_interactions(self._project_db(), result_id=int(result_id))

    def interaction_stats(self, *, result_ids: list[int] | None = None):
        return results_repo.interaction_stats(self._project_db(), result_ids=result_ids)

    def count_results(self) -> int:
        return results_repo.count_docking_results(self._project_db())

    def count_docked_pairs(
            self,
            *,
            engine: str = "",
            receptor_ids: list[int] | None = None,
            protocol_hash: str | None = None,
            run_kind: str | None = "screening",
            program: str | None = None,
            ligand_scope: MoleculeScope | Selection[MoleculeRecord] | None = None,
    ) -> int:
        """`program` counts only the pairs docked against what its run would dock now: each
        receptor's current preparation and stored grid (skip_existing docks the others again).

        The spacing is the stored grid's, which is what the run docks with as well: a defined
        site always carries one, so the fallback here is only reached where there is no grid —
        and then there is nothing docked to count, every program requiring a site."""
        input_keys = None
        spec = self.get_program_spec(program) if program else None
        if program and receptor_ids is not None:
            rows = get_molecule_rows_by_ids(self._project_db(), list(receptor_ids), engine=spec.preparation_engine)
            # Every site of every receptor, merged back per receptor: this counts distinct
            # (receptor, ligand) pairs, so a ligand docked into two sites is one docked pair.
            per_target = screening_input_keys(
                [target for row in rows.values() for target in site_targets(row)],
                box_center=None, box_size=None, spacing=0.375,
                preparation_engine=spec.preparation_engine,
                requires_binding_site=spec.requires_binding_site)
            input_keys = {}
            for (receptor_id, _site_id), keys in per_target.items():
                input_keys.setdefault(receptor_id, []).extend(keys)
        ligand_query = None
        if ligand_scope is not None:
            scope = scope_payload(ligand_scope)
            filters = dict(scope["filters"])
            if spec and spec.requires_ligand_preparation:
                filters["prepared"] = True
            ligand_query = molecule_scope_spec(
                entity_kind="ligand", engine=spec.preparation_engine if spec else "ad4",
                set_id=scope["source_set_id"], filters=filters, limit=scope["limit"])
        return results_repo.count_docked_pairs(
            self._project_db(),
            engine=engine,
            receptor_ids=receptor_ids,
            protocol_hash=protocol_hash,
            run_kind=run_kind,
            input_keys=input_keys,
            ligand_query=ligand_query,
        )

    def receptor_summaries(self):
        return results_repo.list_receptor_result_summaries(self._project_db())

    def pivot_availability(self) -> dict[str, bool]:
        return results_repo.pivot_availability(self._project_db())

    def offtarget_rows(
            self,
            *,
            receptor_ids: list[int] | None = None,
            ligand_ids: list[int] | None = None,
            protocol_hash: str | None = None,
            limit: int = 50000,
    ):
        return results_repo.list_offtarget_rows(
            self._project_db(),
            receptor_ids=receptor_ids, ligand_ids=ligand_ids, protocol_hash=protocol_hash, limit=limit
        )

    def max_pose_rank(self, *, receptor_ids: list[int]) -> int:
        return results_repo.max_pose_rank(self._project_db(), receptor_ids=receptor_ids)


__all__ = ["DockingAPI"]


def count_pending_receptor_units(workspace, params) -> int:
    return count_receptor_units(workspace.project_db, params)


def ligand_preparation_plan(workspace, engine, set_id, filters, batch_size, built) -> tuple[int, int, int]:
    """``(ligands to prepare, ligands per task, tasks)`` of a preparation job. ``built``: the flags
    (`has_3d`, `has_hs`) of what the job makes for the ligands that lack it. Only when none lacks
    anything is a task as big as a shard of their stores: building takes many times longer."""
    project_db = workspace.project_db
    spec = molecule_scope_spec(entity_kind="ligand", engine=engine, set_id=set_id, filters=filters, order=())
    try:
        found = scope_ids.spec_ids(project_db, spec)
        ids = found.ids()[:spec.limit]
    except scope_ids.Unsupported:
        ids = np.array(entity_ids(project_db, entity_kind="ligand", engine=engine, set_id=set_id, filters=filters),
                       dtype=np.int64)
        found = IdSet.from_ids(ids)
    if not batch_size:
        try:
            whole = all(not found - scope_ids.flag_ids(project_db, flag, True) for flag in built)
        except scope_ids.Unsupported:
            whole = False
        batch_size = auto_chunk_size(len(ids), cap=BYTES_SPAN if whole else LIGAND_CHUNK_CAP)
    return len(ids), int(batch_size), max(1, count_by_range(ids, int(batch_size)))


def preparation_counts(workspace, total, ready, failed) -> dict[str, int]:
    """`preparation_summary`'s counts in one `runtime.read`: `ready` and `failed` are (states spec,
    scope spec) pairs; a side with no state row of its kind anywhere needs no join with the scope
    (the common case before the first preparation)."""
    from amdockvs.molecules.api import count_spec

    project = workspace.project_db
    role_field = "is_receptor" if "receptor_molecule_id" in ready[0].fields else "is_ligand"
    if total.filters.get(role_field) is True:
        try:
            scoped = scope_ids.spec_ids(project, total)
        except scope_ids.Unsupported:
            pass
        else:
            if not scoped:
                return {"total": 0, "ready": 0, "failed": 0}
            return {"total": len(scoped), "ready": len(scoped & scope_ids.relation_ids(project, ready[0])),
                    "failed": len(scoped & scope_ids.relation_ids(project, failed[0]))}

    def in_scope(states, spec) -> int:
        return count_spec(workspace, spec) if scope_ids.relation_ids(workspace.project_db, states) else 0

    n = count_spec(workspace, total)
    return {"total": n, "ready": in_scope(*ready) if n else 0, "failed": in_scope(*failed) if n else 0}


def all_select_some(workspace, specs) -> bool:
    """Whether every relation spec selects at least one molecule (a `runtime.read`)."""
    return all(scope_ids.relation_ids(workspace.project_db, spec) for spec in specs)
