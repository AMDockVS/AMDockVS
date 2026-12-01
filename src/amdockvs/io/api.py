from __future__ import annotations

from dataclasses import dataclass
from heapq import nlargest
from pathlib import Path
from typing import Any, Iterable, Mapping
from uuid import uuid4

from amdockvs.io.jobs import (
    MAX_SHARD_RECORDS,
    estimate_import_chunks,
    SHARD_IMPORT_SPAN_RECORDS,
    SHARD_MAX_BYTES,
    shard_ligands_job,
    load_molecules_file_job,
    load_ligands_file_job,
    load_ligands_multithreaded_sdf_job,
    load_receptors_file_job,
)
from amdockvs.core.normalize import PathLike, group_files, normalize_files, resolved_path
from amdockvs.core.configuration import app_config
from amdockvs.core.constants import RESOURCE_IMPORT_STATS, RESOURCE_SHARDS
from amdockvs.io.parsers import count_import_records
from amdockvs.io.loaders import source_version
from amdockvs.io.shards import _ID_LIMIT, SHARD_RECORDS, _over_the_bits, fan_out
from amdockvs.core.vocab import ImportKind, MoleculeType
from amdockvs.io.batches import register_batches, stamp_job
from amdockvs.io.formats import normalized_suffix
from amdockvs.io.payloads import validate_prefilter
from amdockvs.models.docking import box_error

_RECEPTOR_WINDOW = 96
_RECEPTOR_WINDOW_SOURCE_BYTES = 192 << 20


def import_max_inflight(runtime=None) -> int | None:
    """Chunks in flight per import job: `imports.max_inflight` when set, else None: ms_flow's
    default window (two chunks per worker on a small executor, toward one on a big one)."""
    configured = app_config(runtime).imports.max_inflight
    return None if configured is None else int(configured)


def _checked_prefilter(prefilter: Mapping[str, Any] | None) -> dict[str, Any] | None:
    """Refuse a policy the job would reject (or worse, apply and filter everything away) before
    any job is queued."""
    if not prefilter:
        return None
    validate_prefilter(prefilter)
    return dict(prefilter)


def _local_id_capacities(files: list[Path], prefilter) -> dict[str, int]:
    """A record id is its ordinal times F (`io.shards.fan_out`) and fits 32 bits: a source with
    more records cannot be imported as one batch. The count is the cheap estimate; the worker
    checks the exact ordinals too."""
    from amdockvs.io.payloads import ImportPrefilterPolicy

    width = fan_out(ImportPrefilterPolicy.model_validate(prefilter) if prefilter else None)
    capacities = {}
    for file_path in files:
        try:
            records = count_import_records(file_path, approx=True)
        except Exception:  # noqa: BLE001 - the worker checks the exact ordinals
            continue
        if records * width > _ID_LIMIT:
            raise ValueError(_over_the_bits(file_path, records, width))
        capacities[str(file_path)] = records * width
    return capacities


def _total_import_chunks(files: list[Path], *, batch_size: int, ramp: bool = True) -> int:
    """Declared chunk count for progress. Each chunk closes on whichever cap hits first — ~4MB of
    raw bytes OR ``batch_size`` records (loaders.stream_import_payload_batches) — so the record
    estimate alone is a floor: byte splits only add chunks. It must stay a floor, because the
    executor only completes a job once processed >= max(declared, emitted): declaring chunks the
    feed never emits leaves the job running forever. Undershooting just makes the % finish early.
    """
    total = 0
    for file_path in files:
        try:
            total += estimate_import_chunks(file_path, batch_size=batch_size, ramp=ramp)
        except Exception:  # noqa: BLE001 — best-effort hint; 1 chunk is always safe to declare
            total += 1
    return max(1, total)


@dataclass
class LoaderAPI:
    runtime: Any

    def _submit_job(
        self,
        job_def,
        *,
        params: dict[str, Any],
        executor_name: str,
        depends_on: list[str] | None = None,
        **kwargs,
    ) -> str:
        self.runtime._require_active_project()
        kwargs.setdefault("max_inflight_tasks", import_max_inflight(self.runtime))
        job_id = job_def.submit_with_options(
            self.runtime,
            params=params,
            executor_name=executor_name,
            depends_on=depends_on,
            grow_window=False,  # retain the chosen limit on whole records in flight
            **kwargs,
        )
        if params.get("import_batch_ids"):
            stamp_job(self.runtime.workspace.project_db, params["import_batch_ids"].values(), job_id)
        return job_id

    def duplicate_imports(self, files) -> list[str]:
        """The files (resolved paths) imported completely into this project before."""
        from amdockvs.io.batches import duplicate_imports

        self.runtime._require_active_project()
        return duplicate_imports(self.runtime.workspace.project_db, files)

    def _batches(self, files, *, force: bool, kind: str = ImportKind.ROWS, labels=None, **extra) -> dict:
        """One import batch per file, registered before the job exists (the job carries the ids).
        Raises `DuplicateImportError` for a file imported completely before, unless `force`."""
        return {"import_batch_ids": register_batches(
            self.runtime.workspace.project_db, files, kind=kind, labels=labels, extra=extra, force=force,
        )}

    def _temporary(self, files, temporary_files) -> dict[str, list[str]]:
        """The inputs this job deletes once completed: ``temporary_files`` (all temporary inputs
        when None) — only ever files under the project's temporary downloads. Absent when none."""
        from amdockvs.io.downloads import is_temporary, temporary_in

        candidates = [path for path in (files if temporary_files is None else temporary_files) if is_temporary(path)]
        found = temporary_in(candidates, self.runtime.get_project_paths()["project_root"]) if candidates else []
        return {"temporary_files": found} if found else {}

    def _catalog_import_params(self, files, *, role, context, kind, prefilter, force,
                               temporary_files=None, source_labels=None, **options):
        return {
            "file_paths": [str(path) for path in files],
            **self._temporary(files, temporary_files),
            "storage_resource": RESOURCE_IMPORT_STATS,
            "primary_role": role,
            "primary_context": context,
            "molecule_kind": kind,
            **self._batches(files, force=force, labels=source_labels, role=role, context=context),
            **({"prefilter": prefilter} if prefilter is not None else {}),
            **options,
        }

    def download(self, source, ids: Iterable[str], *, keep: bool = True, progress=None, cancel=None):
        """Fetch ``ids`` from a download ``source`` (a key of ``amdockvs.io.downloads.SOURCES``).
        ``keep=False`` puts them in the project's temporary downloads: the import that reads them
        deletes them once it has completed. Returns an ``Outcome`` (files, failures)."""
        from amdockvs.io import downloads

        source = downloads.SOURCES[source] if isinstance(source, str) else source
        folder = None if keep else downloads.temporary_folder(self.runtime.get_project_paths()["project_root"], source)
        return downloads.download(source, list(ids), folder=folder, progress=progress, cancel=cancel)

    def load_molecules(
        self,
        files: Iterable[PathLike],
        *,
        batch_size: int = 1000,
        executor_name: str = "compute",
        max_job_cpus: int | None = None,
        depends_on: list[str] | None = None,
        primary_role: str = "",
        primary_context: str = "general",
        molecule_kind: str = "unknown",
        prefilter: Mapping[str, Any] | None = None,
        temporary_files: Iterable[PathLike] | None = None,
        force: bool = False,
    ) -> list[str]:
        normalized_files = normalize_files(files, label="molecule files")
        if not normalized_files:
            return []
        effective_prefilter = _checked_prefilter(prefilter)
        # One job streams all files (like receptors): N files no longer means N jobs.
        params = self._catalog_import_params(
            normalized_files, role=str(primary_role or ""), context=str(primary_context or "general"),
            kind=str(molecule_kind or "unknown"), prefilter=effective_prefilter, force=force,
            temporary_files=temporary_files, batch_size=max(1, int(batch_size)),
        )
        return [
            self._submit_job(
                load_molecules_file_job,
                params=params,
                executor_name=executor_name,
                max_job_cpu=None if max_job_cpus is None else max(1, int(max_job_cpus)),
                depends_on=depends_on,
                total_chunks=_total_import_chunks(normalized_files, batch_size=max(1, int(batch_size))),
            )
        ]

    def load_ligands(
        self,
        files: Iterable[PathLike],
        *,
        batch_size: int = 1000,
        executor_name: str = "compute",
        max_job_cpus: int | None = None,
        depends_on: list[str] | None = None,
        primary_context: str = "general",
        molecule_kind: str = "small_molecule",
        prefilter: Mapping[str, Any] | None = None,
        source_labels: Mapping[str, str] | None = None,
        temporary_files: Iterable[PathLike] | None = None,
        force: bool = False,
        as_shards: bool = True,
    ) -> list[str]:
        """Import ligand structures into Strata. General small molecules use shards by default."""
        context = str(primary_context or "general").strip().lower()
        if as_shards and str(molecule_kind).strip().lower() == MoleculeType.SMALL_MOLECULE and context == "general":
            return self.shard_ligands(
                files, executor_name=executor_name, max_job_cpus=max_job_cpus, depends_on=depends_on,
                molecule_kind=MoleculeType.SMALL_MOLECULE, prefilter=prefilter, source_labels=source_labels,
                temporary_files=temporary_files, force=force,
            )
        normalized_files = normalize_files(files, label="ligand files")
        if not normalized_files:
            return []
        effective_prefilter = _checked_prefilter(prefilter)
        # One job streams all files (like receptors): N files no longer means N jobs.
        params = self._catalog_import_params(
            normalized_files, role="ligand", context=context, kind=str(molecule_kind or "small_molecule"),
            prefilter=effective_prefilter, force=force, temporary_files=temporary_files,
            source_labels=source_labels, batch_size=max(1, int(batch_size)),
        )
        return [
            self._submit_job(
                load_ligands_file_job,
                params=params,
                executor_name=executor_name,
                max_job_cpu=None if max_job_cpus is None else max(1, int(max_job_cpus)),
                depends_on=depends_on,
                total_chunks=_total_import_chunks(normalized_files, batch_size=max(1, int(batch_size))),
            )
        ]

    def shard_ligands(
        self,
        files: Iterable[PathLike],
        *,
        shard_size: int | None = None,
        span_size: int | None = None,
        executor_name: str = "compute",
        max_job_cpus: int | None = None,
        depends_on: list[str] | None = None,
        molecule_kind: str = "small_molecule",
        prefilter: Mapping[str, Any] | None = None,
        source_labels: Mapping[str, str] | None = None,
        temporary_files: Iterable[PathLike] | None = None,
        force: bool = False,
        strata: bool | None = None,
    ) -> list[str]:
        """Append a screening library. ``span_size`` bounds input records per task independently of shard size."""
        from ms_flow.core.data.catalog import MAX_SHARDS

        normalized_files = normalize_files(files, label="ligand files")
        if not normalized_files:
            return []
        records = SHARD_RECORDS if shard_size is None else int(shard_size)
        records = max(1, min(records, MAX_SHARD_RECORDS))
        span_records = SHARD_IMPORT_SPAN_RECORDS if span_size is None else int(span_size)
        span_limit = min(MAX_SHARD_RECORDS, records * MAX_SHARDS)
        if not 1 <= span_records <= span_limit:
            raise ValueError(f"span_size must be between 1 and {span_limit} for a shard_size of {records}")
        versions = {str(path): source_version(path) for path in normalized_files} if strata is not False else None
        params: dict[str, Any] = {
            "file_paths": [str(file_path) for file_path in normalized_files],
            **self._temporary(normalized_files, temporary_files),
            "batch_size": records,
            "molecule_kind": str(molecule_kind or "small_molecule"),
            **self._batches(normalized_files, force=force, labels=source_labels, kind=ImportKind.SHARDS,
                            role="ligand", context="general"),
            "generation_id": self._import_generation_id(),  # opened after the batches: one duplicate opens none
        }
        if prefilter := _checked_prefilter(prefilter):
            params["prefilter"] = prefilter
        capacities = _local_id_capacities(normalized_files, prefilter)
        if strata is not False:
            params.update(source_versions=versions, span_records=span_records, span_bytes=SHARD_MAX_BYTES)
            params["strata_capacities"] = {
                batch_id: capacities.get(path, 0)
                for path, batch_id in (params.get("import_batch_ids") or {}).items()
            }
        elif span_size is not None:
            params.update(span_records=span_records, span_bytes=SHARD_MAX_BYTES)
        params["run"] = uuid4().hex[:12]  # a resume of this job finds the parts it committed
        return [
            self._submit_job(
                shard_ligands_job,
                params=params,
                executor_name=executor_name,
                max_job_cpu=None if max_job_cpus is None else max(1, int(max_job_cpus)),
                depends_on=depends_on,
                # ramp=False, like the feed: an over-declared total never completes.
                total_chunks=_total_import_chunks(normalized_files, batch_size=span_records,
                                                  ramp=False),
            )
        ]

    # --- Repacking the library (M12b) ------------------------------------------------------

    def repack_offer(self) -> str | None:
        """None when the library can be repacked into fuller shards now; else why not (a later
        step works on its generation, or there is none)."""
        from ms_flow.core.data import repack

        self.runtime._require_active_project()
        return repack.offer(self.runtime.workspace.project_db)

    def repack_status(self) -> dict[str, Any]:
        """How much of the library its cuts leave out (`left_out`, 0..1) and why it cannot be
        repacked now (`reason`, None when it can)."""
        from ms_flow.core.data import catalog

        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        whole = catalog.record_count(db, whole=True) or 0
        left = 1.0 - (catalog.record_count(db) or 0) / whole if whole else 0.0
        return {"left_out": max(0.0, left), "reason": self.repack_offer()}

    def repack_library(self, *, executor_name: str = "compute", records: int | None = None) -> str:
        """Repack the library into fuller shards of a new generation (what the cuts leave, every
        ligand id kept); the job id. The previous generation is kept: going back to it, then
        undoing a cut, brings its ligands back."""
        from ms_flow.core.data import repack

        from amdockvs.io.repack import RepackLibraryParams, repack_library_job

        self.runtime._require_active_project()
        project_db = self.runtime.workspace.project_db
        folder = Path(self.runtime.get_project_resource_path(RESOURCE_SHARDS))
        generation_id = repack.start(project_db, folder / f"repack_{uuid4().hex[:8]}")
        params = RepackLibraryParams(generation_id=generation_id, records=int(records or SHARD_RECORDS))
        return self._submit_job(repack_library_job, params=params.model_dump(mode="python"),
                                executor_name=executor_name)

    def library_generations(self) -> list[dict[str, Any]]:
        """The library's generations, newest first: id, step, active, kept, and its shards and
        ligands (the whole files, before any cut)."""
        from sqlmodel import select

        from ms_flow.core.data import catalog
        from ms_flow.core.database.project_models import ShardGeneration

        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        with db.get_session() as session:
            rows = session.exec(select(ShardGeneration).order_by(ShardGeneration.id.desc())).all()
        return [{"id": int(row.id), "step": row.step, "active": bool(row.is_active), "kept": bool(row.kept),
                 "created_at": row.created_at,
                 "shards": catalog.count(db, catalog.shard_spec(generation_id=int(row.id)), whole=True),
                 "records": catalog.record_count(db, catalog.shard_spec(generation_id=int(row.id)), whole=True)}
                for row in rows]

    def go_back_generation(self, generation_id: int) -> None:
        """Make a kept generation the library again; the one left stays kept. Deletes nothing."""
        from ms_flow.core.data import repack

        self.runtime._require_active_project()
        repack.go_back(self.runtime.workspace.project_db, int(generation_id))

    def delete_generation(self, generation_id: int) -> None:
        """Delete a generation that is not the library, with its files. Undoing a cut made before
        it was repacked needs it: that goes with it."""
        from ms_flow.core.data import repack

        self.runtime._require_active_project()
        repack.delete(self.runtime.workspace.project_db, int(generation_id))

    def _import_generation_id(self) -> int:
        """The generation an import writes into: the active one, or the first one.

        An import adds shards; it does not rewrite the ones already there. So a second import
        joins the library instead of replacing it, and only the very first one has a
        generation to open.
        """
        from ms_flow.core.data.catalog import activate_generation, active_generation_id, create_generation

        project_db = self.runtime.workspace.project_db
        generation_id = active_generation_id(project_db)
        if generation_id is None:
            generation_id = create_generation(
                project_db,
                step="import",
                folder=self.runtime.get_project_resource_path(RESOURCE_SHARDS),
            )
            activate_generation(project_db, generation_id)
        return generation_id

    def load_receptors(
        self,
        files: Iterable[PathLike],
        *,
        batch_size: int = 1000,
        executor_name: str = "compute",
        max_job_cpus: int | None = None,
        depends_on: list[str] | None = None,
        primary_context: str = "general",
        molecule_kind: str = "protein",
        prefilter: Mapping[str, Any] | None = None,
        binding_site_box_size: float | None = None,
        remove_non_structural_waters: bool = True,
        create_binding_sites: bool = True,
        grid_box_metals: Iterable[str] | None = None,
        remove_cofactors: bool = False,
        remove_altloc: bool = True,
        use_biological_assembly: bool = False,
        import_mode: str = "receptor",
        per_file: Mapping[str, Mapping[str, Any]] | None = None,
        scans: Mapping[str, Mapping[str, Any]] | None = None,
        build_specs: bool = True,
        extra_data_patch_by_file: Mapping[str, Mapping[str, Any]] | None = None,
        binding_site_specs_by_file: Mapping[str, list[Mapping[str, Any]]] | None = None,
        source_labels: Mapping[str, str] | None = None,
        temporary_files: Iterable[PathLike] | None = None,
        force: bool = False,
    ) -> list[str]:
        normalized_files = normalize_files(files, label="receptor files")
        if not normalized_files:
            return []
        if binding_site_box_size is not None:
            size = (binding_site_box_size,) * 3
            if (problem := box_error((0.0, 0.0, 0.0), size)) is not None:
                raise ValueError(f"binding_site_box_size={binding_site_box_size!r}: {problem}")
        effective_prefilter = _checked_prefilter(prefilter)
        # This method owns the raw-intent -> import-maps assembly, so a headless caller gets the
        # same result as the UI (which just forwards its selections). Pre-assembled maps still win.
        if extra_data_patch_by_file is None and binding_site_specs_by_file is None:
            from amdockvs.core.configuration import app_config
            from amdockvs.io.receptor_preview import ReceptorImportOptions, build_receptor_import_maps

            box = (
                float(binding_site_box_size)
                if binding_site_box_size is not None
                else float(app_config(self.runtime).docking.box_size)
            )
            base_options = ReceptorImportOptions(
                use_biological_assembly=bool(use_biological_assembly),
                remove_non_structural_waters=bool(remove_non_structural_waters),
                create_binding_sites_from_components=bool(create_binding_sites),
                remove_cofactors=bool(remove_cofactors),
                remove_altloc=bool(remove_altloc),
                import_mode=str(import_mode or "receptor"),
                binding_site_box_size=box,
                grid_box_metals=tuple(
                    grid_box_metals if grid_box_metals is not None else app_config(self.runtime).imports.grid_box_metals
                ),
            )
            extra_data_patch_by_file, binding_site_specs_by_file = build_receptor_import_maps(
                [str(path) for path in normalized_files],
                base_options=base_options,
                per_file={str(k): dict(v) for k, v in dict(per_file or {}).items()},
                scans={str(k): dict(v) for k, v in dict(scans or {}).items()},
                build_specs=bool(build_specs),
            )
        extra_data_patch_map = {
            resolved_path(path): dict(value or {})
            for path, value in dict(extra_data_patch_by_file or {}).items()
        }
        binding_site_specs_map = {
            resolved_path(path): [dict(item) for item in list(value or [])]
            for path, value in dict(binding_site_specs_by_file or {}).items()
        }
        # The import job persists these sites as they are, so this is the last point a bad box
        # can be refused with the caller still listening. Checked on the finished map, because
        # the size reaches it three ways: the argument above, a per-file override, or maps a
        # caller assembled itself.
        for path, specs in binding_site_specs_map.items():
            for spec in specs:
                if (problem := box_error(spec.get("center") or (), spec.get("size") or ())) is not None:
                    label = spec.get("name") or "binding site"
                    raise ValueError(f"{Path(path).name}, {label}: {problem}")
        params = self._catalog_import_params(
            normalized_files, role="receptor", context=str(primary_context or "general"),
            kind=str(molecule_kind or "protein"), prefilter=effective_prefilter, force=force,
            temporary_files=temporary_files, source_labels=source_labels, batch_size=max(1, int(batch_size)),
            extra_data_patch_by_file=extra_data_patch_map, binding_site_specs_by_file=binding_site_specs_map,
        )
        # The receptor feed emits one chunk per structure file, including invalid PDBs.
        # SDF and FASTA can emit zero or several. Leave their total to the feed.
        total = len(normalized_files) if all(normalized_suffix(p) not in {".sdf", ".fasta"}
                                             for p in normalized_files) else None
        window = import_max_inflight(self.runtime)
        if window is None and total is not None and total >= _RECEPTOR_WINDOW:
            # Give the delivery thread room to batch durable appends even with a full worker pool.
            # Keep the default for sets with large structures and honor an explicit setting.
            largest = nlargest(_RECEPTOR_WINDOW, (path.stat().st_size for path in normalized_files))
            if sum(largest) <= _RECEPTOR_WINDOW_SOURCE_BYTES:
                window = _RECEPTOR_WINDOW
        return [
            self._submit_job(
                load_receptors_file_job,
                params=params,
                executor_name=executor_name,
                max_job_cpu=None if max_job_cpus is None else max(1, int(max_job_cpus)),
                depends_on=depends_on,
                total_chunks=total,
                max_inflight_tasks=window,
            )
        ]

    def load_ligands_multithreaded_sdf(
        self,
        files: Iterable[PathLike],
        *,
        executor_name: str = "compute",
        num_threads: int = 4,
        max_job_cpus: int | None = 4,
        files_per_job: int = 1,
        primary_context: str = "general",
        molecule_kind: str = "small_molecule",
        prefilter: Mapping[str, Any] | None = None,
        force: bool = False,
    ) -> list[str]:
        normalized_files = normalize_files(files, label="files")
        invalid = [path for path in normalized_files if path.suffix.lower() != ".sdf"]
        if invalid:
            raise ValueError(f"load_ligands_multithreaded_sdf only supports .sdf files: {invalid}")

        effective_prefilter = _checked_prefilter(prefilter)
        job_ids: list[str] = []
        for group in group_files(normalized_files, files_per_job=files_per_job):
            params = {
                "file_paths": [str(path) for path in group],
                "num_threads": max(1, int(num_threads)),
                "storage_resource": RESOURCE_IMPORT_STATS,
                "primary_role": "ligand",
                "primary_context": str(primary_context or "general"),
                "molecule_kind": str(molecule_kind or "small_molecule"),
                **self._batches(group, force=force, role="ligand", context=str(primary_context or "general")),
            }
            if effective_prefilter is not None:
                params["prefilter"] = effective_prefilter
            job_ids.append(
                self._submit_job(
                    load_ligands_multithreaded_sdf_job,
                    params=params,
                    executor_name=executor_name,
                    max_job_cpu=None if max_job_cpus is None else max(1, int(max_job_cpus)),
                    total_chunks=len(group),
                )
            )
        return job_ids


__all__ = ["LoaderAPI"]
