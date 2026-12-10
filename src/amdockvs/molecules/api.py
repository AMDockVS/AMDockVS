from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Any, Iterable, Iterator, Mapping

import pyarrow as pa
from sqlmodel import select
from ms_flow.query import QuerySpec
from ms_flow.selection import Selection
from ms_flow.strata import IdSet, read_entity_set_bits

from amdockvs.chemistry.filtering import SmallMoleculeFilterField
from amdockvs.core.constants import (
    DEFAULT_LOCAL_CPU_EXECUTOR, TABLE_BINDING_SITES, TABLE_LIGAND_ACTIVITIES, TABLE_MOLECULES,
)
from amdockvs.core.normalize import merge_filter_mappings, normalize_ids, normalize_set_name
from amdockvs.core.vocab import ModelSource
from amdockvs.models import (
    BindingSite,
    ComplexRecord,
    LigandActivity,
    MoleculeModel,
    MoleculeRecord,
    SetRecord,
)
from amdockvs.models.docking import defined_box_filters
from amdockvs.models.molecules import sanitize_molecule_extra_data
from amdockvs.molecules.fragments import fragment_entries_from_metadata
from amdockvs.molecules.scopes import MoleculeScope, as_molecule_scope, is_molecule_scope, scope_payload
from amdockvs.project.sets import (
    MoleculeSetRef,
    create_molecule_snapshot_set,
    delete_molecule_set,
    get_molecule_set,
    molecule_set_spec,
    prepared_molecules_spec,
)
from amdockvs.project import molecule_marks
from amdockvs.project.strata_query import StrataScope, strata_count, strata_pages
from amdockvs.project.strata_store import (
    ActivityStore,
    BindingSiteStore,
    ComplexStore,
    DockingResultStore,
    MoleculeModelStore,
    MoleculeRepresentationStore,
    QSARPredictionStore,
    StrataMoleculeStore,
    _molecule_record_from_dict,
)
from amdockvs.workflows.rules import apply_workflow_filters


def ensure_molecule_set_ref(runtime: Any, source, *, name: str) -> MoleculeSetRef:
    if isinstance(source, MoleculeSetRef):
        if source.job_id:
            status = runtime.wait_for_job(source.job_id)
            if status.status != "completed":
                raise RuntimeError(status)
        return source
    if is_molecule_scope(source):
        return runtime.molecules.create_set(source, name=name, kind="snapshot")
    return MoleculeSetRef(id=int(source), kind="snapshot")


def _molecule_spec(scope: MoleculeScope | Selection[Any]) -> QuerySpec:
    """MoleculeScope -> QuerySpec executed against Strata via DuckDB."""
    scope = as_molecule_scope(scope)
    if scope is None:
        raise ValueError("A molecule scope is required.")
    filters = dict(scope.filters or {})
    in_specs: list[QuerySpec] = []
    not_in_specs: list[QuerySpec] = []
    if scope.source_set_id is not None:
        in_specs.append(molecule_set_spec(int(scope.source_set_id)))
    has_activity = filters.pop("has_activity", None)
    if has_activity is not None:
        activities = QuerySpec(table=TABLE_LIGAND_ACTIVITIES, fields=("molecule_id",))
        if has_activity:
            in_specs.append(activities)
        else:
            not_in_specs.append(activities)
    has_search_box = filters.pop("has_search_box", None)
    if has_search_box is not None:
        boxes = QuerySpec(table=TABLE_BINDING_SITES, fields=("molecule_id",), filters={
            "is_active": True, **defined_box_filters(),
        })
        (in_specs if has_search_box else not_in_specs).append(boxes)
    prepared = filters.pop("prepared", None)
    prep_engine = str(filters.pop("prepared_engine_key", "") or "ad4")
    if prepared is not None:
        role = ""
        if filters.get("is_ligand") is True:
            role = "ligand"
        elif filters.get("is_receptor") is True:
            role = "receptor"
        if role not in {"ligand", "receptor"}:
            filters["id"] = 0
        else:
            in_specs.append(
                prepared_molecules_spec(role_type=role, engine=prep_engine, is_ready=bool(prepared))
            )
    if in_specs:
        filters["id__in_subquery"] = in_specs
    if not_in_specs:
        filters["id__not_in_subquery"] = not_in_specs
    return QuerySpec(
        table=TABLE_MOLECULES,
        filters=filters,
        order=tuple(scope.order or ()),
        limit=scope.limit,
    )


@dataclass
class MoleculeAPI:
    runtime: Any
    _preview_jobs: dict = field(default_factory=dict, init=False)
    _filter_apply_jobs: dict = field(default_factory=dict, init=False)

    @dataclass(frozen=True)
    class Details:
        molecule: MoleculeRecord
        binding_sites: tuple[BindingSite, ...]
        receptor_complexes: tuple[ComplexRecord, ...]
        ligand_complexes: tuple[ComplexRecord, ...]
        activities: tuple[LigandActivity, ...]
        current_model: MoleculeModel | None = None
        current_model_data: dict | None = None
        plddt_model: MoleculeModel | None = None
        plddt_model_data: dict | None = None
        properties: dict | None = None  # as imported: SD tags, a table's extra columns

    def get(self, molecule_id: int) -> MoleculeRecord | None:
        """Return one molecule from Strata."""
        self.runtime._require_active_project()
        return StrataMoleculeStore(self.runtime.workspace.project_db).get(int(molecule_id))

    def excluded_ids(self) -> IdSet:
        """Every excluded molecule ID, as a bitset."""
        self.runtime._require_active_project()
        return molecule_marks.excluded(self.runtime.workspace.project_db)

    def excluded_since(self, before: IdSet, *, role: str | None = None,
                       limit: int = 10_000) -> list[tuple[int, str, str]]:
        """``(id, name, reason)`` of molecules excluded now but not in ``before``; with ``role``
        ("ligand"/"receptor") only those in that role, so a run sees none of what a run of the
        other role excluded meanwhile."""
        db = self.runtime.workspace.project_db
        ids = (molecule_marks.excluded(db) - before).ids()[: int(limit)]
        reasons = {"id": pa.array(ids)}
        molecule_marks.Marks(db, ("exclusion_reason",)).apply(reasons)
        records = StrataMoleculeStore(db).get_many(ids.tolist())
        return [(int(mid), str(getattr(records.get(int(mid)), "name", "") or ""), str(why))
                for mid, why in zip(ids.tolist(), reasons["exclusion_reason"].to_pylist())
                if role is None or getattr(records.get(int(mid)), f"is_{role}", False)]

    def cuts(self) -> list[tuple[str, int]]:
        """Excluded molecules by reason, largest first (`filtering.cut_counts`)."""
        from amdockvs.molecules.filtering import cut_counts

        self.runtime._require_active_project()
        return cut_counts(self.runtime.workspace.project_db)

    def submit_undo_cut(self, reason: str):
        """A job re-including every molecule excluded with exactly ``reason``; its id."""
        from amdockvs.molecules.filter_jobs import undo_molecule_cut_job

        self.runtime._require_active_project()
        return self.runtime.submit_job(undo_molecule_cut_job, params={"reason": str(reason)})

    def details(self, molecule_id: int) -> Details | None:
        """Load the complete Details-panel projection for a molecule."""
        self.runtime._require_active_project()
        project_db = self.runtime.workspace.project_db
        resolved_id = int(molecule_id)
        molecule = StrataMoleculeStore(project_db).get(resolved_id)
        if molecule is None:
            return None
        binding_sites = tuple(
            sorted(
                BindingSiteStore(project_db).list_records(molecule_id=resolved_id),
                key=lambda s: int(s.id or 0),
            )
        )
        receptor_complexes = tuple(
            sorted(
                ComplexStore(project_db).list_records(receptor_molecule_id=resolved_id),
                key=lambda c: int(c.id or 0),
                reverse=True,
            )
        )
        ligand_complexes = tuple(
            sorted(
                ComplexStore(project_db).list_records(ligand_molecule_id=resolved_id),
                key=lambda c: int(c.id or 0),
                reverse=True,
            )
        )
        activities = tuple(
            sorted(
                ActivityStore(project_db).list_records(molecule_id=resolved_id),
                key=lambda a: int(a.id or 0),
                reverse=True,
            )
        )
        models = [
            MoleculeModelStore.to_record(r)
            for r in MoleculeModelStore(project_db).list(molecule_id=resolved_id)
        ]
        models.sort(key=lambda m: int(m.id or 0), reverse=True)
        # The model the molecule is now: its latest one when a Build or an edit wrote it a
        # current structure, else the newest one that is not a Build (imported, predicted).
        current_model = (models[0] if molecule.has_current and models else
                         next((m for m in models if m.source not in ModelSource.BUILT), None))
        plddt_model = current_model
        if current_model is None or current_model.source != ModelSource.ESMFOLD:
            plddt_model = next(
                (m for m in models if m.source == ModelSource.ESMFOLD),
                None,
            )

        def model_data(model):
            raw = None if model is None else MoleculeModelStore(project_db).data(int(model.id))
            if raw is None:
                return None
            import json

            data = json.loads(raw)
            data.pop("pae", None)
            return data

        current_data = model_data(current_model)
        return self.Details(
            molecule=molecule,
            binding_sites=binding_sites,
            receptor_complexes=receptor_complexes,
            ligand_complexes=ligand_complexes,
            activities=activities,
            current_model=current_model,
            current_model_data=current_data,
            plddt_model=plddt_model,
            plddt_model_data=current_data if plddt_model is current_model else model_data(plddt_model),
            properties=self._properties(molecule),
        )

    def _properties(self, molecule: MoleculeRecord) -> dict[str, str]:
        """A container import keeps them on the row; a row import in its batch's payload."""
        from amdockvs.io.properties import read_source_properties

        project_db = self.runtime.workspace.project_db
        return (StrataMoleculeStore(project_db).properties(int(molecule.id))
                or read_source_properties(project_db, molecule.properties_payload_id, molecule.source_index))

    def list_sets(self) -> list[SetRecord]:
        """List saved molecule sets newest first."""
        self.runtime._require_active_project()
        with self.runtime.workspace.project_db.get_session() as session:
            return list(session.exec(select(SetRecord).order_by(SetRecord.id.desc())).all())

    def resolve_set(self, source: MoleculeSetRef | SetRecord | int) -> MoleculeSetRef:
        self.runtime._require_active_project()
        if isinstance(source, MoleculeSetRef):
            return source
        set_id = int(source.id if isinstance(source, SetRecord) else source)
        record = get_molecule_set(self.runtime.workspace.project_db, set_id)
        if record is None:
            raise ValueError(f"Molecule set {set_id} does not exist.")
        return MoleculeSetRef(id=set_id, kind="snapshot")

    def delete_set(self, source: MoleculeSetRef | SetRecord | int) -> None:
        """Delete a molecule set; its molecules stay."""
        delete_molecule_set(self.runtime.workspace.project_db, self.resolve_set(source))

    def scope_clause(
        self, scope: MoleculeScope | Selection[Any], *, exclusion_reason_prefix: str = "",
    ) -> StrataScope | None:
        """Opaque SmartTable adapter returning a ``StrataScope`` for a molecule scope."""
        self.runtime._require_active_project()
        from amdockvs.molecules import filtering as filter_sql

        conditions = filter_sql.scope_conditions(as_molecule_scope(scope), exclusion_reason_prefix=exclusion_reason_prefix)
        if not conditions:
            return None
        out = conditions[0]
        for nxt in conditions[1:]:
            out = out & nxt
        expr = filter_sql.scope_expr(as_molecule_scope(scope), exclusion_reason_prefix=exclusion_reason_prefix,
                                     set_lookup=True)
        return replace(out, expr=expr)

    def evaluate_filter(
        self,
        scope: MoleculeScope | Selection[Any],
        criteria,
        *,
        exclusion_reason_prefix: str = "",
    ) -> dict[str, int]:
        preview, job_id = self.submit_filter_preview(
            scope, criteria, exclusion_reason_prefix=exclusion_reason_prefix, compute_missing=False, reuse=False,
        )
        try:
            self._wait_for_filter_job(job_id)
            return preview.summary()
        finally:
            preview.discard()

    def submit_filter_preview(
        self, scope, criteria, *, exclusion_reason_prefix="", persist_descriptors=True, compute_missing=True, reuse=True,
    ):
        """Return the saved preview and a job ID only if it still needs evaluation."""
        from amdockvs.molecules.filter_jobs import (
            FilterPreview, preview_containers, preview_molecule_filter_job, preview_part_count,
        )

        self.runtime._require_active_project()
        preview = FilterPreview(
            self.runtime.workspace.project_db, scope=scope_payload(scope), criteria=criteria.to_mapping(),
            exclusion_reason_prefix=exclusion_reason_prefix, cached=reuse,
            persist_descriptors=persist_descriptors, compute_missing=compute_missing,
        )
        if preview.ready():
            preview.bind()
            return preview, None
        if running := self._running_filter_job(self._preview_jobs, preview.directory):
            preview.bind()
            return preview, running
        files = preview_containers(self.runtime.workspace.project_db)
        total = preview_part_count(files)
        destinations = self.runtime.run_destinations(preview_molecule_filter_job)
        if destinations:
            executor = destinations[0][0]
        else:
            if total > 1:
                raise RuntimeError("Start a local executor in Executors to preview this filter in parallel.")
            executor = "thread"
        preview.begin()
        try:
            job_id = self.runtime.submit_job(
                preview_molecule_filter_job, params={**preview.params, "containers": files},
                total_chunks=total,
                executor_name=executor, grow_window=False,
            )
        except BaseException:
            preview.discard()
            raise
        if reuse:
            self._preview_jobs[preview.directory] = job_id
        self.runtime.track_job_items(job_id, preview.measured_items, unit="molecules", estimate_from_items=True)
        return preview, job_id

    def _running_filter_job(self, jobs, directory):
        if job_id := jobs.get(directory):
            status = self.runtime.get_job_status(job_id)
            if status is not None and status.status not in {"completed", "failed", "canceled"}:
                return job_id
            jobs.pop(directory, None)
        return None

    def submit_filter_application(self, preview, *, action, reason="", set_name=""):
        from amdockvs.molecules.filter_jobs import apply_molecule_filter_job

        self.runtime._require_active_project()
        if preview.project_path != self.runtime.workspace.project_db.db_path:
            raise ValueError("This preview belongs to another project.")
        action = str(action or "").strip().lower()
        if action not in {"enrich", "recover", "tag"}:
            raise ValueError(f"Unsupported molecule-filter action: {action!r}")
        if not preview.ready():
            raise ValueError("The filter preview has already been applied or is incomplete.")
        if self._running_filter_job(self._filter_apply_jobs, preview.directory):
            raise ValueError("This filter preview is already being applied.")
        (preview.directory / "cancelled").unlink(missing_ok=True)
        job_id = self.runtime.submit_job(apply_molecule_filter_job, params={
            **preview.params, "action": action, "reason": str(reason or ""),
            "set_name": normalize_set_name(set_name, fallback="molecule_set"),
        }, total_chunks=1)
        self._filter_apply_jobs[preview.directory] = job_id
        return job_id

    def _wait_for_filter_job(self, job_id):
        status = self.runtime.wait_for_job(job_id)
        if status.status != "completed":
            raise RuntimeError(status.error or f"The filter job {status.status}.")

    def compute_filter_properties(
        self,
        scope: MoleculeScope | Selection[Any],
        criteria,
        *,
        exclusion_reason_prefix: str = "",
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
    ) -> list[str]:
        """Submit jobs for the properties missing in the filter's scope."""
        from amdockvs.qsar.jobs import (
            DescriptorJobParams,
            calculate_molecule_alerts_job,
            calculate_molecule_descriptors_job,
        )

        scope = as_molecule_scope(scope)
        if scope is None:
            raise ValueError("A molecule scope is required.")
        properties = criteria.required_properties()
        pains = SmallMoleculeFilterField.PAINS_MATCHES
        basic = tuple(field for field in properties if field != pains)
        jobs = []
        for job, fields in (
            (calculate_molecule_descriptors_job, basic),
            (calculate_molecule_alerts_job, (pains,) if pains in properties else ()),
        ):
            if fields:
                params = DescriptorJobParams(
                    molecule_set_id=scope.source_set_id,
                    molecule_filters=scope.filters,
                    filter_properties=fields,
                    exclusion_reason_prefix=exclusion_reason_prefix,
                )
                jobs.append(self.runtime.submit_job(
                    job, params=params.model_dump(), executor_name=executor_name,
                    max_inflight_tasks=4, grow_window=False,
                ))
        return jobs

    def apply_filter(
        self,
        scope: MoleculeScope | Selection[Any],
        criteria,
        *,
        action: str,
        reason: str = "",
        exclusion_reason_prefix: str = "",
        set_name: str = "",
    ) -> tuple[int, int | None]:
        preview, job_id = self.submit_filter_preview(
            scope, criteria, exclusion_reason_prefix=exclusion_reason_prefix, compute_missing=False, reuse=False,
        )
        try:
            self._wait_for_filter_job(job_id)
            job_id = self.submit_filter_application(preview, action=action, reason=reason, set_name=set_name)
            self._wait_for_filter_job(job_id)
            return preview.applied()
        finally:
            preview.discard()

    def delete(self, molecule_ids: Iterable[int | str]) -> int:
        self.runtime._require_active_project()
        from amdockvs.project.deletion import delete_molecules

        return delete_molecules(self.runtime.workspace.project_db, normalize_ids(molecule_ids))

    def structure(self, molecule, *, original: bool = False) -> tuple[bytes | None, str]:
        """`(bytes, kind)` the molecule row is now (with `original`, as imported): its stored
        structure, else its inline imported record."""
        from amdockvs.chemistry.structures import molecule_structure

        return molecule_structure(self.runtime.workspace.project_db, molecule, original=original)

    def model_structure(self, model_id: int) -> tuple[bytes | None, str]:
        """A model's structure (`MoleculeModelStore.structure`): bytes and format."""
        return MoleculeModelStore(self.runtime.workspace.project_db).structure(int(model_id))

    def structure_version(self, molecule_id: int):
        """Which write the molecule's structure is (`StructureStore.versions`); None if none stored."""
        from amdockvs.project.strata_store import StructureStore

        mid = int(molecule_id)
        return StructureStore(self.runtime.workspace.project_db).versions([mid]).get(mid)

    def molblock(self, molecule_id: int) -> str:
        from rdkit import Chem

        from amdockvs.chemistry.structures import molecule_mol

        molecule = self.get(molecule_id)
        mol = molecule_mol(self.runtime.workspace.project_db, molecule) if molecule is not None else None
        if mol is None:
            raise ValueError(f"Molecule {molecule_id} has no structure.")
        return Chem.MolToMolBlock(mol)

    def dependents(self, molecule_id: int) -> dict[str, int]:
        project_db = self.runtime.workspace.project_db
        mid = int(molecule_id)
        counts = {
            "activities": len(ActivityStore(project_db).list(molecule_id=mid)),
            "docking results": len(
                [
                    r
                    for r in DockingResultStore(project_db).list()
                    if int(r["ligand_molecule_id"]) == mid or int(r["receptor_molecule_id"]) == mid
                ]
            ),
            "QSAR predictions": len(QSARPredictionStore(project_db).list(molecule_ids=[mid])),
        }
        return {label: n for label, n in counts.items() if n}

    def edit(self, molecule_id: int, molblock: str, *, copy: bool = False) -> int | None:
        self.runtime._require_active_project()
        from amdockvs.chemistry.structures import molecule_mol, sdf_payload
        from amdockvs.io.rows import identity_representations, structure_fields
        from amdockvs.molecules.editing import edited_structure
        from amdockvs.project.deletion import clear_derived
        from amdockvs.project.transactions import atomic

        project_db = self.runtime.workspace.project_db
        mstore = StrataMoleculeStore(project_db)
        molecule = mstore.get(int(molecule_id))
        if molecule is None:
            raise ValueError(f"Molecule {molecule_id} does not exist.")
        mol = edited_structure(molblock, molecule_mol(project_db, molecule))
        if mol is None:
            return None
        fields = structure_fields(mol)
        identity = {key: fields.pop(key) for key in ("inchikey", "canonical_smiles")}
        with atomic(project_db):  # one transaction: a failure keeps the old structure and its data
            if not copy:
                clear_derived(project_db, [molecule.id])
                ActivityStore(project_db).delete_for_molecules([int(molecule.id)])

            edited_payload = sdf_payload(mol)
            if copy:
                row_dict = molecule.model_dump(exclude={"id", "ro5_violations"})
                row_dict["name"] = f"{molecule.name} (edited)"
                row_dict.pop("has_stored", None), row_dict.pop("has_current", None)
                row_dict["stored_structure"] = edited_payload
                row_dict["in_set"] = False
                row_dict["is_minimized"] = False
                row_dict["extra_data"] = {"edited_from": int(molecule.id), "edited": True}
                row_dict.update(fields)
                (edited_id,) = mstore.append_records([row_dict])
            else:
                metadata = sanitize_molecule_extra_data(molecule.extra_data)
                for stale in ("chemistry", "history", "state"):
                    metadata.pop(stale, None)
                metadata["edited"] = True
                patch = {
                    "id": int(molecule.id),
                    "current_structure": edited_payload,
                    "is_minimized": False,
                    "extra_data": metadata,
                    **fields,
                }
                mstore.update([patch])
                edited_id = int(molecule.id)

            reps = identity_representations(identity, molecule_id=edited_id)
            if reps:
                MoleculeRepresentationStore(project_db).upsert(reps)
        return edited_id

    def _selection(self, scope: MoleculeScope) -> Selection[MoleculeRecord]:
        return Selection(
            scope=scope,
            _stream=lambda: self._stream_scope(scope),
            _count=lambda: self._count_scope(scope),
        )

    def all(
        self, *, source: MoleculeSetRef | int | None = None, order: tuple[str, ...] = ("id",)
    ) -> Selection[MoleculeRecord]:
        self.runtime._require_active_project()
        source_set_id = int(source.id if isinstance(source, MoleculeSetRef) else source) if source is not None else None
        return self._selection(MoleculeScope(filters={}, source_set_id=source_set_id, order=tuple(order)))

    def filter(
        self,
        scope: MoleculeScope | Selection[MoleculeRecord] | None = None,
        *,
        filters: Mapping[str, Any] | None = None,
        order: tuple[str, ...] | None = None,
    ) -> Selection[MoleculeRecord]:
        self.runtime._require_active_project()
        base = as_molecule_scope(scope) if scope is not None else as_molecule_scope(self.all())
        assert base is not None
        return self._selection(MoleculeScope(
            filters=merge_filter_mappings(base.filters, filters),
            source_set_id=base.source_set_id,
            order=tuple(order or base.order),
            limit=base.limit,
        ))

    def _stream_scope(self, scope: MoleculeScope) -> Iterator[MoleculeRecord]:
        self.runtime._require_active_project()
        spec = _molecule_spec(scope)
        for row in strata_pages(self.runtime.workspace.project_db, spec):
            yield _molecule_record_from_dict(row)

    def stream(self, scope: MoleculeScope | Selection[MoleculeRecord] | None = None) -> Iterator[MoleculeRecord]:
        resolved = as_molecule_scope(scope) if scope is not None else as_molecule_scope(self.all())
        assert resolved is not None
        yield from self._stream_scope(resolved)

    def stream_ids(self, scope: MoleculeScope | Selection[MoleculeRecord] | None = None) -> Iterator[int]:
        self.runtime._require_active_project()
        resolved = as_molecule_scope(scope) if scope is not None else as_molecule_scope(self.all())
        assert resolved is not None
        spec = replace(_molecule_spec(resolved), fields=("id",))
        if tuple(spec.order) in ((), ("id",)):
            from amdockvs.molecules import scope_ids

            try:
                ids = scope_ids.spec_ids(self.runtime.workspace.project_db, spec).ids()
            except (scope_ids.Unsupported, ValueError):
                pass
            else:
                yield from map(int, ids[:spec.limit])
                return
        for row in strata_pages(self.runtime.workspace.project_db, spec):
            yield int(row.get("id") or 0)

    def _count_scope(self, scope: MoleculeScope) -> int:
        return self.runtime.read(count_spec, _molecule_spec(scope))

    def count(self, source: MoleculeSetRef | MoleculeScope | Selection[MoleculeRecord] | int | None = None) -> int:
        self.runtime._require_active_project()
        if source is None or is_molecule_scope(source):
            resolved = as_molecule_scope(source) if source is not None else as_molecule_scope(self.all())
            assert resolved is not None
            return self._count_scope(resolved)
        set_id = int(source.id if isinstance(source, MoleculeSetRef) else source)
        return self.runtime.read(set_size, set_id)

    def has_receptors(self) -> bool:
        from amdockvs.molecules.storage import has_receptor_rows

        self.runtime._require_active_project()
        return has_receptor_rows(self.runtime.workspace.project_db)

    def catalog_count(self) -> int:
        from amdockvs.molecules.storage import catalog_molecule_count

        self.runtime._require_active_project()
        return catalog_molecule_count(self.runtime.workspace.project_db)

    def has_ligands(self) -> bool:
        from amdockvs.molecules.storage import has_ligand_rows

        self.runtime._require_active_project()
        return has_ligand_rows(self.runtime.workspace.project_db)

    def list_fragments(self, molecule_id: int) -> list[dict[str, Any]]:
        self.runtime._require_active_project()
        molecule = StrataMoleculeStore(self.runtime.workspace.project_db).get(int(molecule_id))
        if molecule is None:
            raise ValueError(f"Molecule {molecule_id} does not exist.")
        return fragment_entries_from_metadata(sanitize_molecule_extra_data(molecule.extra_data))

    def select_fragment(self, molecule_id: int, fragment_index: int) -> Any:
        self.runtime._require_active_project()
        from amdockvs.chemistry.structures import mol_from_bytes, molecule_structure, sdf_payload
        from amdockvs.io.rows import identity_representations, structure_fields
        from amdockvs.molecules.fragments import fragments_of
        from amdockvs.project.deletion import clear_derived
        from amdockvs.project.transactions import atomic

        project_db = self.runtime.workspace.project_db
        mstore = StrataMoleculeStore(project_db)
        molecule = mstore.get(int(molecule_id))
        if molecule is None:
            raise ValueError(f"Molecule {molecule_id} does not exist.")
        original = mol_from_bytes(*molecule_structure(project_db, molecule, original=True))
        if original is None:
            raise ValueError(f"Molecule {molecule_id} has no imported original to take a fragment from.")
        fragment = fragments_of(original).get(int(fragment_index))
        if fragment is None:
            raise ValueError(f"Fragment {fragment_index} does not exist for molecule {molecule_id}.")
        with atomic(project_db):  # one transaction: a failure keeps the current structure and its data
            clear_derived(project_db, [molecule.id])
            metadata = sanitize_molecule_extra_data(molecule.extra_data)
            if isinstance(metadata.get("fragmentation"), dict):
                metadata["fragmentation"] = {**metadata["fragmentation"], "selected_fragment_index": int(fragment_index)}
            for stale in ("chemistry", "history", "state"):
                metadata.pop(stale, None)
            fields = structure_fields(fragment)
            identity = {key: fields.pop(key) for key in ("inchikey", "canonical_smiles")}
            mstore.update([{
                "id": int(molecule.id),
                "extra_data": metadata,
                "current_structure": sdf_payload(fragment),
                "is_minimized": False,
                **fields,
            }])
            reps = identity_representations(identity, molecule_id=int(molecule.id))
            if reps:
                MoleculeRepresentationStore(project_db).upsert(reps)
        return mstore.get(int(molecule.id))

    def select(
        self,
        *,
        source: MoleculeSetRef | int | None = None,
        molecule_kind: str | None = None,
        molecule_type: str | None = None,
        role: str | None = None,
        workflow: str | None = None,
        usage_class: str | Iterable[str] | None = None,
        has_3d: bool | None = None,
        has_hs: bool | None = None,
        prepared: bool | None = None,
        has_activity: bool | None = None,
        excluded: bool | None = None,
        in_set: bool | None = None,
        n_atoms_gt: int | None = None,
        n_atoms_gte: int | None = None,
        n_atoms_lt: int | None = None,
        n_atoms_lte: int | None = None,
        mw_min: float | None = None,
        mw_max: float | None = None,
        limit: int | None = None,
    ) -> Selection[MoleculeRecord]:
        self.runtime._require_active_project()
        source_set_id = int(source.id if isinstance(source, MoleculeSetRef) else source) if source is not None else None
        normalized_role = str(role or "").strip().lower() or None
        resolved_molecule_type = str(molecule_type or molecule_kind or "").strip() or None
        resolved_usage_class = self._normalize_usage_class_filter(usage_class)
        effective_excluded = excluded
        if effective_excluded is None and normalized_role in {"ligand", "receptor"}:
            effective_excluded = False
        if resolved_usage_class is None and normalized_role in {"ligand", "receptor"}:
            resolved_usage_class = "general"
        filters: dict[str, Any] = {
            "molecule_type": resolved_molecule_type,
            "has_3d": has_3d,
            "has_hs": has_hs,
            "prepared": prepared,
            "has_activity": has_activity,
            "in_set": in_set,
            "n_atoms__gt": n_atoms_gt,
            "n_atoms__gte": n_atoms_gte,
            "n_atoms__lt": n_atoms_lt,
            "n_atoms__lte": n_atoms_lte,
            "mw__gte": mw_min,
            "mw__lte": mw_max,
        }
        if isinstance(resolved_usage_class, tuple):
            filters["usage_class__in"] = list(resolved_usage_class)
        elif resolved_usage_class is not None:
            filters["usage_class"] = resolved_usage_class
        if normalized_role == "ligand":
            filters["is_ligand"] = True
        elif normalized_role == "receptor":
            filters["is_receptor"] = True
        if workflow is not None:
            if not normalized_role:
                raise ValueError("select(..., workflow=...) requires role.")
            filters = apply_workflow_filters(filters, workflow=workflow, role=str(normalized_role))
        if effective_excluded is False:
            filters["excluded"] = False
        elif effective_excluded is True:
            filters["excluded"] = True
        return self._selection(MoleculeScope(
            filters={key: value for key, value in filters.items() if value is not None},
            source_set_id=source_set_id,
            order=("id",),
            limit=limit,
        ))

    @staticmethod
    def _normalize_usage_class_filter(value: str | Iterable[str] | None) -> str | tuple[str, ...] | None:
        if value is None:
            return None
        if isinstance(value, str):
            normalized = str(value or "").strip()
            return normalized or None
        normalized_values = tuple(
            str(item or "").strip()
            for item in value
            if str(item or "").strip()
        )
        if not normalized_values:
            return None
        if len(normalized_values) == 1:
            return normalized_values[0]
        return normalized_values

    def create_set(
        self,
        source: MoleculeScope | Selection[MoleculeRecord] | Iterable[int | str],
        *,
        name: str | None = None,
        kind: str = "manual",
        metadata: dict | None = None,
    ) -> MoleculeSetRef:
        self.runtime._require_active_project()
        project = self.runtime.workspace.project_db
        molecule_ids = list(self.stream_ids(source)) if is_molecule_scope(source) else normalize_ids(source)
        return create_molecule_snapshot_set(
            project,
            name=normalize_set_name(name, fallback="molecule_set"),
            molecule_ids=molecule_ids,
            kind=kind,
            metadata=metadata,
        )

    def set_excluded_state(
        self,
        molecule_ids: Iterable[int | str],
        *,
        excluded: bool,
        reason: str = "",
        chunk_size: int = 1000,
    ) -> int:
        self.runtime._require_active_project()
        resolved_ids = normalize_ids(molecule_ids)
        if not resolved_ids:
            return 0
        db = self.runtime.workspace.project_db
        if excluded:
            return molecule_marks.exclude(db, resolved_ids, str(reason or ""))
        return molecule_marks.include(db, resolved_ids)


__all__ = [
    "MoleculeAPI",
    "MoleculeScope",
    "MoleculeSetRef",
    "ensure_molecule_set_ref",
]


def count_spec(workspace, spec) -> int:
    """How many molecules `spec` selects (a `runtime.read`): bitsets and the page index, SQL for the rest."""
    from amdockvs.molecules import scope_ids

    try:
        return scope_ids.count(workspace.project_db, spec)
    except (scope_ids.Unsupported, ValueError):  # a JSON path, packed ids: SQL answers
        return strata_count(workspace.project_db, spec)


def set_size(workspace, set_id: int) -> int:
    """How many members the molecule set has (a `runtime.read`)."""
    return len(read_entity_set_bits(workspace.project_db, f"set:{int(set_id)}"))
