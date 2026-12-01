from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Iterable, Iterator, Mapping

from sqlmodel import select
from ms_flow.query import QuerySpec
from ms_flow.selection import Selection

from amdockvs.core.constants import TABLE_BINDING_SITES, TABLE_LIGAND_ACTIVITIES, TABLE_MOLECULES
from amdockvs.core.normalize import merge_filter_mappings, normalize_ids, normalize_set_name
from amdockvs.core.payloads import molecule_payload_id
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
from amdockvs.molecules.scopes import MoleculeScope, as_molecule_scope, is_molecule_scope
from amdockvs.project.sets import (
    MoleculeSetRef,
    create_molecule_snapshot_set,
    get_molecule_set,
    molecule_set_spec,
    prepared_molecules_spec,
    sync_all_molecule_in_set_flags,
)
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

    def get(self, molecule_id: int) -> MoleculeRecord | None:
        """Return one molecule from Strata."""
        self.runtime._require_active_project()
        return StrataMoleculeStore(self.runtime.workspace.project_db).get(int(molecule_id))

    def excluded_ids(self) -> set[int]:
        """Every excluded molecule ID."""
        self.runtime._require_active_project()
        return {
            int(row["id"])
            for row in StrataMoleculeStore(self.runtime.workspace.project_db).iter_molecules(
                include_excluded=True, columns=("id", "excluded")
            )
            if row.get("excluded")
        }

    def excluded_since(self, before: set[int], *, limit: int = 10_000) -> list[tuple[int, str, str]]:
        """``(id, name, reason)`` of molecules excluded now but not in ``before``."""
        before_set = set(before)
        rows = [
            (int(row["id"]), str(row.get("name") or ""), str(row.get("exclusion_reason") or ""))
            for row in StrataMoleculeStore(self.runtime.workspace.project_db).iter_molecules(
                include_excluded=True, columns=("id", "name", "excluded", "exclusion_reason")
            )
            if row.get("excluded") and int(row["id"]) not in before_set
        ]
        rows.sort(key=lambda item: item[0])
        return rows[: int(limit)]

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
        structure = molecule_payload_id(molecule)
        current_model = None if structure is None else next(
            (m for m in models if m.payload_id is not None and int(m.payload_id) == int(structure)),
            None,
        )
        plddt_model = current_model
        if current_model is None or current_model.source != ModelSource.ESMFOLD:
            plddt_model = next(
                (m for m in models if m.source == ModelSource.ESMFOLD and m.payload_id is not None),
                None,
            )

        def model_data(model):
            if model is None or model.data_payload_id is None:
                return None
            import json

            from amdockvs.core.payloads import read_structure

            data = json.loads(read_structure(project_db, model.data_payload_id)[0])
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
        )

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

    def sync_set_membership(self) -> None:
        self.runtime._require_active_project()
        sync_all_molecule_in_set_flags(self.runtime.workspace.project_db)

    def scope_clause(self, scope: MoleculeScope | Selection[Any]):
        """Opaque SmartTable adapter returning a ``StrataScope`` for a molecule scope."""
        self.runtime._require_active_project()
        from amdockvs.molecules import filtering as filter_sql

        conditions = filter_sql.scope_conditions(self.runtime.workspace.project_db, as_molecule_scope(scope))
        if not conditions:
            return None
        out = conditions[0]
        for nxt in conditions[1:]:
            out = out & nxt
        return out

    def evaluate_filter(
        self,
        scope: MoleculeScope | Selection[Any],
        criteria,
        *,
        exclusion_reason_prefix: str = "",
    ) -> dict[str, int]:
        self.runtime._require_active_project()
        from amdockvs.molecules import filtering as filter_sql

        conditions = filter_sql.scope_conditions(self.runtime.workspace.project_db, as_molecule_scope(scope))
        prefix = str(exclusion_reason_prefix or "").strip()
        if prefix:
            conditions.append(StrataScope("main.exclusion_reason LIKE ?", (f"{prefix}%",)))
        return filter_sql.counts(self.runtime.workspace.project_db, conditions, criteria)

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
        self.runtime._require_active_project()
        from amdockvs.molecules import filtering as filter_sql

        normalized_action = str(action or "").strip().lower()
        if normalized_action not in {"enrich", "recover", "tag"}:
            raise ValueError(f"Unsupported molecule-filter action: {action!r}")
        conditions = filter_sql.scope_conditions(self.runtime.workspace.project_db, as_molecule_scope(scope))
        prefix = str(exclusion_reason_prefix or "").strip()
        if prefix:
            conditions.append(StrataScope("main.exclusion_reason LIKE ?", (f"{prefix}%",)))
        if normalized_action == "tag":
            ids = filter_sql.matched_ids(self.runtime.workspace.project_db, conditions, criteria)
            ref = self.create_set(
                ids,
                name=set_name,
                kind="filter",
                metadata={"source": str(reason or "")},
            )
            return len(ids), int(ref.id)
        return filter_sql.apply_state(
            self.runtime.workspace.project_db,
            conditions,
            criteria,
            activate_matches=normalized_action == "recover",
            exclude_nonmatches=normalized_action == "enrich",
            reason=str(reason or ""),
        )

    def delete(self, molecule_ids: Iterable[int | str]) -> int:
        self.runtime._require_active_project()
        from amdockvs.project.deletion import delete_molecules

        return delete_molecules(self.runtime.workspace.project_db, normalize_ids(molecule_ids))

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
        from amdockvs.core.payloads import payload_store
        from amdockvs.io.rows import identity_representations, structure_fields
        from amdockvs.molecules.editing import edited_structure
        from amdockvs.project.deletion import clear_derived, release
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
        store = payload_store(project_db)
        with atomic(project_db):  # one transaction: a failure keeps the old structure and its data
            if not copy:
                clear_derived(project_db, [molecule.id])
                ActivityStore(project_db).delete_for_molecules([int(molecule.id)])

            with project_db.get_session() as session:
                edited_payload, = store.put(session, [sdf_payload(mol)])
                session.commit()

            if copy:
                row_dict = molecule.model_dump(exclude={"id", "ro5_violations"})
                row_dict["name"] = f"{molecule.name} (edited)"
                row_dict["stored_payload_id"] = edited_payload
                row_dict["current_payload_id"] = edited_payload
                row_dict["in_set"] = False
                row_dict["is_minimized"] = False
                row_dict["extra_data"] = {"edited_from": int(molecule.id), "edited": True}
                row_dict.update(fields)
                (edited_id,) = mstore.append_records([row_dict])
                replaced = None
            else:
                metadata = sanitize_molecule_extra_data(molecule.extra_data)
                for stale in ("chemistry", "history", "state"):
                    metadata.pop(stale, None)
                metadata["edited"] = True
                replaced = molecule.current_payload_id
                patch = {
                    "id": int(molecule.id),
                    "current_payload_id": edited_payload,
                    "is_minimized": False,
                    "extra_data": metadata,
                    **fields,
                }
                mstore.update([patch])
                edited_id = int(molecule.id)

            reps = identity_representations(identity, molecule_id=edited_id)
            if reps:
                MoleculeRepresentationStore(project_db).upsert(reps)
            if replaced:
                release(project_db, [replaced])  # after the commit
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
        for row in strata_pages(self.runtime.workspace.project_db, spec):
            yield int(row.get("id") or 0)

    def _count_scope(self, scope: MoleculeScope) -> int:
        return strata_count(self.runtime.workspace.project_db, _molecule_spec(scope))

    def count(self, source: MoleculeSetRef | MoleculeScope | Selection[MoleculeRecord] | int | None = None) -> int:
        self.runtime._require_active_project()
        project_db = self.runtime.workspace.project_db
        if source is None or is_molecule_scope(source):
            resolved = as_molecule_scope(source) if source is not None else as_molecule_scope(self.all())
            assert resolved is not None
            return self._count_scope(resolved)
        set_id = int(source.id if isinstance(source, MoleculeSetRef) else source)
        return strata_count(project_db, molecule_set_spec(set_id))

    def library_shape(self) -> tuple[bool, bool]:
        from amdockvs.molecules.storage import has_ligand_rows, has_shards

        self.runtime._require_active_project()
        project_db = self.runtime.workspace.project_db
        return bool(has_shards(project_db)), has_ligand_rows(project_db)

    def has_receptors(self) -> bool:
        from amdockvs.molecules.storage import has_receptor_rows

        self.runtime._require_active_project()
        return has_receptor_rows(self.runtime.workspace.project_db)

    def shard_counts(self, *, engine: str = "ad4") -> dict[str, int]:
        from amdockvs.molecules.storage import ShardStore, iter_prepared_shards, shard_scope_spec

        self.runtime._require_active_project()
        store = ShardStore(self.runtime.workspace.project_db)
        whole = shard_scope_spec()
        prepared = list(iter_prepared_shards(self.runtime.workspace.project_db, engine=engine))
        return {
            "shards": store.count(whole),
            "records": store.record_count(whole),
            "prepared": len(prepared),
            "prepared_records": sum(int(row.get("n_records") or 0) for row in prepared),
        }

    def shard_exclusions(self) -> list[dict[str, Any]]:
        from ms_flow.core.data.exclusions import list_exclusions

        self.runtime._require_active_project()
        return list_exclusions(self.runtime.workspace.project_db)

    def set_shard_exclusion_active(self, exclusion_id: int, active: bool) -> None:
        from ms_flow.core.data.exclusions import set_exclusion_active

        self.runtime._require_active_project()
        set_exclusion_active(self.runtime.workspace.project_db, int(exclusion_id), bool(active))

    def library_stats(self):
        from amdockvs.core.constants import RESOURCE_SHARDS
        from amdockvs.molecules.library_stats import library_stats

        self.runtime._require_active_project()
        try:
            shards_root = self.runtime.get_project_resource_path(RESOURCE_SHARDS)
        except Exception:
            shards_root = None
        return library_stats(self.runtime.workspace.project_db, shards_root)

    def file_preps(self, file_id: int) -> dict[str, tuple[int, int]]:
        from ms_flow.core.data.catalog import shard_spec

        from amdockvs.molecules.storage import prepared_counts

        self.runtime._require_active_project()
        return {family: (done, failed) for family, (_n, done, failed) in
                prepared_counts(self.runtime.workspace.project_db, shard_spec(id=int(file_id))).items()}

    def file_prep_failures(self, file_id: int) -> dict[str, int]:
        from ms_flow.core.data.catalog import shard_spec

        from amdockvs.molecules.storage import prepared_failures

        self.runtime._require_active_project()
        return prepared_failures(self.runtime.workspace.project_db, shard_spec(id=int(file_id)))

    def list_fragments(self, molecule_id: int) -> list[dict[str, Any]]:
        self.runtime._require_active_project()
        molecule = StrataMoleculeStore(self.runtime.workspace.project_db).get(int(molecule_id))
        if molecule is None:
            raise ValueError(f"Molecule {molecule_id} does not exist.")
        return fragment_entries_from_metadata(sanitize_molecule_extra_data(molecule.extra_data))

    def select_fragment(self, molecule_id: int, fragment_index: int) -> Any:
        self.runtime._require_active_project()
        from amdockvs.chemistry.structures import molecule_mol, sdf_payload
        from amdockvs.core.payloads import payload_store
        from amdockvs.io.rows import identity_representations, structure_fields
        from amdockvs.molecules.fragments import fragments_of
        from amdockvs.project.deletion import clear_derived, release
        from amdockvs.project.transactions import atomic

        project_db = self.runtime.workspace.project_db
        mstore = StrataMoleculeStore(project_db)
        molecule = mstore.get(int(molecule_id))
        if molecule is None:
            raise ValueError(f"Molecule {molecule_id} does not exist.")
        original = molecule_mol(project_db, {"stored_payload_id": molecule.stored_payload_id})
        if original is None:
            raise ValueError(f"Molecule {molecule_id} has no imported original to take a fragment from.")
        fragment = fragments_of(original).get(int(fragment_index))
        if fragment is None:
            raise ValueError(f"Fragment {fragment_index} does not exist for molecule {molecule_id}.")
        store = payload_store(project_db)
        with atomic(project_db):  # one transaction: a failure keeps the current structure and its data
            clear_derived(project_db, [molecule.id])
            with project_db.get_session() as session:
                fragment_payload, = store.put(session, [sdf_payload(fragment)])
                session.commit()

            replaced = molecule.current_payload_id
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
                "current_payload_id": fragment_payload,
                "is_minimized": False,
                **fields,
            }])
            reps = identity_representations(identity, molecule_id=int(molecule.id))
            if reps:
                MoleculeRepresentationStore(project_db).upsert(reps)
            if replaced:
                release(project_db, [replaced])  # after the commit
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
        from amdockvs.io.shards import is_shard_key

        keys = [identifier for identifier in molecule_ids if is_shard_key(identifier)]
        if keys:
            from amdockvs.molecules.promotion import promote

            linked = promote(self.runtime, keys)
            if len(linked) != len(keys) or project is not self.runtime.workspace.project_db:
                raise ValueError("The selected library molecules changed. Reload the table and try again.")
            molecule_ids = list(dict.fromkeys(linked.get(identifier, identifier) for identifier in molecule_ids))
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
        flag = bool(excluded)
        reason_str = str(reason or "") if flag else ""
        patches = [
            {"id": int(mid), "excluded": flag, "exclusion_reason": reason_str}
            for mid in resolved_ids
        ]
        return StrataMoleculeStore(self.runtime.workspace.project_db).update(patches)


__all__ = [
    "MoleculeAPI",
    "MoleculeScope",
    "MoleculeSetRef",
    "ensure_molecule_set_ref",
]
