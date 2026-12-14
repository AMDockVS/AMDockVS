from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Any, Iterable, Iterator

from amdockvs.models import ComplexRecord, LigandActivity, MoleculeRecord
from amdockvs.core.vocab import ComplexPurpose
from amdockvs.project.sets import ComplexRef, ComplexSetRef, create_complex_snapshot_set, list_complex_set_ids
from amdockvs.project.strata_store import ActivityStore, ComplexStore, StrataMoleculeStore


@dataclass
class ComplexAPI:
    runtime: Any

    @dataclass(frozen=True)
    class Details:
        complex: ComplexRecord
        receptor: MoleculeRecord | None
        ligand: MoleculeRecord | None
        activity: LigandActivity | None

    def create(
        self,
        *,
        receptor_molecule_id: int,
        ligand_molecule_id: int,
        name: str = "",
        purpose: str = "redocking",
        reference_receptor_path: str = "",
        reference_ligand_path: str = "",
        binding_site_id: int | None = None,
        activity_id: int | None = None,
        metadata: dict[str, Any] | None = None,
    ) -> ComplexRef:
        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        meta = dict(metadata or {})
        if reference_receptor_path:
            meta.setdefault("reference_receptor_path", str(reference_receptor_path))
        if reference_ligand_path:
            meta.setdefault("reference_ligand_path", str(reference_ligand_path))
        ids = ComplexStore(db).upsert([{
            "name": str(name or "").strip() or f"complex_{int(receptor_molecule_id)}_{int(ligand_molecule_id)}",
            "receptor_molecule_id": int(receptor_molecule_id),
            "ligand_molecule_id": int(ligand_molecule_id),
            "binding_site_id": None if binding_site_id is None else int(binding_site_id),
            "activity_id": None if activity_id is None else int(activity_id),
            "purpose": str(purpose or ComplexPurpose.REDOCKING).strip() or ComplexPurpose.REDOCKING,
            "metadata_json": json.dumps(meta, ensure_ascii=True),
        }])
        return ComplexRef(id=int(ids[0]))

    def get(self, complex_ref: ComplexRef | int) -> ComplexRecord | None:
        self.runtime._require_active_project()
        complex_id = int(complex_ref.id if isinstance(complex_ref, ComplexRef) else complex_ref)
        return ComplexStore(self.runtime.workspace.project_db).get(complex_id)

    def details(self, complex_ref: ComplexRef | int) -> Details | None:
        """Load the complete Details-panel projection for a receptor-ligand pair."""
        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        complex_id = int(complex_ref.id if isinstance(complex_ref, ComplexRef) else complex_ref)
        pair = ComplexStore(db).get(complex_id)
        if pair is None:
            return None
        mol_store = StrataMoleculeStore(db)
        receptor = mol_store.get_record(int(pair.receptor_molecule_id or 0))
        ligand = mol_store.get_record(int(pair.ligand_molecule_id or 0))
        activity = (
            ActivityStore(db).get(int(pair.activity_id or 0))
            if int(pair.activity_id or 0) > 0
            else None
        )
        return self.Details(complex=pair, receptor=receptor, ligand=ligand, activity=activity)

    def delete(self, complex_ids: Iterable[int | str]) -> int:
        self.runtime._require_active_project()
        from amdockvs.project.deletion import delete_complexes

        return delete_complexes(self.runtime.workspace.project_db, complex_ids)

    def stream(
        self,
        *,
        complex_set: ComplexSetRef | int | None = None,
        purpose: str | None = None,
    ) -> Iterator[ComplexRecord]:
        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        purposes = None
        if purpose is not None:
            allowed = sorted({
                value.strip()
                for value in str(purpose or "").split(",")
                if value.strip()
            })
            if allowed:
                purposes = allowed
        allowed_ids = None
        if complex_set is not None:
            allowed_ids = list_complex_set_ids(db, complex_set)
            if not allowed_ids:
                return
        store = ComplexStore(db)
        for row in store.stream(purposes=purposes, ids=allowed_ids):
            yield store.to_record(row)

    def list(
        self,
        *,
        complex_set: ComplexSetRef | int | None = None,
        purpose: str | None = None,
    ) -> list[ComplexRecord]:
        return list(self.stream(complex_set=complex_set, purpose=purpose))

    def count(
        self,
        *,
        complex_set: ComplexSetRef | int | None = None,
        purpose: str | None = None,
    ) -> int:
        return len(self.list(complex_set=complex_set, purpose=purpose))

    def create_set(
        self,
        source: Iterable[int | str] | ComplexRef | ComplexSetRef | int,
        *,
        name: str,
        kind: str = "snapshot",
        metadata: dict[str, Any] | None = None,
    ) -> ComplexSetRef:
        self.runtime._require_active_project()
        if isinstance(source, ComplexRef):
            complex_ids = [int(source.id)]
        elif isinstance(source, ComplexSetRef):
            complex_ids = list_complex_set_ids(self.runtime.workspace.project_db, source)
        elif isinstance(source, int):
            complex_ids = [int(source)]
        else:
            complex_ids = [int(value) for value in source]
        return create_complex_snapshot_set(
            self.runtime.workspace.project_db,
            name=str(name or "").strip() or "complex_set",
            complex_ids=complex_ids,
            kind=kind,
            metadata=metadata,
        )


__all__ = ["ComplexAPI"]
