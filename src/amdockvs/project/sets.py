from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

from ms_flow.query import QuerySpec

from amdockvs.core.constants import TABLE_LIGAND_PREPS, TABLE_MOLECULE_SET_MEMBERS, TABLE_RECEPTOR_PREPS
from amdockvs.models import SetRecord
from amdockvs.project.strata_store import MoleculeSetStore, StrataMoleculeStore


@dataclass(frozen=True)
class SetRef:
    id: int
    entity_kind: str
    kind: str = "snapshot"
    job_id: str | None = None


@dataclass(frozen=True)
class ComplexSetRef:
    id: int
    kind: str = "snapshot"


@dataclass(frozen=True)
class ComplexRef:
    id: int


@dataclass(frozen=True)
class MoleculeSetRef:
    id: int
    kind: str = "snapshot"
    job_id: str | None = None


@dataclass(frozen=True)
class QSARDatasetRef:
    id: int


@dataclass(frozen=True)
class QSARModelRef:
    id: int


def _normalize_ids(values: Iterable[int | str]) -> list[int]:
    seen: set[int] = set()
    resolved: list[int] = []
    for raw in values:
        value = int(raw)
        if value <= 0 or value in seen:
            continue
        seen.add(value)
        resolved.append(value)
    return resolved


def _sync_molecule_in_set_flags(project_db, molecule_ids: Iterable[int | str]) -> None:
    affected_ids = _normalize_ids(molecule_ids)
    if not affected_ids:
        return
    members = MoleculeSetStore(project_db).members_among(affected_ids)
    patches = [{"id": mid, "in_set": (mid in members)} for mid in affected_ids]
    StrataMoleculeStore(project_db).update(patches)


def sync_all_molecule_in_set_flags(project_db) -> None:
    all_members = MoleculeSetStore(project_db).all_member_ids()
    mstore = StrataMoleculeStore(project_db)
    current_in_set = {
        int(row["id"])
        for row in mstore.iter_molecules(include_excluded=True, columns=("id", "in_set"))
        if row.get("in_set")
    }
    ids_to_false = sorted(current_in_set - all_members)
    ids_to_true = sorted(all_members - current_in_set)
    patches = [
        *({"id": mid, "in_set": False} for mid in ids_to_false),
        *({"id": mid, "in_set": True} for mid in ids_to_true),
    ]
    if patches:
        mstore.update(patches)


def create_set(
    project_db,
    *,
    entity_kind: str,
    name: str,
    kind: str = "",
    is_snapshot: bool = True,
    filter_spec: dict | None = None,
    metadata: dict | None = None,
) -> SetRef:
    if str(entity_kind or "").strip().lower() != "molecule":
        raise NotImplementedError("Only molecule sets are supported by the current schema.")
    set_id = MoleculeSetStore(project_db).create(
        name=str(name or "").strip() or "unnamed_set",
        entity_ids=(),
        purpose=str(kind or "").strip() or "custom",
        description="",
    )
    return SetRef(id=int(set_id), entity_kind="molecule", kind="snapshot" if is_snapshot else "dynamic")


def replace_set_items(project_db, set_ref: SetRef | int, *, entity_kind: str, entity_ids: Iterable[int | str]) -> SetRef:
    if str(entity_kind or "").strip().lower() != "molecule":
        raise NotImplementedError("Only molecule sets are supported by the current schema.")
    set_id = int(set_ref.id if isinstance(set_ref, SetRef) else set_ref)
    item_ids = _normalize_ids(entity_ids)
    store = MoleculeSetStore(project_db)
    previous_ids = store.members(set_id)
    store.replace(set_id, item_ids)
    _sync_molecule_in_set_flags(project_db, list(previous_ids) + item_ids)
    return SetRef(id=set_id, entity_kind="molecule", kind="snapshot")


def create_snapshot_set(
    project_db,
    *,
    entity_kind: str,
    name: str,
    entity_ids: Iterable[int | str],
    kind: str = "",
    metadata: dict | None = None,
) -> SetRef:
    ref = create_set(project_db, entity_kind=entity_kind, name=name, kind=kind, is_snapshot=True, metadata=metadata)
    return replace_set_items(project_db, ref, entity_kind=entity_kind, entity_ids=entity_ids)


def delete_molecule_set(project_db, set_ref: SetRef | MoleculeSetRef | int) -> None:
    """The set's header and members gone; its molecules stay, `in_set` only where no other set holds them."""
    set_id = int(set_ref.id if hasattr(set_ref, "id") else set_ref)
    store = MoleculeSetStore(project_db)
    members = store.members(set_id)
    store.delete(set_id)
    _sync_molecule_in_set_flags(project_db, members)


def list_set_ids(project_db, set_ref: SetRef | MoleculeSetRef | ComplexSetRef | int) -> list[int]:
    set_id = int(set_ref.id if hasattr(set_ref, "id") else set_ref)
    return sorted(int(v) for v in MoleculeSetStore(project_db).members(set_id))


def get_set(project_db, set_ref: SetRef | MoleculeSetRef | ComplexSetRef | int) -> SetRecord | None:
    set_id = int(set_ref.id if hasattr(set_ref, "id") else set_ref)
    with project_db.get_session() as session:
        return session.get(SetRecord, set_id)


def _as_complex(ref: SetRef) -> ComplexSetRef:
    return ComplexSetRef(id=ref.id, kind=ref.kind)


def _as_molecule(ref: SetRef) -> MoleculeSetRef:
    return MoleculeSetRef(id=ref.id, kind=ref.kind, job_id=ref.job_id)


def create_complex_set(project_db, **kwargs) -> ComplexSetRef:
    return _as_complex(create_set(project_db, entity_kind="complex", **kwargs))


def create_molecule_set(project_db, **kwargs) -> MoleculeSetRef:
    return _as_molecule(create_set(project_db, entity_kind="molecule", **kwargs))


def create_complex_snapshot_set(project_db, *, complex_ids: Iterable[int | str], **kwargs) -> ComplexSetRef:
    return _as_complex(create_snapshot_set(project_db, entity_kind="complex", entity_ids=complex_ids, **kwargs))


def create_molecule_snapshot_set(project_db, *, molecule_ids: Iterable[int | str], **kwargs) -> MoleculeSetRef:
    return _as_molecule(create_snapshot_set(project_db, entity_kind="molecule", entity_ids=molecule_ids, **kwargs))


def replace_complex_set_items(project_db, set_ref: ComplexSetRef | int, complex_ids: Iterable[int | str]) -> ComplexSetRef:
    return _as_complex(replace_set_items(project_db, int(set_ref.id if isinstance(set_ref, ComplexSetRef) else set_ref), entity_kind="complex", entity_ids=complex_ids))


def replace_molecule_set_items(project_db, set_ref: MoleculeSetRef | int, molecule_ids: Iterable[int | str]) -> MoleculeSetRef:
    return _as_molecule(replace_set_items(project_db, int(set_ref.id if isinstance(set_ref, MoleculeSetRef) else set_ref), entity_kind="molecule", entity_ids=molecule_ids))


def list_complex_set_ids(project_db, set_ref: ComplexSetRef | int) -> list[int]:
    return list_set_ids(project_db, set_ref)


def list_molecule_set_ids(project_db, set_ref: MoleculeSetRef | int) -> list[int]:
    return list_set_ids(project_db, set_ref)


def molecule_set_spec(set_id: int) -> QuerySpec:
    return QuerySpec(
        table=TABLE_MOLECULE_SET_MEMBERS,
        fields=("molecule_id",),
        filters={"set_id": int(set_id)},
    )


def prepared_molecules_spec(*, role_type: str, engine: str, is_ready: bool = True) -> QuerySpec:
    """The molecules prepared for family `engine` (`is_ready=False`: the ones that failed)."""
    receptor = str(role_type).strip().lower() == "receptor"
    payload = "rigid_payload_id" if receptor else "payload_id"
    return QuerySpec(
        table=TABLE_RECEPTOR_PREPS if receptor else TABLE_LIGAND_PREPS,
        fields=("receptor_molecule_id" if receptor else "molecule_id",),
        filters={
            "family": str(engine).strip().lower(),
            **({"binding_site_id": 0} if receptor else {}),
            **({f"{payload}__is_not_null": True} if is_ready else {"error__is_not_null": True}),
        },
    )


def get_complex_set(project_db, set_ref: ComplexSetRef | int) -> SetRecord | None:
    return get_set(project_db, set_ref)


def get_molecule_set(project_db, set_ref: MoleculeSetRef | int) -> SetRecord | None:
    return get_set(project_db, set_ref)


__all__ = [
    "ComplexRef",
    "ComplexSetRef",
    "MoleculeSetRef",
    "QSARDatasetRef",
    "QSARModelRef",
    "SetRef",
    "create_complex_set",
    "create_complex_snapshot_set",
    "create_molecule_set",
    "create_molecule_snapshot_set",
    "delete_molecule_set",
    "get_complex_set",
    "get_molecule_set",
    "list_complex_set_ids",
    "list_molecule_set_ids",
    "molecule_set_spec",
    "prepared_molecules_spec",
    "replace_complex_set_items",
    "replace_molecule_set_items",
    "sync_all_molecule_in_set_flags",
]
