"""Test helpers for seeding Strata domain stores and SQLite control tables.

In Strata-only mode, the 17 domain content models (`MoleculeRecord`, `BindingSite`,
`DockingResult`, etc.) are Pydantic/SQLModel DTOs (`table=False`) backed by Strata
containers in ``data/`` rather than SQLite tables. ``strata_add(project_db, *objs)``
persists any mix of SQLite control models and Strata DTOs through the real Strata
stores and assigns generated ``.id`` values back onto each DTO in-place.
"""
from __future__ import annotations

from typing import Any, Iterable

from amdockvs.models import (
    BindingSite,
    ComplexRecord,
    DescriptorBlockRecord,
    DockingResult,
    FingerprintRecord,
    InteractionsResult,
    LigandActivity,
    LigandPrep,
    MoleculeModel,
    MoleculeRecord,
    MoleculeRepresentation,
    MoleculeSetMember,
    QSARModelMember,
    QSARPrediction,
    ReceptorPrep,
    ScreeningTarget,
)
from amdockvs.project.storage import configure_strata_storage
from amdockvs.project.strata_store import (
    ActivityStore,
    BindingSiteStore,
    ComplexStore,
    DescriptorBlockStore,
    DockingResultStore,
    FingerprintStore,
    InteractionStore,
    LigandPrepStore,
    MoleculeModelStore,
    MoleculeRepresentationStore,
    MoleculeSetStore,
    QSARModelMemberStore,
    QSARPredictionStore,
    ReceptorPrepStore,
    ScreeningTargetStore,
    StrataMoleculeStore,
)


def _ensure_strata(project_db) -> None:
    try:
        configure_strata_storage(project_db)
    except Exception:
        pass


def _dto_dict(obj: Any) -> dict[str, Any]:
    return obj.model_dump(mode="python")


def _first_id(res: Any, fallback: int | None = None) -> int | None:
    if isinstance(res, (list, tuple)) and res:
        return int(res[0])
    return fallback


def strata_add(project_db, *items: Any) -> Any:
    """Persist SQLite control objects and Strata DTOs in order, setting `.id` on each."""
    flat: list[Any] = []
    for item in items:
        if isinstance(item, (list, tuple)):
            flat.extend(item)
        elif item is not None:
            flat.append(item)
    if not flat:
        return []

    _ensure_strata(project_db)

    from itertools import groupby

    for cls, group_iter in groupby(flat, key=type):
        group = list(group_iter)
        if getattr(cls, "__table__", None) is not None:
            with project_db.get_session() as session:
                session.add_all(group)
                session.commit()
                for obj in group:
                    session.refresh(obj)
            continue

        rows = [_dto_dict(obj) for obj in group]
        if cls is MoleculeRecord:
            ids = StrataMoleculeStore(project_db).append_records(rows)
            for obj, rid in zip(group, ids):
                obj.id = int(rid)
        elif cls is BindingSite:
            ids = BindingSiteStore(project_db).upsert(rows)
            for obj, rid in zip(group, ids):
                obj.id = int(rid)
        elif cls is ComplexRecord:
            ids = ComplexStore(project_db).upsert(rows)
            for obj, rid in zip(group, ids):
                obj.id = int(rid)
        elif cls is LigandActivity:
            ids = ActivityStore(project_db).upsert(rows)
            for obj, rid in zip(group, ids):
                obj.id = int(rid)
        elif cls is LigandPrep:
            # A seeded preparation that is ready carries a stand-in PDBQT.
            LigandPrepStore(project_db).upsert([{**r, "pdbqt": b"REMARK seeded\n" if r.get("prepared") else None}
                                                for r in rows])
        elif cls is ReceptorPrep:
            res = ReceptorPrepStore(project_db).upsert(rows)
            if isinstance(res, (list, tuple)):
                for obj, rid in zip(group, res):
                    obj.id = int(rid)
        elif cls is DockingResult:
            ids = DockingResultStore(project_db).upsert(rows)
            for obj, rid in zip(group, ids):
                obj.id = int(rid)
        elif cls is InteractionsResult:
            ids = InteractionStore(project_db).upsert(rows)
            for obj, rid in zip(group, ids):
                obj.id = int(rid)
        elif cls is ScreeningTarget:
            ScreeningTargetStore(project_db).upsert(rows)
        elif cls is MoleculeModel:
            ids = MoleculeModelStore(project_db).upsert(rows)
            for obj, rid in zip(group, ids):
                obj.id = int(rid)
        elif cls is MoleculeRepresentation:
            MoleculeRepresentationStore(project_db).upsert(rows)
        elif cls is FingerprintRecord:
            FingerprintStore(project_db).upsert(rows)
        elif cls is DescriptorBlockRecord:
            DescriptorBlockStore(project_db).upsert(rows)
        elif cls is QSARModelMember:
            QSARModelMemberStore(project_db).upsert(rows)
        elif cls is QSARPrediction:
            QSARPredictionStore(project_db).upsert(rows)
        elif cls is MoleculeSetMember:
            by_set: dict[int, list[int]] = {}
            for obj in group:
                by_set.setdefault(int(obj.set_id), []).append(int(obj.molecule_id))
            mset = MoleculeSetStore(project_db)
            for sid, mids in by_set.items():
                mset.add(sid, mids)
        else:
            raise TypeError(f"strata_add does not support {cls!r}")

    return flat[0] if len(flat) == 1 and not isinstance(items[0], (list, tuple)) else flat


def strata_update_molecule(project_db, molecule_id: int, **fields: Any) -> None:
    """Apply a state overlay update to a single molecule."""
    StrataMoleculeStore(project_db).update([{"id": int(molecule_id), **fields}])


def strata_all_molecules(project_db, *, include_excluded: bool = True) -> list[MoleculeRecord]:
    """Return all live molecules sorted by id."""
    recs = list(StrataMoleculeStore(project_db).iter_records(include_excluded=include_excluded))
    recs.sort(key=lambda m: int(m.id or 0))
    return recs


def seed_structure(project_db, molecule_id: int, data: bytes | str, kind: str = "sdf", *, slot: str = "current") -> None:
    """Give a seeded molecule its ``slot`` structure (`StructureStore`), as an import or a Build writes it."""
    raw = data.encode() if isinstance(data, str) else bytes(data)
    strata_update_molecule(project_db, molecule_id, **{f"{slot}_structure": (raw, kind)})
