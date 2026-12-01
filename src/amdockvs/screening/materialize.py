"""Bringing hits back into the project: threshold AND cap, whichever binds first.

A campaign scores millions of molecules and the project database is supposed to end up holding
the handful that matter. The threshold is the science ("keep everything under -8.5"); the cap is
what makes the campaign *end* — a generous receptor or a biased library hits the threshold on
half the library, and without a ceiling the run quietly writes millions of rows at hour 30 with
nobody watching.

The gate is pure and incremental: hits are promoted as they come back, not accumulated and
sorted at the end. Nothing here holds a result set.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Iterable, Mapping

from amdockvs.core.payloads import payload_store
from amdockvs.core.record_fields import BASIC_DESCRIPTOR_FIELDS
from amdockvs.models import DockingResult, MoleculeModel
from amdockvs.core.vocab import ModelSource, MoleculeType, ReprType
from amdockvs.project.deletion import release
from amdockvs.project.transactions import transactional
from amdockvs.project.strata_query import strata_query_rows
from amdockvs.project.strata_store import (
    DockingResultStore,
    MoleculeModelStore,
    MoleculeRepresentationStore,
    StrataMoleculeStore,
)

PAYLOAD_LIGHT = "light"
PAYLOAD_FULL = "full"

# What a light payload keeps: the pose geometry and the score (unrecomputable) plus the SMILES
# (recomputes everything else). Descriptors, conformers and prepared files are ~60 bytes of
# identity away from being regenerated locally, so they only travel in `full`.
LIGHT_FIELDS = (
    "name", "import_batch_id", "source_index", "smiles", "docking_run_id", "score", "score_type",
    "pose", "pose_rank", "receptor_molecule_id", "binding_site_id", "extra",
)

# Descriptor columns a `full` payload may carry straight into the molecule row.
DESCRIPTOR_FIELDS = (*(field for field in BASIC_DESCRIPTOR_FIELDS if field != "fragment_count"), "n_atoms")


def _resolve_db(db_or_session):
    if hasattr(db_or_session, "db_path") or hasattr(db_or_session, "engine"):
        return db_or_session
    bind = getattr(db_or_session, "get_bind", None)
    if callable(bind):
        engine = bind()
        db_path = getattr(getattr(engine, "url", None), "database", None)
        if db_path:
            from ms_flow.core.database.project import ProjectStore

            return ProjectStore.open_cached(db_path)
    return db_or_session


@dataclass
class HitGate:
    """Threshold AND cap, whichever binds first. Stateful on purpose: it counts."""

    cap: int
    threshold: float | None = None
    metric: str = "score"
    op: str = "<="  # docking scores: lower is better
    kept: int = 0

    def __post_init__(self) -> None:
        if int(self.cap) <= 0:
            raise ValueError(
                "HitGate requires a positive cap. The threshold is the scientific criterion; "
                "the cap is what makes the campaign terminate."
            )
        if self.op not in ("<=", ">="):
            raise ValueError(f"HitGate.op must be '<=' or '>=', got {self.op!r}.")

    @property
    def full(self) -> bool:
        return self.kept >= int(self.cap)

    def passes(self, row: Mapping[str, Any]) -> bool:
        if self.threshold is None:
            return True
        value = row.get(self.metric)
        if value is None:
            return False
        return float(value) <= float(self.threshold) if self.op == "<=" else float(value) >= float(self.threshold)

    def take(self, rows: Iterable[Mapping[str, Any]]) -> list[dict[str, Any]]:
        """The rows that get materialized, never more than `cap` over the gate's lifetime."""
        kept: list[dict[str, Any]] = []
        for row in rows:
            if self.full:
                break
            if not self.passes(row):
                continue
            kept.append(dict(row))
            self.kept += 1
        return kept


def _source_key(record):
    return record.get("import_batch_id"), int(record.get("source_index") or 0)


def promoted_by_source(project_db, keys: Iterable[tuple[int | None, int]]) -> dict[tuple[int | None, int], int]:
    db = _resolve_db(project_db)
    by_batch: dict[int, set[int]] = {}
    for batch, index in keys:
        if batch is not None:
            by_batch.setdefault(int(batch), set()).add(int(index))
    if not by_batch:
        return {}
    batch_list = ", ".join(str(b) for b in sorted(by_batch))
    rows = strata_query_rows(
        db,
        f"SELECT id, import_batch_id, source_index FROM amd_molecules "
        f"WHERE is_ligand IS TRUE AND import_batch_id IN ({batch_list})",
        tables=("amd_molecules",),
    )
    found: dict[tuple[int | None, int], int] = {}
    for row in rows:
        batch = int(row["import_batch_id"])
        idx = int(row["source_index"] or 0)
        if idx in by_batch.get(batch, ()):
            found[(batch, idx)] = int(row["id"])
    return found


def _build_promoted_row(record, structure_id, *, payload=PAYLOAD_LIGHT) -> dict[str, Any]:
    batch, index = _source_key(record)
    row: dict[str, Any] = dict(
        name=str(record.get("name") or ""),
        molecule_type=MoleculeType.SMALL_MOLECULE,
        import_batch_id=batch,
        source_index=index,
        is_ligand=True,
        stored_payload_id=structure_id,
    )
    if payload == PAYLOAD_FULL:
        row.update({key: record[key] for key in DESCRIPTOR_FIELDS if record.get(key) is not None})
    return row


@transactional
def ingest_hits(
    project_db,
    hits: Iterable[Mapping[str, Any]],
    *,
    gate: HitGate,
    payload: str = PAYLOAD_LIGHT,
    reuse_existing: bool = False,
) -> list[dict[str, Any]]:
    """Promote hits into Strata molecules + docking_results, gated."""
    if payload not in (PAYLOAD_LIGHT, PAYLOAD_FULL):
        raise ValueError(f"payload must be '{PAYLOAD_LIGHT}' or '{PAYLOAD_FULL}', got {payload!r}.")
    materialized: list[dict[str, Any]] = []
    selected = gate.take(hits)
    if not selected:
        return materialized
    store = payload_store(project_db)
    mol_store = StrataMoleculeStore(project_db)
    rep_store = MoleculeRepresentationStore(project_db)
    model_store = MoleculeModelStore(project_db)
    res_store = DockingResultStore(project_db)

    replaced: list[int] = []
    with project_db.get_session() as session:
        posed = [hit for hit in selected if hit.get("pose") is not None]
        pose_ids = dict(zip(map(id, posed), store.put(session, [hit["pose"] for hit in posed])))
        extra_model_ids: dict[int, list[int]] = {}
        if payload == PAYLOAD_FULL:
            for hit in selected:
                models = list(hit.get("models") or ())
                if models:
                    extra_model_ids[id(hit)] = list(store.put(session, models))
        session.commit()

    molecules_by_source = promoted_by_source(project_db, map(_source_key, selected)) if reuse_existing else {}

    # 1. Insert any newly promoted molecules in one Strata batch
    new_mol_rows: list[dict[str, Any]] = []
    new_mol_keys: list[tuple[Any, Mapping[str, Any]]] = []
    for hit in selected:
        source_key = _source_key(hit)
        if source_key not in molecules_by_source:
            pose_id = pose_ids.get(id(hit))
            new_mol_rows.append(_build_promoted_row(hit, pose_id, payload=payload))
            new_mol_keys.append((source_key, hit))
            if reuse_existing:
                molecules_by_source[source_key] = -len(new_mol_rows)  # sentinel

    assigned_ids: list[int] = mol_store.append_records(new_mol_rows) if new_mol_rows else []
    rep_rows: list[dict[str, Any]] = []
    for idx_pos, ((source_key, hit), mol_id) in enumerate(zip(new_mol_keys, assigned_ids)):
        if reuse_existing:
            molecules_by_source[source_key] = int(mol_id)
        if hit.get("smiles"):
            rep_rows.append({
                "molecule_id": int(mol_id),
                "repr_type": ReprType.SMILES_ISOMERIC,
                "value": str(hit["smiles"]),
            })
    if rep_rows:
        rep_store.upsert(rep_rows)

    # Map existing docking results if reuse_existing is requested
    existing_res_by_key: dict[tuple[int, int, int | None, int, int], dict[str, Any]] = {}
    if reuse_existing:
        run_ids = sorted({int(hit["docking_run_id"]) for hit in selected if hit.get("docking_run_id") is not None})
        if run_ids:
            for existing in res_store.list(docking_run_ids=run_ids):
                ekey = (
                    int(existing["docking_run_id"]),
                    int(existing["receptor_molecule_id"]),
                    existing.get("binding_site_id"),
                    int(existing["ligand_molecule_id"]),
                    int(existing.get("pose_rank") or 1),
                )
                existing_res_by_key[ekey] = existing

    res_upserts: list[dict[str, Any]] = []
    model_upserts: list[dict[str, Any]] = []
    new_iter = iter(assigned_ids)
    for hit in selected:
        pose_id = pose_ids.get(id(hit))
        source_key = _source_key(hit)
        molecule_id = molecules_by_source[source_key] if reuse_existing else int(next(new_iter))
        result_row = DockingResult.build_row(**{
            **hit,
            "ligand_molecule_id": molecule_id,
            "pose_payload_id": pose_id,
            "receptor_molecule_id": int(hit.get("receptor_molecule_id") or 0),
            "pose_rank": int(hit.get("pose_rank") or 1),
        })
        if reuse_existing:
            ekey = (
                int(result_row["docking_run_id"]),
                int(result_row["receptor_molecule_id"]),
                result_row.get("binding_site_id"),
                int(molecule_id),
                int(result_row.get("pose_rank") or 1),
            )
            prev = existing_res_by_key.get(ekey)
            if prev is not None:
                result_row["id"] = int(prev["id"])
                if prev.get("pose_payload_id") not in (None, pose_id):
                    replaced.append(int(prev["pose_payload_id"]))
        res_upserts.append(result_row)
        if payload == PAYLOAD_FULL:
            for model_id in extra_model_ids.get(id(hit), ()):
                model_upserts.append(
                    MoleculeModel.build_row(
                        molecule_id=molecule_id,
                        payload_id=model_id,
                        source=ModelSource.IMPORTED,
                    )
                )
        materialized.append({**hit, "molecule_id": molecule_id, "pose_payload_id": pose_id})

    if res_upserts:
        res_store.upsert(res_upserts)
    if model_upserts:
        model_store.upsert(model_upserts)
    if replaced:
        release(project_db, replaced)  # after the commit
    return materialized


@transactional
def promote_records(project_db, records: Iterable[Mapping[str, Any]]) -> dict[tuple[int | None, int], int]:
    """Library records into Strata `molecules` rows and nothing else."""
    pending = {_source_key(record): record for record in records}
    if not pending:
        return {}
    promoted = promoted_by_source(project_db, pending)
    new = [(key, record) for key, record in pending.items() if key not in promoted]
    if not new:
        return promoted
    with project_db.get_session() as session:
        structure_ids = list(payload_store(project_db).put(session, [record["structure"] for _key, record in new]))
        session.commit()
    mol_rows = [
        _build_promoted_row(record, structure_id)
        for (_key, record), structure_id in zip(new, structure_ids)
    ]
    new_ids = StrataMoleculeStore(project_db).append_records(mol_rows)
    rep_rows: list[dict[str, Any]] = []
    for (key, record), mol_id in zip(new, new_ids):
        promoted[key] = int(mol_id)
        if record.get("smiles"):
            rep_rows.append({
                "molecule_id": int(mol_id),
                "repr_type": ReprType.SMILES_ISOMERIC,
                "value": str(record["smiles"]),
            })
    if rep_rows:
        MoleculeRepresentationStore(project_db).upsert(rep_rows)
    return promoted


__all__ = [
    "DESCRIPTOR_FIELDS",
    "HitGate",
    "LIGHT_FIELDS",
    "PAYLOAD_FULL",
    "PAYLOAD_LIGHT",
    "ingest_hits",
    "promote_records",
    "promoted_by_source",
]
