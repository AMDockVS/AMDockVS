from __future__ import annotations

from typing import Any, Iterator, Mapping, Sequence

from ms_flow.query import QuerySpec

from amdockvs.core.constants import TABLE_MOLECULES
from amdockvs.core.vocab import ReprType
from amdockvs.project.sets import molecule_set_spec
from amdockvs.project.strata_query import strata_pages
from amdockvs.project.strata_store import MoleculeRepresentationStore


_ROW_FIELDS = (
    "id", "stored_payload_id", "current_payload_id", "extra_data", "has_3d",
)


def scope_spec(
    *,
    role_flag: str,
    molecule_set_id: int | None = None,
    filters: Mapping[str, Any] | None = None,
    fields: tuple[str, ...] = _ROW_FIELDS,
    require_structure: bool = True,
) -> QuerySpec:
    scope_filters = dict(filters or {})
    limit = scope_filters.pop("_limit", None)
    scope_filters.setdefault("excluded", False)
    resolved_filters: dict[str, Any] = (
        {"stored_payload_id__is_not_null": True} if require_structure else {}
    )
    if "molecule_type" not in scope_filters:
        resolved_filters[role_flag] = True
    resolved_filters.update(scope_filters)
    if molecule_set_id is not None:
        resolved_filters["id__in_subquery"] = molecule_set_spec(int(molecule_set_id))
    return QuerySpec(
        table=TABLE_MOLECULES,
        fields=tuple(fields),
        filters=resolved_filters,
        limit=None if limit is None else int(limit),
    )


def iter_ligand_rows(
    project_db,
    *,
    ligand_set_id: int | None = None,
    filters: Mapping[str, Any] | None = None,
    fields: tuple[str, ...] = _ROW_FIELDS,
    batch_size: int = 128,
) -> Iterator[dict[str, Any]]:
    yield from strata_pages(
        project_db,
        # A ligand with no payload holds its imported structure inline (`record`): no payload gate.
        scope_spec(role_flag="is_ligand", molecule_set_id=ligand_set_id, filters=filters, fields=fields,
                   require_structure=False),
        page_size=max(1, int(batch_size)),
    )


def iter_receptor_rows(
    project_db,
    *,
    receptor_set_id: int | None = None,
    filters: Mapping[str, Any] | None = None,
    fields: tuple[str, ...] = _ROW_FIELDS,
    batch_size: int = 32,
) -> Iterator[dict[str, Any]]:
    yield from strata_pages(
        project_db,
        scope_spec(role_flag="is_receptor", molecule_set_id=receptor_set_id, filters=filters, fields=fields),
        page_size=max(1, int(batch_size)),
    )


def sequences_by_molecule_ids(project_db, molecule_ids: Sequence[int]) -> dict[int, str]:
    normalized_ids = sorted({int(item) for item in molecule_ids if int(item) > 0})
    if not normalized_ids:
        return {}
    rows = MoleculeRepresentationStore(project_db).list(
        molecule_ids=normalized_ids, repr_type=ReprType.SEQUENCE_AA
    )
    identifiers = [int(r["payload_id"]) for r in rows if r.get("payload_id") is not None]
    payloads = project_db.payloads.get_many(identifiers) if identifiers else {}
    return {
        int(r["molecule_id"]): payloads[int(r["payload_id"])].decode()
        if r.get("payload_id") is not None
        else str(r.get("value") or "")
        for r in rows
    }


__all__ = [
    "iter_ligand_rows",
    "iter_receptor_rows",
    "scope_spec",
    "sequences_by_molecule_ids",
]
