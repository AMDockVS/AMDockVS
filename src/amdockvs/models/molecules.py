from __future__ import annotations

import json
from datetime import datetime
from typing import Any

from sqlalchemy import Column, Computed, DateTime, Index, Integer, JSON, UniqueConstraint, text
from pydantic import field_validator
from sqlmodel import SQLModel, Field

from amdockvs.models.codes import code_field

from amdockvs.core.constants import (
    TABLE_COLLECTIONS,
    TABLE_IMPORT_BATCHES,
    TABLE_MOLECULE_MODELS,
    TABLE_MOLECULE_REPRESENTATIONS,
    TABLE_MOLECULES,
    TABLE_PAYLOADS,
)
from amdockvs.core.rows import molecule_model_row, molecule_row, sanitize_molecule_extra_data
from amdockvs.core.record_fields import MolecularDescriptors

# Domain vocabulary centralised in amdockvs.core.vocab. Re-exported here so existing
# imports keep working (`from amdockvs.models.molecules import MoleculeType`).
from amdockvs.core.vocab import (
    FileFormat,
    ImportKind,
    ModelSource,
    MoleculeType,
    MoleculeUsageClass,
    ReprType,
)






def _coerce_string_list(value: Any) -> list[str]:
    if isinstance(value, list):
        return [str(item) for item in value if str(item or "").strip()]
    text_value = str(value or "").strip()
    if not text_value:
        return []
    try:
        parsed = json.loads(text_value)
    except json.JSONDecodeError:
        return []
    if not isinstance(parsed, list):
        return []
    return [str(item) for item in parsed if str(item or "").strip()]


class ImportBatch(SQLModel, table=True):
    """One imported file: where its rows or shards came from, and how far the import got.

    `quick_hash` finds a file imported before; `n_records` (records read) against the file's
    record count tells a complete import from a partial one (`io.batches.duplicate_imports`).
    """

    __tablename__ = TABLE_IMPORT_BATCHES

    id: int | None = Field(default=None, primary_key=True)
    source: str = Field(default="")  # download label or URL; the absolute path when local
    quick_hash: str = Field(default="", index=True)
    n_records: int = Field(default=0)
    n_imported: int = Field(default=0)
    format: str = code_field("file_format", FileFormat.UNKNOWN)
    kind: str = code_field("import_kind", ImportKind.ROWS)
    # ponytail: no FK — project_job_index lives in the master db, not in project.db.
    job_id: str = Field(default="")
    source_collection_id: int | None = Field(default=None, foreign_key=f"{TABLE_COLLECTIONS}.id", index=True)
    extra: dict = Field(default_factory=dict, sa_type=JSON)  # import options: context, role, ...
    created_at: datetime = Field(default_factory=datetime.now, sa_type=DateTime)


# ---------------------------------------------------------------------------
# MoleculeRecord
# ---------------------------------------------------------------------------

class MoleculeRecord(SQLModel, MolecularDescriptors):
    """
    Molecule DTO hydrated from Strata typed molecular containers (``molecules:<type>``) +
    live overlays/state. Never backed by a SQLite table.
    """

    __tablename__ = TABLE_MOLECULES

    id: int | None = Field(default=None)

    # Identity (immutable after ingestion)
    name: str = Field(default="")
    molecule_type: str = Field(default=MoleculeType.UNKNOWN)
    import_batch_id: int | None = Field(default=None)
    source_index: int = Field(default=0)  # position in the batch's file

    # Roles
    is_receptor: bool = Field(default=False)
    is_ligand: bool = Field(default=False)

    # Structures (project.strata_store.StructureStore): which ones the molecule has
    has_stored: bool = Field(default=False)
    has_current: bool = Field(default=False)
    properties_payload_id: int | None = Field(default=None)
    # The imported structure when it is held inline (a library import): no payload behind it.
    format: str = Field(default="")
    record: bytes | None = Field(default=None, repr=False)

    # Basic chemical properties
    n_atoms: int = Field(default=0)
    pains_matches: list[str] | None = Field(default_factory=list)
    conformer_count: int = Field(default=0)

    # Fast-check state flags
    has_3d: bool = Field(default=False)
    has_hs: bool = Field(default=False)
    is_minimized: bool = Field(default=False)

    # Global status
    excluded: bool = Field(default=False)
    exclusion_reason: str = Field(default="")
    in_set: bool = Field(default=False)
    usage_class: str = Field(default=MoleculeUsageClass.GENERAL)

    extra_data: dict = Field(default_factory=dict)

    @property
    def ro5_violations(self) -> int | None:
        if self.logp is None or self.hba is None:
            return None
        return (
            int((self.mw or 0) > 500)
            + int(self.logp > 5)
            + int((self.hbd or 0) > 5)
            + int(self.hba > 10)
        )

    @field_validator("extra_data", mode="before")
    @classmethod
    def _coerce_extra_data(cls, value: Any) -> dict[str, Any]:
        return sanitize_molecule_extra_data(value)

    @field_validator("pains_matches", mode="before")
    @classmethod
    def _coerce_pains(cls, value: Any) -> list[str] | None:
        return None if value is None or value == "null" else _coerce_string_list(value)

    build_row = staticmethod(molecule_row)


# Indexes of `molecules` that a bulk import builds once at its end: kept live, a random key
# (a name) turns its appends into random page writes, and the rate falls with the table size.
# ms_flow builds them (`ProjectStore.ensure_indexes`) when an import ends and when a project
# opens, so a project whose import died gets them back. A usage_class index is not partial: SQLite only
# uses a partial index whose WHERE terms the query repeats, and `usage_class = 'reference'`
# does not repeat `usage_class != 'general'`.
#
# With no table stats SQLite takes the index matching the most `=` terms, then the one that
# needs no sort. So a page (ORDER BY id) of any role filter walks ix_molecules_usage_class in
# id order and stops at the page; a ligand count matches all four terms of
# idx_mol_role_scope and reads only that index (~8x fewer pages than the table); a receptor
# query takes idx_mol_receptor (or idx_mol_receptor_id), which ties with usage_class and holds
# only the receptors — without it, finding a handful of receptors walks millions of ligands.
DEFERRED_INDEXES = {
    "ix_molecules_usage_class": "(usage_class)",
    "idx_mol_batch": "(import_batch_id, source_index)",
    "idx_mol_active": "(id) WHERE excluded=0 AND in_set=0",
    "idx_mol_role_scope": "(usage_class, is_ligand, excluded, molecule_type)",
    "idx_mol_receptor": "(usage_class) WHERE is_receptor=1",
    "idx_mol_receptor_id": "(id) WHERE is_receptor=1",  # no usage_class term
    # PayloadStore.release/delete look a payload's referrers up by it (`col = id` implies
    # NOT NULL, so a partial index serves it). It is NULL on most rows.
    "idx_mol_properties_payload": "(properties_payload_id) WHERE properties_payload_id IS NOT NULL",
}
# No query needs them: no lookup by InChIKey, `excluded` is covered by the partial indexes, a
# name search or sort scans (~0.5 s a page at 3.85M rows, run async); the payload ones were
# replaced by partial ones (`CREATE INDEX IF NOT EXISTS` never rebuilds a changed definition).
RETIRED_INDEXES = (
    "ix_molecules_inchikey",
    "ix_molecules_excluded",
    "ix_molecules_name",
    "ix_molecules_current_payload_id",
    "ix_molecules_properties_payload_id",
    "ix_molecules_stored_payload_id",
    "idx_mol_current_payload",
)


def _has_molecules_table(store) -> bool:
    with store.engine.connect() as conn:
        return bool(
            conn.exec_driver_sql(
                "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (TABLE_MOLECULES,)
            ).first()
        )


def ensure_molecule_indexes(project) -> None:
    """Build the deferred indexes that are missing and drop the retired ones (older projects)."""
    store = _store(project)
    if not _has_molecules_table(store):
        return
    store.ensure_indexes(TABLE_MOLECULES, DEFERRED_INDEXES, retired=RETIRED_INDEXES)


def molecule_indexes_ready(project) -> bool:
    """False while an import's deferred indexes are dropped or still building (uncommitted)."""
    store = _store(project)
    if not _has_molecules_table(store):
        return True
    return store.indexes_ready(TABLE_MOLECULES, DEFERRED_INDEXES)


def drop_deferred_indexes(project) -> None:
    _store(project).drop_indexes(DEFERRED_INDEXES)


def _store(project):
    from ms_flow.core.database import resolve_project_store

    return resolve_project_store(project)


# ---------------------------------------------------------------------------
# MoleculeRepresentation
# ---------------------------------------------------------------------------

class MoleculeRepresentation(SQLModel):
    """1-D string representation DTO backed by Strata ``molecule_representations``."""

    __tablename__ = TABLE_MOLECULE_REPRESENTATIONS

    molecule_id: int = Field()
    repr_type: str = Field()
    value: str = Field(default="")

    @classmethod
    def build_rows(
            cls,
            molecule_id: int,
            representations: dict[str, str],
    ) -> list[dict[str, Any]]:
        return [
            {"molecule_id": molecule_id, "repr_type": rtype, "value": value}
            for rtype, value in representations.items()
            if value
        ]


# ---------------------------------------------------------------------------
# MoleculeModel  (conformers / structural models)
# ---------------------------------------------------------------------------

class MoleculeModel(SQLModel):
    """Structural model / conformer DTO backed by Strata ``molecule_models``."""

    __tablename__ = TABLE_MOLECULE_MODELS

    id: int | None = Field(default=None)
    molecule_id: int = Field()
    source: str = Field(default=ModelSource.IMPORTED)
    build: int | None = Field(default=None)  # shared by the rows of one Build (`prune_superseded`)
    slot: str | None = Field(default=None)  # the molecule structure it is; None: bytes of its own
    kind: str | None = Field(default=None)  # the format of its own bytes

    build_row = staticmethod(molecule_model_row)
