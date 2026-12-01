"""Job feeds for catalog entities and the screening collection in a Strata project.

Entity jobs resolve references, sets and results through the SQLite catalog. The structures
they refer to are IPC payloads. Screening jobs take whole IPC shards from the active generation.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Iterator

from ms_flow.core.data import catalog
from ms_flow.core.data.catalog import active_generation_id, create_generation, shard_spec
from ms_flow.core.data.exclusions import active_exclusions, exclude
from ms_flow.query import QuerySpec, db_count

from amdockvs.core.constants import TABLE_MOLECULES
from amdockvs.core.vocab import MoleculeType, MoleculeUsageClass


def shard_generation_progress(project_db, generation_id: int) -> tuple[int, int]:
    """(ligands written into `generation_id`, ligands of the library it rewrites).

    While the step runs the active generation is still its parent; once it switches, both are
    the new one, so a finished step reads done == total.
    """
    return (catalog.record_count(project_db, shard_spec(generation_id=int(generation_id)), whole=True),
            catalog.record_count(project_db, whole=True))


def shard_scope_spec() -> QuerySpec:
    """Every shard; reads pin it to the active generation (`ms_flow.core.data.catalog`)."""
    return shard_spec()


class ShardStore:
    """Stream the active screening collection's IPC shards."""

    def __init__(self, project_db):
        self.project_db = project_db

    def iter_rows(
        self, spec: QuerySpec | None = None, *, batch_size: int = 1, whole: bool = False
    ) -> Iterator[dict[str, Any]]:
        """Shards, one row each, as ms_flow's catalog gives them: on the active generation and
        minus the active exclusions (a partial shard carries `record_ids`). `whole`: every
        record, for the steps that transform rather than select (preparation, chemistry)."""
        return catalog.shards(self.project_db, spec, whole=whole, page_size=batch_size)

    def count(self, spec: QuerySpec | None = None, *, whole: bool = False) -> int:
        """How many shards `iter_rows` yields — this is what a run declares as its work."""
        return catalog.count(self.project_db, spec, whole=whole)

    def exclude(self, keys, *, reason: str = "", producer_job_id: str = "") -> int | None:
        """Leave records out by `io.shards.shard_key`, without touching a shard: the cut is a
        sidecar ms_flow keeps. Its artifact id (to undo it), None when nothing was cut."""
        from amdockvs.io.shards import split_shard_key

        by_batch: dict[int, list[int]] = {}
        for key in keys:
            batch, record_id = split_shard_key(key)
            by_batch.setdefault(int(batch), []).append(int(record_id))
        return exclude(self.project_db, by_batch, reason=reason, producer_job_id=producer_job_id, ipc_sidecar=True)

    def record_count(self, spec: QuerySpec | None = None, *, whole: bool = False) -> int:
        """How many molecules those shards hold, without opening a single file."""
        return catalog.record_count(self.project_db, spec, whole=whole)


def has_shards(project_db, *, include_pending: bool = False) -> bool:
    """Does the project hold a library, including one whose import has just been queued?"""
    return catalog.has_files(project_db) or (include_pending and active_generation_id(project_db) is not None)


# Beside the input, in a folder named after the family: a campaign's stages read as a chain of folders.
PREPARED_DIR = "prepared_{engine}"


def prepared_role(family: str) -> str:
    """The catalog role of a family's prepared files (ms_flow derived files: same ids, ``origin``
    = the source shard). The catalog row is the state: no table of its own."""
    return f"prepared:{str(family or '').strip().lower()}"


def prepared_dir(shard_path: str | Path, family: str) -> Path:
    return Path(shard_path).parent / PREPARED_DIR.format(engine=str(family or "").strip().lower())


def iter_prepared_shards(project_db, *, engine: str, unprepared: bool = False) -> Iterator[dict[str, Any]]:
    """Prepared shards minus the active exclusions (see `ShardStore.iter_rows`)."""
    return active_exclusions(project_db).narrow(_prepared_shards(project_db, engine=engine, unprepared=unprepared))


def _prepared_shards(project_db, *, engine: str, unprepared: bool = False) -> Iterator[dict[str, Any]]:
    """The library's shards, each with its newest prepared copy of one family: ``prepared_path``
    and ``prepared_shard`` (its number in that file). With `unprepared`, the others come too, with
    an empty ``prepared_path`` and the count of the shard itself.
    ponytail: one dict entry per prepared shard (4k per 1M records)."""
    from amdockvs.io.batches import library_names
    from amdockvs.io.shards import shard_number

    made = {int(row["origin"]): row for row in catalog.derived(project_db, prepared_role(engine), whole=True)}
    libraries = library_names(project_db)
    # Scoped like every other shard read: the parent generation is still in the table, but it is
    # not the library any more.
    for shard in catalog.shards(project_db, whole=True):
        row = {
            "id": int(shard["id"]),
            "file_id": int(shard["file_id"]),
            "generation_id": shard["generation_id"],
            "scope": shard["scope"],
            "library": libraries.get(shard["scope"], "library"),
            "shard_index": int(shard["shard_index"]),
            "path": shard["path"],
            "shard": shard_number(shard),
            "base_id": shard["base_id"],
            "slot_count": shard["slot_count"],
        }
        twin = made.get(int(shard["id"]))
        if twin is not None:
            # the prepared copy has the source's range; its own bitmap says which ids it could make.
            # ponytail: past ms_flow PRESENT_SLOTS (65536; shards hold 256) narrow would read the
            # library shard's ids instead; pass the prepared path then.
            yield {**row, "prepared_path": str(twin["path"]), "prepared_shard": shard_number(twin),
                   "n_records": int(twin["n_records"]), "n_failed": int(twin["n_dropped"]),
                   "present": twin.get("present")}
        elif unprepared:
            yield {**row, "prepared_path": "", "prepared_shard": None, "n_records": int(shard["n_records"]),
                   "present": shard.get("present")}


def _prepared_roles(project_db) -> list[str]:
    from sqlmodel import select

    from ms_flow.core.database.project_models import CatalogFile

    with project_db.get_session() as session:
        return list(session.exec(select(CatalogFile.role).where(CatalogFile.role.like("prepared:%")).distinct()).all())


def prepared_counts(project_db, spec: QuerySpec | None = None) -> dict[str, tuple[int, int, int]]:
    """family -> (prepared shards, prepared records, failed records) over the library shards of
    `spec` (None = the active library), each read from its newest prepared copy."""
    counts = {}
    for role in _prepared_roles(project_db):
        made = list(catalog.derived(project_db, role, spec, whole=True))
        if made:
            counts[role.split(":", 1)[1]] = (len(made), sum(int(r["n_records"]) for r in made),
                                             sum(int(r["n_dropped"]) for r in made))
    return counts


def prepared_failures(project_db, spec: QuerySpec | None = None) -> dict[str, int]:
    """reason -> how many records of the library shards of `spec` a preparation dropped (the
    dropped rows of their newest prepared copies)."""
    from collections import Counter

    from ms_flow.core.data.shard import read_dropped

    from amdockvs.io.shards import shard_number

    tally: Counter = Counter()
    for role in _prepared_roles(project_db):
        for row in catalog.derived(project_db, role, spec, whole=True):
            if row["n_dropped"]:
                tally.update(reason for _id, reason in read_dropped(row["path"], shard_number(row)))
    return dict(tally)


def prepared_shard_record_count(project_db, *, engine: str) -> int:
    """Molecules in readable prepared artifacts, without opening a shard."""
    return sum(int(row.get("n_records") or 0) for row in iter_prepared_shards(project_db, engine=engine))


# The screening library: general-purpose small molecules in ligand role. Receptors, reference
# ligands (cocrystals) and QSAR training sets are *not* this — they are curated rows and they
# coexist with a sharded library without ambiguity.
GENERAL_LIGAND_FILTERS = {
    "is_ligand": True,
    "usage_class": MoleculeUsageClass.GENERAL,
    "molecule_type": MoleculeType.SMALL_MOLECULE,
}

def general_ligand_count(project_db) -> int:
    """How many screening ligands are in the project's Strata molecule containers."""
    from amdockvs.project.strata_query import strata_count

    return strata_count(
        project_db,
        QuerySpec(table=TABLE_MOLECULES, fields=("id",), filters=dict(GENERAL_LIGAND_FILTERS)),
    )


def has_ligand_rows(project_db) -> bool:
    """Is any live ligand present in the Strata molecule containers?"""
    return _has_row(project_db, "is_ligand")


def has_receptor_rows(project_db) -> bool:
    """Is any live receptor present in the Strata molecule containers?"""
    return _has_row(project_db, "is_receptor")


def _has_row(project_db, role: str) -> bool:
    from amdockvs.project.strata_store import (
        MOLECULE_COLLECTIONS,
        ROLE_LIGAND,
        ROLE_RECEPTOR,
        StrataMoleculeStore,
    )

    mask = ROLE_LIGAND if role == "is_ligand" else ROLE_RECEPTOR
    # O(1) container-level bitmask check first
    has_candidate = False
    for col_name, _ in MOLECULE_COLLECTIONS.values():
        ver = catalog.active_version_id(project_db, col_name)
        if ver is None:
            continue
        if any(
            True
            for _ in catalog.files(
                project_db,
                catalog.shard_spec(role=col_name, generation_id=ver),
                role_mask_any=mask,
            )
        ):
            has_candidate = True
            break
    if not has_candidate:
        return False
    return next(
        StrataMoleculeStore(project_db).iter_molecules(
            role_mask_any=mask, include_excluded=False, columns=("id",)
        ),
        None,
    ) is not None


__all__ = [
    "active_generation_id",
    "create_generation",
    "ShardStore",
    "GENERAL_LIGAND_FILTERS",
    "general_ligand_count",
    "has_shards",
    "shard_generation_progress",
    "has_ligand_rows",
    "has_receptor_rows",
    "PREPARED_DIR",
    "iter_prepared_shards",
    "prepared_counts",
    "prepared_failures",
    "prepared_dir",
    "prepared_role",
    "prepared_shard_record_count",
    "shard_scope_spec",
]
