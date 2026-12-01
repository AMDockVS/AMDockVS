"""What a sharded screening library holds, for the Project summary.

In a sharded project the library is not in `molecules`, so the row counts read zero. These are
read off the shard inventory instead — never off the shard files, which are only stat'ed for
their size.
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path


@dataclass(frozen=True)
class LibraryStats:
    ligands: int = 0  # records in the active generation
    shards: int = 0
    failed_shards: int = 0  # shards a step could not write: their ligands are missing
    last_step: str = ""  # what produced the active generation ("import", "protonate+generate_3d")
    previous_step: str = ""  # the generation kept for a redo, when there is one
    # engine family -> (shards prepared, ligands prepared, ligands that failed preparation)
    prepared: dict[str, tuple[int, int, int]] = field(default_factory=dict)
    campaigns: int = 0
    receptors_docked: int = 0
    ligands_docked: int = 0  # ligand x receptor pairs scored, over every campaign
    hits: int = 0
    disk_bytes: int = 0  # the whole shards folder: both generations, prepared twins, results


def _folder_bytes(root: Path) -> int:
    total = 0
    for folder, _dirs, files in os.walk(root):
        for name in files:
            try:
                total += os.stat(os.path.join(folder, name)).st_size
            except OSError:
                pass
    return total


def library_stats(project_db, shards_root: str | Path | None = None) -> LibraryStats:
    """Read the inventory of the active generation and what was done with it."""
    from sqlmodel import func, select

    from ms_flow.core.data import catalog
    from ms_flow.core.data.catalog import active_generation_id
    from ms_flow.core.database.project_models import CatalogFile, ShardGeneration
    from ms_flow.strata_layout import for_project

    from amdockvs.molecules.storage import prepared_counts
    from amdockvs.project.strata_store import ScreeningTargetStore

    generation_id = active_generation_id(project_db)
    if generation_id is None:
        return LibraryStats()
    shards = catalog.count(project_db, whole=True)
    ligands = catalog.record_count(project_db, whole=True)
    in_library = (CatalogFile.generation_id == generation_id, CatalogFile.role == catalog.SOURCE)
    with project_db.get_session() as session:
        failed = session.exec(select(func.count(CatalogFile.id)).where(*in_library, CatalogFile.error != "")).one()
        generation = session.get(ShardGeneration, generation_id)
        parent = session.get(ShardGeneration, generation.parent_id) if generation and generation.parent_id else None
    trows = ScreeningTargetStore(project_db).list()
    campaigns = len({int(r["docking_run_id"]) for r in trows})
    receptors = len({int(r["receptor_entity_id"]) for r in trows})
    docked = sum(int(r.get("ligands_done") or 0) for r in trows)
    hits = sum(int(r.get("hits") or 0) for r in trows)
    root = Path(shards_root).resolve() if shards_root else None
    layout = for_project(project_db)
    folders: list[Path] = []
    if root is not None and root.is_dir():
        folders.append(root)
    if layout is not None:
        for role in (catalog.SOURCE, "prepared"):
            folder = layout.root(role)
            if folder is None:
                continue
            # Prepared engines live under data/preparation/library/<engine>/v1 (parent of v1).
            candidate = folder.parent if role == "prepared" else folder
            if candidate.is_dir() and not any(candidate.is_relative_to(existing) for existing in folders):
                folders = [existing for existing in folders if not existing.is_relative_to(candidate)]
                folders.append(candidate)
    disk_bytes = sum(_folder_bytes(folder) for folder in folders)
    return LibraryStats(
        ligands=int(ligands),
        shards=int(shards),
        failed_shards=int(failed),
        last_step=str(generation.step or "") if generation else "",
        previous_step=str(parent.step or "") if parent else "",
        prepared=prepared_counts(project_db),
        campaigns=int(campaigns),
        receptors_docked=int(receptors),
        ligands_docked=int(docked),
        hits=int(hits),
        disk_bytes=disk_bytes,
    )


def format_bytes(size: int) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if size < 1024 or unit == "GB":
            return f"{size:,.0f} {unit}" if unit == "B" else f"{size:,.1f} {unit}"
        size /= 1024
    return f"{size:,.1f} TB"


__all__ = ["LibraryStats", "format_bytes", "library_stats"]
