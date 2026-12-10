"""What a project's stored bytes take, for the storage panel: size on disk, blobs no row holds
any more (`BlobStore.unreferenced`), a health check and a compaction. And the upkeep that runs on
its own: the fast check when a project opens and the collection when the last job ends.

Blocking and Qt-free: the UI runs them with `run_async`.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import batched
from pathlib import Path

from ms_flow.strata import compact_deltas, declare_relations

from amdockvs.core.payloads import payload_store
from amdockvs.models.molecules import molecule_indexes_ready
from amdockvs.project.strata_store import BlobStore, MoleculeModelStore


def configure_strata_storage(project_db) -> None:
    """Configure the project's Strata collections under its ``data/`` root."""
    from ms_flow.strata import configure_project
    from amdockvs.models import ensure_control_tables
    from amdockvs.project.strata_store import MOLECULE_COLLECTIONS, RELATIONS

    ensure_control_tables(project_db)
    declare_relations(project_db, RELATIONS)
    # One folder per domain; things of the row store sit directly in it, the sharded library's
    # under its `library/`. New projects only: an existing project keeps the layout it was made with.
    configure_project(
        project_db,
        collections={
            **{name: folder for name, folder in MOLECULE_COLLECTIONS.values()},
            "molecule_models": "molecules/models",
            "binding_sites": "annotations/binding_sites",
            "complexes": "annotations/complexes",
            "ligand_activities": "annotations/activities",
            "receptor_preps": "preparation/receptors",
            "screening_targets": "docking/targets",
            "docking_results": "docking/results",
            "interaction_results": "docking/interactions",
            "qsar_model_members": "qsar/members",
            "qsar_predictions": "qsar/predictions",
            "source": "library/records",
            "prepared": "preparation/library",
            "summary": "docking/library/summary",
            "payload": "docking/library/poses",
            "properties": "properties/library",
            "prediction": "qsar/library",
            "clustering": "diversity/clustering",
        },
        directory="data",
    )


LAYOUT = "blobs-1"  # bump when stored data changes shape; older projects are re-made, never migrated


def open_strata_storage(project_db) -> None:
    """Register the Strata collections of ``project_db``; a project made by an older layout is refused
    (no migrations: the user re-imports it). A project with no data yet takes the current layout."""
    from ms_flow.core.database import resolve_project_store

    store = resolve_project_store(project_db)
    with store.engine.begin() as conn:
        layout = conn.exec_driver_sql("SELECT value FROM ms_project_meta WHERE key='amdockvs.layout'").scalar()
        if layout != LAYOUT:
            if layout is not None or next(Path(store.db_path).parent.rglob("*.arrows"), None):
                raise ValueError("This project was made by an older AMDockVS and its data is stored another way. "
                                 "Create a new project and re-import its molecules.")
            conn.exec_driver_sql("INSERT INTO ms_project_meta (key, value) VALUES ('amdockvs.layout', ?)", (LAYOUT,))
    configure_strata_storage(project_db)


def content_collection_store(project_db, *, mode: str = "strata", directory: str = "data"):
    """Open a MolSuite ``CollectionStore`` bound to ``project_db`` in any of the 4 supported modes
    (``"sqlite"``, ``"sqlite+volumes"``, ``"ipc"``, or ``"strata"``)."""
    from ms_flow.core.database import resolve_project_store
    from ms_flow.strata import CollectionStore

    store = resolve_project_store(project_db)
    root = Path(store.db_path).parent
    return CollectionStore(root, mode=mode, directory=directory, db=None if mode == "ipc" else store)


@dataclass
class StorageStats:
    files: int = 0
    size: int = 0  # bytes on disk under data/
    unreferenced: int = 0  # blobs no row holds any more
    broken: int = 0  # blobs that could not be read (a full check only)
    rows: int = 0  # values in a declared relation no live parent holds (`deletion.row_orphans`)

    @property
    def healthy(self) -> bool:
        return not self.broken

    @property
    def leftovers(self) -> int:
        """What Repair clears: blobs nothing points to, rows pointing to nothing."""
        return self.unreferenced + self.rows

    def summary(self) -> str:
        """The panel's text: size and what the check found."""
        text = f"{self.files} Strata file(s), {_megabytes(self.size)} on disk"
        if self.broken:
            return f"{text}\nUNHEALTHY: {self.broken} unreadable stored value(s)"
        leftovers = self.leftovers
        return text + (f"\nHealthy; {leftovers} leftover item(s) a repair would clear" if leftovers else "\nHealthy")


def _megabytes(size: int) -> str:
    return f"{size / 1_000_000:.1f} MB"


def storage_stats(store: BlobStore, full: bool = False, project=None) -> StorageStats:
    """Size of the project's Strata files and the blobs no row holds (`full` reads every blob too).
    With `project` (a runtime or a project store), the rows a deletion left pointing to nothing too
    (`deletion.row_orphans`: every relation's child column read)."""
    rows = 0
    if project is not None:
        from ms_flow.core.database import resolve_project_store

        from amdockvs.project.deletion import row_orphans

        rows = sum(len(values) for values in row_orphans(resolve_project_store(project)).values())
    files = list(Path(store.db.db_path).parent.rglob("*.arrows"))  # grouped tables sit beside data/
    broken = 0
    if full:
        for batch in batched(store.ids().ids().tolist(), 512):
            try:
                store.get_many(batch)
            except Exception:  # noqa: BLE001 - a damaged container: count what it holds
                broken += len(batch)
    return StorageStats(files=len(files), size=sum(path.stat().st_size for path in files),
                        unreferenced=len(store.unreferenced()), broken=broken, rows=rows)


def compact_storage(store: BlobStore) -> dict:
    """Fold the blob containers that hold deleted blobs: ``{"tables": [their names]}``."""
    return {"tables": [table.name for table in store.tables.values() if table.deleted() and table.repack()]}


def check_storage(project_db) -> tuple[str, str, str]:
    """(level, title, text) of a fast check, for the notification log: `level` is its
    "info" | "warning"; warnings are blobs no row holds, which a repair clears."""
    garbage = len(payload_store(project_db).unreferenced())
    if garbage:
        return "warning", "Project storage has leftovers", (
            f"{garbage} unused entries (structures no row points to any more) can be cleared: "
            "click the project name in the status bar, then Repair."
        )
    return "info", "Project storage checked", "Nothing to repair."


def repair_if_idle(project_db, *, busy: bool) -> int:
    """Clear the blobs no row holds and the rows a deletion left pointing to nothing
    (`deletion.repair_row_orphans`); how many blobs went. Never while a job runs: a blob it just
    wrote has no row pointing to it yet."""
    from amdockvs.project.deletion import repair_row_orphans

    if busy or not molecule_indexes_ready(project_db):
        raise RuntimeError("Jobs are running; repair once they end.")
    MoleculeModelStore(project_db).prune_superseded()
    repair_row_orphans(project_db)
    return payload_store(project_db).collect()


def compact_if_idle(project_db, *, busy: bool) -> dict | None:
    """Once no job runs: release the blobs no row holds any more (an engine input a new preparation
    replaced) and fold the delta collections and grouped tables with many writes kept apart.
    Returns ``{"released": blobs, "deltas": what was folded}``, or None when there was nothing to do.

    An import's job is terminal before its finalizer rebuilds the deferred `molecules` indexes; a
    check planned without them scans the table once per payload (hours at millions of rows)."""
    if busy or not molecule_indexes_ready(project_db):
        return None
    MoleculeModelStore(project_db).prune_superseded()
    from amdockvs.project.strata_store import DescriptorBlockStore, LigandPrepStore, StrataMoleculeStore, StructureStore

    released = payload_store(project_db).collect()
    deltas = compact_deltas(project_db)
    for table in (StrataMoleculeStore(project_db).state, DescriptorBlockStore(project_db).groups,
                  LigandPrepStore(project_db).groups, StructureStore(project_db).groups,
                  MoleculeModelStore(project_db).bytes, *BlobStore(project_db).tables.values()):
        # ponytail: a fixed count of writes kept apart; a group is rewritten whole, so not after every small write.
        folded = table.repack([group for group in table.groups if table.deltas(group) > 8])
        deltas += [f"{table.name}:{group}" for group in folded]
    return {"released": released, "deltas": deltas} if released or deltas else None


__all__ = [
    "StorageStats",
    "check_storage",
    "compact_if_idle",
    "compact_storage",
    "configure_strata_storage",
    "content_collection_store",
    "open_strata_storage",
    "repair_if_idle",
    "storage_stats",
]
