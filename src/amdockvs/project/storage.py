"""What a project's structure volumes hold, for the storage panel: size on disk, dead bytes
(structures that were deleted and not yet compacted away), a health check and a compaction.
And the upkeep that runs on its own: the fast check when a project opens (it reads the index,
not the bytes) and the compaction when the last job ends, once enough of a volume is dead bytes
(D6 of the volumes plan).

Blocking and Qt-free: the UI runs them with `run_async`.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from ms_flow.core.data import container
from ms_flow.payloads import HEADER, PayloadStore, Report
from ms_flow.strata import compact_deltas, declare_relations

from amdockvs.core.payloads import payload_store
from amdockvs.models.molecules import molecule_indexes_ready
from amdockvs.project.strata_store import MoleculeModelStore

# Share of a sealed volume's bytes that no row covers before copying the rest is worth it.
MIN_DEAD = 0.5


def configure_strata_storage(project_db) -> None:
    """Configure unified Strata collection and payload storage under the project's ``data/`` root."""
    from ms_flow.strata import configure_project
    from amdockvs.models import ensure_control_tables
    from amdockvs.project.strata_store import MOLECULE_COLLECTIONS, RELATIONS, referenced_strata_payload_ids

    ensure_control_tables(project_db)
    declare_relations(project_db, RELATIONS)
    PayloadStore.register_reference_provider(referenced_strata_payload_ids, name="amdockvs")
    PayloadStore.require_reference_provider(project_db, "amdockvs")
    mib = 1 << 20
    # One folder per domain; things of the row store sit directly in it, the sharded library's
    # under its `library/`. New projects only: an existing project keeps the layout it was made with.
    configure_project(
        project_db,
        collections={
            **{name: folder for name, folder in MOLECULE_COLLECTIONS.values()},
            "molecule_models": "molecules/models",
            "molecule_representations": "molecules/representations",
            "binding_sites": "annotations/binding_sites",
            "complexes": "annotations/complexes",
            "ligand_activities": "annotations/activities",
            "fingerprint_records": "properties/fingerprints/index",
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
        payloads={
            "default": ("assets", 64, 8 * mib),
            "receptors": ("molecules/structures/receptors", 4, 2 * mib),
            "molecules": ("molecules/structures/ligands", 256, 4 * mib),
            "references": ("molecules/structures/references", 4, 2 * mib),
            "sequences": ("molecules/sequences", 64, 2 * mib),
            "prepared": ("preparation/structures", 64, 4 * mib),
            "poses": ("docking/poses", 64, 4 * mib),
            "aux": ("assets/models", 16, 4 * mib),
            "properties": ("properties/imported", 32, 4 * mib),
            "fingerprints": ("properties/fingerprints/data", 256, 4 * mib),
            "descriptors": ("properties/descriptors/data", 256, 4 * mib),
            "qsar_models": ("qsar/models", 8, 4 * mib),
        },
        directory="data",
    )


def open_strata_storage(project_db) -> None:
    """Ensure Strata storage configuration is registered for ``project_db`` (no migrations)."""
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
    volumes: int = 0
    legacy_volumes: int = 0
    size: int = 0  # bytes on disk, every volume
    dead_bytes: int = 0  # bytes in sealed volumes that no stored structure covers
    report: Report = field(default_factory=Report)
    rows: int = 0  # values in a declared relation no live parent holds (`deletion.row_orphans`)

    @property
    def healthy(self) -> bool:
        return self.report.ok

    @property
    def leftovers(self) -> int:
        """What Repair clears: payloads and files nothing points to, rows pointing to nothing."""
        report = self.report
        return len(report.unreferenced) + len(report.empty) + len(report.orphans) + len(report.strata_orphans) + self.rows

    def summary(self) -> str:
        """The panel's text: size, dead bytes and what the check found."""
        report = self.report
        text = f"{self.volumes - self.legacy_volumes} Strata container(s)"
        if self.legacy_volumes:
            text += f", {self.legacy_volumes} legacy volume(s)"
        text += f", {_megabytes(self.size)} on disk, {_megabytes(self.dead_bytes)} reclaimable"
        if not report.ok:
            return f"{text}\nUNHEALTHY: {len(report.broken)} unreadable structure(s), {len(report.missing_dicts)} missing dictionaries"
        leftovers = self.leftovers
        return text + (f"\nHealthy; {leftovers} leftover item(s) a repair would clear" if leftovers else "\nHealthy")


def _megabytes(size: int) -> str:
    return f"{size / 1_000_000:.1f} MB"


def storage_stats(store: PayloadStore, full: bool = False, project=None) -> StorageStats:
    """Size and dead bytes of the project's volumes, and the check report behind them (`full`
    reads every structure, not only the volume listing). With `project` (a runtime or a project
    store), the rows a deletion
    left pointing to nothing too (`deletion.row_orphans`: every relation's child column read)."""
    report = store.check(full=full)
    rows = 0
    if project is not None:
        from ms_flow.core.database import resolve_project_store

        from amdockvs.project.deletion import row_orphans

        rows = sum(len(values) for values in row_orphans(resolve_project_store(project)).values())
    from ms_flow.strata_payloads import files as strata_files

    with store.engine.connect() as conn:
        has_volumes = conn.exec_driver_sql(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='ms_volumes'"
        ).first()
        volumes = (
            conn.exec_driver_sql("SELECT id,size FROM ms_volumes WHERE state IN ('active','sealed','trash')").all()
            if has_volumes
            else []
        )
        arrows = strata_files(store, conn)
    size = dead = 0
    for volume_id, recorded in volumes:
        try:
            size += store.path(volume_id).stat().st_size
        except FileNotFoundError:
            continue
        dead += int(report.dead.get(volume_id, 0.0) * max(recorded - HEADER, 0))
    for row in arrows:
        path = store.directory.parent / row.path
        try:
            size += path.stat().st_size + container.index_path(path).stat().st_size
        except FileNotFoundError:
            continue
        dead += int(report.dead.get(row.id, 0.0) * row.size)
    return StorageStats(volumes=len(volumes) + len(arrows), legacy_volumes=len(volumes),
                        size=size, dead_bytes=dead, report=report, rows=rows)


def compact_storage(store: PayloadStore) -> dict:
    """Rewrite the volumes that are mostly dead (and merge small ones); what `compact` reports."""
    return store.compact()


def check_storage(project_db) -> tuple[str, str, str]:
    """(level, title, text) of a fast `check`, for the notification log: `level` is its
    "info" | "warning" | "error". Errors are bytes that cannot be read; warnings are garbage a repair clears."""
    report = payload_store(project_db).check()
    if not report.ok:
        text = f"{len(report.broken)} stored structures cannot be read"
        if report.missing_dicts:
            text += f" and {len(report.missing_dicts)} compression dictionaries are missing"
        return "error", "Project storage is damaged", text + "."
    garbage = len(report.unreferenced) + len(report.empty) + len(report.orphans) + len(report.strata_orphans)
    if garbage:
        return "warning", "Project storage has leftovers", (
            f"{garbage} unused entries (structures no row points to any more) can be cleared: "
            "click the project name in the status bar, then Repair."
        )
    return "info", "Project storage checked", "Nothing to repair."


def repair_if_idle(project_db, *, busy: bool) -> Report:
    """Clear what `check` calls leftovers (unreferenced structures, empty volumes, orphan files) and
    the rows a deletion left pointing to nothing (`deletion.repair_row_orphans`); the new check.
    Never while a job runs: a structure it just wrote has no row pointing to it yet."""
    from amdockvs.project.deletion import repair_row_orphans

    store = payload_store(project_db)
    if busy or not molecule_indexes_ready(project_db):
        raise RuntimeError("Jobs are running; repair once they end.")
    MoleculeModelStore(project_db).prune_superseded()
    repair_row_orphans(project_db)
    return store.repair()


def compact_if_idle(project_db, *, busy: bool, min_dead: float = MIN_DEAD) -> dict | None:
    """Once no job runs: release what no row points to any more (a structure a job replaced, an
    emptied volume, an orphan file), then compact the volumes that are `min_dead` dead or more.
    Returns the stats (`released` structures plus what `compact` reports, `deltas`: the delta
    collections compacted), or None when there was nothing to do. Merging small volumes is left to
    the explicit button: it would run after every job.

    An import's job is terminal before its finalizer rebuilds the deferred `molecules` indexes; a
    check planned without them scans the table once per payload (hours at millions of rows)."""
    store = payload_store(project_db)
    if busy or not molecule_indexes_ready(project_db):
        return None
    MoleculeModelStore(project_db).prune_superseded()
    from amdockvs.project.strata_store import DescriptorBlockStore, LigandPrepStore, StrataMoleculeStore, StructureStore

    deltas = compact_deltas(project_db)
    for table in (StrataMoleculeStore(project_db).state, DescriptorBlockStore(project_db).groups,
                  LigandPrepStore(project_db).groups, StructureStore(project_db).groups):
        # ponytail: a fixed count of writes kept apart; a group is rewritten whole, so not after every small write.
        folded = table.repack([group for group in table.groups if table.deltas(group) > 8])
        deltas += [f"{table.name}:{group}" for group in folded]
    report = store.check()
    released = len(report.unreferenced)
    if released or report.empty or report.orphans or report.strata_orphans:
        report = store.repair(report)
    if any(dead >= min_dead for dead in report.dead.values()):
        return {**store.compact(min_dead, small=0), "released": released, "deltas": deltas}
    if released or deltas:
        return {"released": released, "volumes": 0, "moved": 0, "read_mb": 0.0, "written_mb": 0.0, "deltas": deltas}
    return None


__all__ = [
    "MIN_DEAD",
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
