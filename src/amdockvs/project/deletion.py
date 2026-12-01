"""Cascade-aware deletion for Strata-only AMDockVS — pure/off-thread-safe (no Qt).

Deleting a molecule drops every dependent row across all Strata stores and releases any
payloads that are no longer referenced anywhere (guarded by ``referenced_strata_payload_ids``).

Each public function is one catalog transaction (``ProjectStore.publish()``): a failure halfway
leaves every collection as it was. Payload release and file removal wait for the commit, so a
rollback never loses data that is still referenced.
"""
from __future__ import annotations

import os
import shutil
from contextlib import suppress
from pathlib import Path
from typing import Any, Callable, Iterable

from amdockvs.core.payloads import PAYLOAD_CACHE, payload_store
from amdockvs.project.transactions import after_commit, transactional
from amdockvs.core.vocab import MoleculeUsageClass
from amdockvs.models import BindingSite
from amdockvs.project.strata_query import StrataScope, strata_query_rows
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
    StrataMoleculeStore,
)


def _ids(values: Iterable[int]) -> set[int]:
    return {int(v) for v in values if v is not None and int(v) > 0}


def release(project_db, payload_ids: Iterable[int]) -> None:
    """Release payloads that no live Strata/SQL row references any more, plus cached files.

    Inside ``atomic`` this waits for the commit: the reference check must see the deletions.
    """
    ids = _ids(payload_ids)
    if not ids or getattr(project_db, "db_path", None) is None:
        return
    after_commit(project_db, lambda: _release_now(project_db, ids))


def _release_now(project_db, ids: set[int]) -> None:
    store = payload_store(project_db)
    store.release(ids)
    cached: dict[int, list[str]] = {}
    with suppress(OSError):
        for entry in os.scandir(Path(project_db.db_path).parent / PAYLOAD_CACHE):
            head = entry.name.split(".", 1)[0]
            if head.isdigit() and int(head) in ids:
                cached.setdefault(int(head), []).append(entry.path)
    for pid in cached.keys() - store.kinds(cached).keys():
        for path in cached[pid]:
            with suppress(OSError):
                os.unlink(path)


@transactional
def delete_results_by_ids(project_db, result_ids: Iterable[int]) -> int:
    """Delete docking results by ID along with their interactions and pose payloads."""
    ids = _ids(result_ids)
    if not ids:
        return 0
    dstore = DockingResultStore(project_db)
    rows = [r for r in dstore.list() if int(r["id"]) in ids]
    if not rows:
        return 0
    poses = _ids(r.get("pose_payload_id") for r in rows)
    deleted_ids = [int(r["id"]) for r in rows]
    if poses:
        InteractionStore(project_db).delete_by_pose_payloads(list(poses))
    dstore.delete(deleted_ids)
    release(project_db, poses)
    return len(deleted_ids)


@transactional
def delete_results_where(project_db, predicate: Any) -> int:
    """Delete docking results matching ``predicate``.

    ``predicate`` may be:
    - a callable ``(row_dict) -> bool``
    - a ``StrataScope`` evaluated against ``amd_docking_results AS main``
    - a raw DuckDB SQL WHERE string (against ``amd_docking_results AS main``)
    - an iterable of integer result IDs
    """
    if callable(predicate):
        rows = DockingResultStore(project_db).list()
        ids = [int(r["id"]) for r in rows if predicate(r)]
        return delete_results_by_ids(project_db, ids)
    if isinstance(predicate, StrataScope):
        sql = f"SELECT main.id FROM amd_docking_results AS main WHERE {predicate.sql}"
        rows = strata_query_rows(
            project_db, sql, predicate.params, tables=("amd_docking_results", *predicate.tables)
        )
        return delete_results_by_ids(project_db, [int(r["id"]) for r in rows])
    if isinstance(predicate, str):
        sql = f"SELECT main.id FROM amd_docking_results AS main WHERE {predicate}"
        rows = strata_query_rows(project_db, sql, tables=("amd_docking_results",))
        return delete_results_by_ids(project_db, [int(r["id"]) for r in rows])
    if isinstance(predicate, Iterable):
        return delete_results_by_ids(project_db, predicate)
    raise TypeError(f"Unsupported delete_results_where predicate: {type(predicate)!r}")


def _prediction_dir(site: BindingSite) -> Path | None:
    if str(site.source or "") != "p2rank":
        return None
    extra = dict(site.extra_data or {})
    run = str(extra.get("run_id") or "").strip()
    if not run:
        return None
    receptor = f"receptor_{int(site.molecule_id)}"
    for key in ("predictions_path", "points_path", "pymol_script_path"):
        value = str(extra.get(key) or "").strip()
        if not value:
            continue
        for parent in Path(value).parents:
            if parent.name == receptor and parent.parent.name == run:
                return parent
    return None


def _referenced_paths(site: BindingSite) -> set[Path]:
    extra = dict(site.extra_data or {})
    return {
        Path(value)
        for value in (
            str(extra.get(key) or "").strip()
            for key in ("predictions_path", "points_path", "pymol_script_path")
        )
        if value
    }


def _project_root(project_db) -> Path | None:
    root = getattr(project_db, "project_dir", None)
    database = getattr(project_db, "db_path", None)
    if root is None and database is not None:
        root = Path(database).parent
    return None if root is None else Path(root).expanduser().resolve()


def _here(root: Path, path: Path) -> Path | None:
    path = Path(path)
    if root == path or root in path.parents:
        return path
    parts = path.parts
    for index in range(1, len(parts) - 1):
        candidate = root.joinpath(*parts[index:])
        if candidate.exists():
            return candidate
    return None


def _drop_unreferenced_predictions(project_db, candidates: set[Path]) -> None:
    if not candidates:
        return
    root = _project_root(project_db)
    if root is None:
        return
    surviving: set[Path] = set()
    for site in BindingSiteStore(project_db).list_records():
        directory = _prediction_dir(site)
        kept = {path.parent for path in _referenced_paths(site)}
        if directory is not None:
            kept.add(directory)
        for path in kept:
            surviving.add(path)
            mine = _here(root, path)
            if mine is not None:
                surviving.add(mine)
    for stored in candidates:
        directory = _here(root, stored)
        if directory is None or root not in directory.parents:
            continue
        if any(directory == kept or directory in kept.parents for kept in surviving):
            continue
        with suppress(OSError):
            shutil.rmtree(directory)
        with suppress(OSError):
            directory.parent.rmdir()


@transactional
def delete_binding_sites(project_db, binding_site_ids: Iterable[int]) -> int:
    """Delete binding sites, clear complex pointers, drop per-site receptor preps and prediction dirs."""
    ids = _ids(binding_site_ids)
    if not ids:
        return 0
    bstore = BindingSiteStore(project_db)
    target_sites = [s for s in bstore.list_records() if s.id is not None and int(s.id) in ids]
    if not target_sites:
        return 0
    candidates: set[Path] = set()
    for site in target_sites:
        directory = _prediction_dir(site)
        if directory is not None:
            candidates.add(directory)
    # Clear ComplexRecord.binding_site_id pointers
    cstore = ComplexStore(project_db)
    affected_complexes = [r for r in cstore.list() if r.get("binding_site_id") in ids]
    if affected_complexes:
        cstore.upsert([{**r, "binding_site_id": None} for r in affected_complexes])
    # Drop per-site receptor preparations & release their payloads
    prep_pids = ReceptorPrepStore(project_db).delete_for_sites(list(ids))
    bstore.delete([int(s.id) for s in target_sites if s.id is not None])
    release(project_db, prep_pids)
    after_commit(project_db, lambda: _drop_unreferenced_predictions(project_db, candidates))
    return len(target_sites)


def _owned_payloads(project_db, ids: set[int], *, structure: bool) -> set[int]:
    held: set[int] = set()
    id_list = sorted(ids)
    for row in MoleculeModelStore(project_db).list(molecule_ids=id_list):
        held.update(filter(None, (row.get("payload_id"), row.get("data_payload_id"))))
    for row in LigandPrepStore(project_db).list(molecule_ids=id_list):
        if row.get("payload_id") is not None:
            held.add(int(row["payload_id"]))
    for row in ReceptorPrepStore(project_db).list(receptor_molecule_ids=id_list):
        held.update(filter(None, (row.get("rigid_payload_id"), row.get("flex_payload_id"))))
    for row in FingerprintStore(project_db).list(molecule_ids=id_list):
        if row.get("payload_id") is not None:
            held.add(int(row["payload_id"]))
    for row in DescriptorBlockStore(project_db).list(molecule_ids=id_list):
        if row.get("payload_id") is not None:
            held.add(int(row["payload_id"]))
    for row in MoleculeRepresentationStore(project_db).list(molecule_ids=id_list):
        if row.get("payload_id") is not None:
            held.add(int(row["payload_id"]))
    if structure:
        for row in StrataMoleculeStore(project_db).iter_molecules(
            include_excluded=True,
            columns=("id", "stored_payload_id", "current_payload_id", "properties_payload_id"),
        ):
            if int(row["id"]) in ids:
                held.update(
                    filter(
                        None,
                        (row.get("stored_payload_id"), row.get("current_payload_id"), row.get("properties_payload_id")),
                    )
                )
        for row in ComplexStore(project_db).list():
            if int(row["receptor_molecule_id"]) in ids or int(row["ligand_molecule_id"]) in ids:
                held.update(
                    filter(None, (row.get("reference_receptor_payload_id"), row.get("reference_ligand_payload_id")))
                )
    return _ids(held)


@transactional
def clear_derived(project_db, molecule_ids: Iterable[int]) -> int:
    """Drop what was computed from the molecules' structure (models, preps, descriptors, FPs,
    docking results, QSAR predictions, representations), releasing orphaned payloads."""
    ids = _ids(molecule_ids)
    if not ids:
        return 0
    id_list = sorted(ids)
    owned = _owned_payloads(project_db, ids, structure=False)
    ReceptorPrepStore(project_db).delete_for_molecules(id_list)
    LigandPrepStore(project_db).delete_for_molecules(id_list)
    DescriptorBlockStore(project_db).delete_for_molecules(id_list)
    FingerprintStore(project_db).delete_for_molecules(id_list)
    MoleculeModelStore(project_db).delete_for_molecules(id_list)
    QSARPredictionStore(project_db).delete_for_molecules(id_list)
    MoleculeRepresentationStore(project_db).delete_for_molecules(id_list)
    results = delete_results_where(
        project_db,
        lambda r: int(r["receptor_molecule_id"]) in ids or int(r["ligand_molecule_id"]) in ids,
    )
    release(project_db, owned)
    return results


@transactional
def clear_ligand_preparations(project_db, molecule_ids: Iterable[int]) -> int:
    """Drop the ligands' docking preparations and release their payloads."""
    ids = _ids(molecule_ids)
    if not ids:
        return 0
    id_list = sorted(ids)
    store = LigandPrepStore(project_db)
    existing = store.list(molecule_ids=id_list)
    if not existing:
        return 0
    held = store.delete_for_molecules(id_list)
    release(project_db, held)
    return len(existing)


def _unshared_reference_ligands(project_db, receptor_ids: set[int]) -> list[int]:
    """Cocrystal references owned only by the receptors being deleted."""
    complexes = ComplexStore(project_db).list()
    if not complexes:
        return []
    mols = StrataMoleculeStore(project_db).get_many(
        [int(c["ligand_molecule_id"]) for c in complexes if int(c["receptor_molecule_id"]) in receptor_ids]
    )
    candidates: set[int] = set()
    for c in complexes:
        if int(c["receptor_molecule_id"]) in receptor_ids and str(c.get("purpose") or "") == "reference":
            lid = int(c["ligand_molecule_id"])
            mol = mols.get(lid)
            if mol is not None and mol.usage_class == MoleculeUsageClass.REFERENCE and not mol.is_receptor:
                candidates.add(lid)
    if not candidates:
        return []
    shared = {
        int(c["ligand_molecule_id"])
        for c in complexes
        if int(c["ligand_molecule_id"]) in candidates and int(c["receptor_molecule_id"]) not in receptor_ids
    }
    return sorted(candidates - shared - receptor_ids)


@transactional
def delete_molecules(project_db, molecule_ids: Iterable[int]) -> int:
    """Delete molecules and all dependent Strata records, unshared references, and payloads."""
    ids = _ids(molecule_ids)
    if not ids:
        return 0
    references = _unshared_reference_ligands(project_db, ids)
    if references:
        delete_molecules(project_db, references)

    mstore = StrataMoleculeStore(project_db)
    present = set(mstore.get_many(list(ids)).keys())
    if not present:
        return 0
    id_list = sorted(present)
    structures = _owned_payloads(project_db, present, structure=True)
    clear_derived(project_db, present)

    ActivityStore(project_db).delete_for_molecules(id_list)
    MoleculeSetStore(project_db).remove_from_all(id_list)
    QSARModelMemberStore(project_db).delete_for_molecules(id_list)

    cstore = ComplexStore(project_db)
    cids = [
        int(r["id"])
        for r in cstore.list()
        if int(r["receptor_molecule_id"]) in present or int(r["ligand_molecule_id"]) in present
    ]
    if cids:
        cstore.delete(cids)

    sites = [int(s["id"]) for s in BindingSiteStore(project_db).list(molecule_ids=id_list)]
    if sites:
        delete_binding_sites(project_db, sites)

    mstore.delete(id_list)
    release(project_db, structures)
    return len(present)


@transactional
def delete_complexes(project_db, complex_ids: Iterable[int]) -> int:
    """Delete complex pairs and their docking results (the molecules themselves are kept)."""
    ids = _ids(complex_ids)
    if not ids:
        return 0
    cstore = ComplexStore(project_db)
    rows = [r for r in cstore.list() if int(r["id"]) in ids]
    if not rows:
        return 0
    pairs: set[tuple[int, int]] = set()
    frozen: set[int] = set()
    for row in rows:
        pairs.add((int(row["receptor_molecule_id"]), int(row["ligand_molecule_id"])))
        frozen.update(filter(None, (row.get("reference_receptor_payload_id"), row.get("reference_ligand_payload_id"))))
    if pairs:
        delete_results_where(
            project_db,
            lambda r: (int(r["receptor_molecule_id"]), int(r["ligand_molecule_id"])) in pairs,
        )
    cstore.delete([int(r["id"]) for r in rows])
    release(project_db, frozen)
    return len(rows)


def delete_docking_results(project_db, result_ids: Iterable[int]) -> int:
    return delete_results_by_ids(project_db, result_ids)


__all__ = [
    "clear_derived",
    "clear_ligand_preparations",
    "delete_binding_sites",
    "delete_complexes",
    "delete_docking_results",
    "delete_molecules",
    "delete_results_by_ids",
    "delete_results_where",
    "release",
]
