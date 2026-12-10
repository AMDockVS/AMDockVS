"""Cascade-aware deletion for Strata-only AMDockVS — pure/off-thread-safe (no Qt).

What a deletion drops in the other stores is the declared ``RELATIONS`` (ms_flow
``cascade_delete``); this module adds the payloads, prediction folders and molecule sets.
Payloads are released only when nothing references them (``referenced_strata_payload_ids``).

Each public function is one catalog transaction (``ProjectStore.publish()``): a failure halfway
leaves every collection as it was. Payload release and file removal wait for the commit, so a
rollback never loses data that is still referenced.
"""
from __future__ import annotations

import os
import shutil
from contextlib import suppress
from pathlib import Path
from typing import Any, Iterable

import pyarrow as pa
from ms_flow.strata import cascade_delete, orphans, relations

from amdockvs.core.payloads import PAYLOAD_CACHE, payload_store
from amdockvs.project.transactions import after_commit, transactional
from amdockvs.core.vocab import MoleculeUsageClass
from amdockvs.models import BindingSite
from amdockvs.project.strata_query import StrataScope, strata_query_rows
from amdockvs.project.strata_store import (
    DERIVED_COLLECTIONS,
    MOLECULES,
    PAYLOAD_COLUMNS,
    BindingSiteStore,
    ComplexStore,
    DescriptorBlockStore,
    FingerprintStore,
    MoleculeRepresentationStore,
    DockingResultStore,
    LigandPrepStore,
    MoleculeModelStore,
    StructureStore,
    MoleculeSetStore,
    StrataMoleculeStore,
)


def _ids(values: Iterable[int]) -> set[int]:
    return {int(v) for v in values if v is not None and int(v) > 0}


def _released(removed: dict[str, pa.Table]) -> set[int]:
    """The payloads the removed rows owned."""
    held: set[int] = set()
    for name, table in removed.items():
        for column in PAYLOAD_COLUMNS.get(name, ()):
            held.update(table[column].drop_null().to_pylist())
    return _ids(held)


def _drop_model_bytes(project_db, removed: dict[str, pa.Table]) -> None:
    """Model bytes live outside the delta the cascade went through (`MoleculeModelStore.bytes`)."""
    models = removed.get("molecule_models")
    if models is not None and models.num_rows:
        MoleculeModelStore(project_db).drop_bytes(models["id"].to_pylist())


def _site_dirs(rows: pa.Table | None) -> set[Path]:
    """The P2Rank prediction folders of removed binding-site rows."""
    if rows is None:
        return set()
    return {d for d in (_prediction_dir(BindingSiteStore.to_record(r)) for r in rows.to_pylist()) if d is not None}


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
    rows = dstore.delta.read_latest(filters={"id": sorted(ids)})
    if not rows.num_rows:
        return 0
    cascade_delete(project_db, "docking_results", rows)
    dstore.delete(rows["id"].to_pylist())
    release(project_db, _released({"docking_results": rows}))
    return rows.num_rows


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
    rows = bstore.delta.read_latest(filters={"id": sorted(ids)})
    if not rows.num_rows:
        return 0
    removed = cascade_delete(project_db, "binding_sites", rows)  # per-site preps; complexes lose the pointer
    bstore.delete(rows["id"].to_pylist())
    release(project_db, _released(removed))
    candidates = _site_dirs(rows)
    after_commit(project_db, lambda: _drop_unreferenced_predictions(project_db, candidates))
    return rows.num_rows


@transactional
def clear_derived(project_db, molecule_ids: Iterable[int]) -> int:
    """Drop what was computed from the molecules' structure (models, preps, descriptors, FPs,
    docking results, QSAR predictions, representations), releasing orphaned payloads."""
    ids = _ids(molecule_ids)
    if not ids:
        return 0
    removed = cascade_delete(project_db, MOLECULES, {"id": sorted(ids)}, only=DERIVED_COLLECTIONS)
    DescriptorBlockStore(project_db).clear(ids)  # GroupedTables, not declared relations
    LigandPrepStore(project_db).clear(ids)
    MoleculeRepresentationStore(project_db).clear(ids)
    FingerprintStore(project_db).clear(ids)
    _drop_model_bytes(project_db, removed)
    release(project_db, _released(removed))
    results = removed.get("docking_results")
    return 0 if results is None else results.num_rows


@transactional
def clear_ligand_preparations(project_db, molecule_ids: Iterable[int]) -> int:
    """Drop the ligands' docking preparations (status and PDBQT). How many molecules had one."""
    ids = _ids(molecule_ids)
    return LigandPrepStore(project_db).clear(sorted(ids)) if ids else 0


def discard_docking_results(project_db, molecule_ids: Iterable[int]) -> int:
    """Drop the docking results of ligands whose structure is about to be rewritten.

    A pose is a pose *of a structure*. Standardising or protonating a ligand gives it another
    one, so its results describe a molecule the project no longer has: they go, and the pair is
    simply undocked again. Moving the atoms it already has (an embedding, a conformer, a
    minimisation) is not that, and keeps them — the radical-but-simple rule we chose instead of
    comparing payloads, which could not tell the two kinds of change apart.
    """
    ids = sorted(_ids(molecule_ids))
    if not ids:
        return 0
    return delete_results_where(
        project_db, f"main.ligand_molecule_id IN ({','.join(str(i) for i in ids)})")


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
    properties: set[int] = set()
    for row in mstore.iter_molecules(include_excluded=True, columns=("id", "properties_payload_id")):
        if int(row["id"]) in present:
            properties.add(row.get("properties_payload_id"))
    removed = cascade_delete(project_db, MOLECULES, {"id": id_list})
    MoleculeSetStore(project_db).remove_from_all(id_list)
    DescriptorBlockStore(project_db).delete(id_list)
    LigandPrepStore(project_db).delete(id_list)
    MoleculeRepresentationStore(project_db).delete(id_list)
    FingerprintStore(project_db).delete(id_list)
    StructureStore(project_db).delete(id_list)
    _drop_model_bytes(project_db, removed)
    mstore.delete(id_list)
    release(project_db, _ids(v for v in properties if v is not None) | _released(removed))
    candidates = _site_dirs(removed.get("binding_sites"))
    if candidates:
        after_commit(project_db, lambda: _drop_unreferenced_predictions(project_db, candidates))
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


def row_orphans(project_db) -> dict[tuple[str, str], list]:
    """Values of a declared relation's child column (`RELATIONS`) that no live parent row holds,
    by `(collection, column)`: rows a deletion left dangling. Reads every child column once."""
    live = {MOLECULES: (row["id"] for row in StrataMoleculeStore(project_db).iter_molecules(
        include_excluded=True, columns=("id",)))}
    # 0 is "none" in an id column written before it was nullable, never an id.
    found = {key: [value for value in values if value != 0] for key, values in orphans(project_db, live).items()}
    return {key: values for key, values in found.items() if values}


@transactional
def repair_row_orphans(project_db, found: dict[tuple[str, str], list] | None = None) -> int:
    """What `row_orphans` found, done as its parent's deletion would have: each relation's rows
    deleted or nulled, with what hangs from them, their payloads released. How many values."""
    found = row_orphans(project_db) if found is None else found
    declared = {(rel.child, rel.column): rel for rel in relations(project_db)}
    for key, values in found.items():
        rel = declared[key]
        removed = cascade_delete(project_db, rel.parent, {rel.parent_column: values})
        _drop_model_bytes(project_db, removed)
        release(project_db, _released(removed))
    return sum(len(values) for values in found.values())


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
    "repair_row_orphans",
    "row_orphans",
]
