"""Copy or link a project's ligands into the active project's local catalog."""
from __future__ import annotations

import json
from pathlib import Path

from ms_flow.api import ProjectStore, resolve_project_store
from ms_flow.strata import ContainerReferences, Table, unpack_entity_id

from amdockvs.core.payloads import inline_structure
from amdockvs.project.input_links import read_input_places, write_links
from amdockvs.project.molecule_schema import MOLECULE_COLLECTIONS, MOLECULE_SCHEMA, ROLE_LIGAND, ROLE_REFERENCE
from amdockvs.project.storage import LAYOUT
from amdockvs.project.strata_store import LIGAND_FAMILIES, STRUCTURE_SLOTS, LigandPrepStore, StrataMoleculeStore, StructureStore


def import_project_ligands(destination, source_path: str | Path, *, mode: str,
                           molecule_ids=None, include_preparations: bool = True) -> int:
    """Make local ligand rows for the selection, copying or referencing their input bytes."""
    if mode not in ("copy", "reference"):
        raise ValueError("Choose copy or reference.")
    target = resolve_project_store(destination)
    source_db = ProjectStore.resolve_db_path(source_path)
    if not source_db.is_file():
        raise FileNotFoundError(f"No project catalog found at {source_db}.")
    if source_db.samefile(target.db_path):
        raise ValueError("Choose a different source project.")
    source = ProjectStore.open_readonly(source_db)
    try:
        start = source.change_stamp()
        if source.project_metadata("amdockvs.layout") != LAYOUT:
            raise ValueError("The source project uses an incompatible AMDockVS layout.")
        with ContainerReferences(source, target) as retained, target.publish():
            n = _import(target, source, retained if mode == "reference" else None,
                        molecule_ids, include_preparations)
            if source.change_stamp() != start:
                raise ValueError("The source project changed during import. Retry once its jobs finish.")
            retained.register()
        return n
    finally:
        source.dispose()


def _import(target, source, retained, molecule_ids, include_preparations):
    selected = None if molecule_ids is None else {int(mid) for mid in molecule_ids}
    if selected is not None and not selected:
        return 0
    source_store, target_store = StrataMoleculeStore(source), StrataMoleculeStore(target)
    source_structures = StructureStore(source)
    source_preps, target_preps = LigandPrepStore(source), LigandPrepStore(target)
    columns = [name for name in MOLECULE_SCHEMA.names if name != "record"] + ["excluded", "exclusion_reason"]
    visited = set()
    count = 0
    for molecule_type, (collection, _folder) in MOLECULE_COLLECTIONS.items():
        files = {int(item["id"]): item["path"] for item in Table.versioned(source, collection).files()}
        batches = source_store._molecule_batches(
            role_mask_any=ROLE_LIGAND | ROLE_REFERENCE, molecule_types=[molecule_type],
            include_excluded=True, columns=columns, ids=selected, batch_shards=8, derive_ro5=False)
        for batch in batches:
            rows = batch.to_pylist()
            ids = [row["id"] for row in rows]
            if not ids:
                continue
            if selected is not None:
                visited.update(ids)
                visited.update(row["entity_id"] for row in rows)
            structures = {slot: source_structures.places(ids, slot) for slot in STRUCTURE_SLOTS}
            stored = structures["stored"]
            for row in rows:
                mid = row["id"]
                _, kind = inline_structure(row)
                if mid not in stored and kind:
                    cid, shard, index = unpack_entity_id(row["entity_id"])
                    stored[mid] = ((files[cid], shard, index), "record", kind)
            inputs = {} if retained is not None else {
                slot: read_input_places(places) for slot, places in structures.items()
            }
            for row in rows:
                mid = row.pop("id")
                row["role_mask"] &= ROLE_LIGAND | ROLE_REFERENCE
                row["import_batch_id"] = None
                row["properties_payload_id"] = None
                metadata = json.loads(row.get("extra_data_json") or "{}")
                metadata["project_import"] = {"catalog": str(source.db_path), "id": mid,
                                              "entity_id": row["entity_id"]}
                row["extra_data"] = metadata
                if retained is not None:
                    row["linked_slots"] = tuple(slot for slot in STRUCTURE_SLOTS if mid in structures[slot])
                else:
                    for slot in STRUCTURE_SLOTS:
                        if mid in inputs[slot]:
                            row[f"{slot}_structure"] = (inputs[slot][mid], structures[slot][mid][2])
            mapped = dict(zip(ids, target_store.append_records(rows), strict=True))
            if retained is not None:
                for slot, places in structures.items():
                    write_links(target, slot, {mapped[mid]: place for mid, place in places.items()}, retained)
            if include_preparations:
                _import_preparations(source_preps, target_preps, mapped, retained)
            count += len(rows)
    if selected is not None and (missing := selected - visited):
        raise ValueError(f"{len(missing)} selected ligand(s) could not be found in the source.")
    return count


def _import_preparations(source, target, mapped, retained):
    for family in LIGAND_FAMILIES:
        states = source.list(molecule_ids=list(mapped), family=family)
        ready = [state["molecule_id"] for state in states if state["prepared"]]
        if retained is not None:
            places = source.inputs(ready, family)
            if set(places) != set(ready):
                raise ValueError("The source has a prepared ligand with no stored input.")
            target.link_preparations(family, {mapped[s["molecule_id"]]: s for s in states},
                                     {mapped[mid]: place for mid, place in places.items()}, retained)
        else:
            data = source.pdbqt(ready, family)
            if set(data) != set(ready):
                raise ValueError("The source has a prepared ligand with no stored input.")
            target.upsert([{**s, "molecule_id": mapped[s["molecule_id"]], "pdbqt": data.get(s["molecule_id"])}
                           for s in states])
