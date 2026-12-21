"""Copy or link a project's selected ligands into the local Strata catalog."""
from __future__ import annotations

import json
import os
import re
from hashlib import sha256
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import numpy as np
from numpy import bitwise_or
from ms_flow.api import ProjectStore, resolve_project_store
from ms_flow.library import record_use
from ms_flow.payloads import Payload
from ms_flow.strata import ContainerReferences, IdSet, Table, advance_id_sequence, id_high_water, unpack_entity_id

from amdockvs.chemistry.structures import mol_from_bytes, sdf_payload
from amdockvs.core.payloads import inline_structure
from amdockvs.io.import_stats import DUPLICATE, IMPORTED, NO_PREPARED_INPUT, bump
from amdockvs.io.payloads import validate_prefilter
from amdockvs.io.rows import htp_mol_filter, identity_fields
from amdockvs.io.shards import _largest_fragment, _preparation, _record_info, mol_from_record
from amdockvs.project import molecule_marks
from amdockvs.project.input_links import input_links, read_input_places, write_links
from amdockvs.project.molecule_schema import (
    DESCRIPTOR_COLUMNS, MOLECULE_COLLECTIONS, MOLECULE_SCHEMA, ROLE_LIGAND, ROLE_RECEPTOR, ROLE_REFERENCE,
)
from amdockvs.project.storage import LAYOUT
from amdockvs.project.strata_store import (
    LIGAND_FAMILIES, RDKIT2D, STRUCTURE_SLOTS, ActivityStore, DescriptorBlockStore, FingerprintStore,
    BindingSiteStore, BlobStore, ComplexStore, LigandPrepStore, MoleculeSetStore, ReceptorPrepStore, StrataMoleculeStore,
    StructureStore,
)

_ROLES = ROLE_LIGAND | ROLE_REFERENCE
_DESCRIPTOR_FIELDS = (*[name for name, _ in DESCRIPTOR_COLUMNS], "pains_any", "pains_matches_json")


@dataclass
class _Candidate:
    row: dict
    places: dict
    unchanged: bool = True
    structure: Payload | None = None
    own: bool = True


def parse_project_selection(text: str) -> tuple[list[int] | None, list[tuple[int, int]]]:
    """Parse comma- or whitespace-separated origin IDs and inclusive ranges without expanding them."""
    ids, ranges = set(), []
    if not text.strip():
        return None, []
    for token in re.split(r"[,\s]+", re.sub(r"\s*-\s*", "-", text.strip()).strip(",")):
        match = re.fullmatch(r"([1-9][0-9]*)(?:-([1-9][0-9]*))?", token)
        if not match:
            raise ValueError(f"Invalid ID or range: {token!r}. Use IDs such as 12, 34, 100-200.")
        start, end = int(match[1]), int(match[2] or match[1])
        if start > end or end >= 1 << 63:
            raise ValueError(f"Invalid ID range: {token}.")
        if start == end:
            ids.add(start)
        else:
            ranges.append((start, end))
    return sorted(ids), sorted(ranges)


def import_project_ligands(destination, source_path: str | Path, *, mode: str,
                           molecule_ids=None, molecule_ranges=(), include_preparations: bool = True,
                           include_original: bool = True, include_current: bool = True,
                           include_descriptors: bool = True, include_properties: bool = True,
                           include_activities: bool = False, include_fingerprints: bool = False,
                           include_sets: bool = False, include_marks: bool = True, prefilter=None, shard_rows: int | None = None,
                           progress=None, operation: str | None = None, tally: dict[str, int] | None = None,
                           staged=None, unique: bool = False, id_map: dict[int, int] | None = None,
                           roles: int = _ROLES) -> int:
    """Import selected ligand rows and transfer only the requested layers.

    ``roles``: the role mask of the molecules that travel (ligands and references by default).

    ``id_map``, with ``unique`` or a selection: filled with source id -> local id of every ligand imported or
    merged onto an entry the target had already.

    ``include_sets``: each set of the source comes with the members imported, into the target set
    of the same name when there is one. ``include_marks``: an excluded ligand stays excluded, for
    the same reason.

    ``unique``: one entry per InChIKey (the prefilter must compute it). A ligand the target has
    already is not added again; its activities and missing properties are merged onto that entry."""
    if mode not in ("copy", "reference"):
        raise ValueError("Choose copy or reference.")
    target = resolve_project_store(destination)
    source_db = ProjectStore.resolve_db_path(source_path)
    if not source_db.is_file():
        raise FileNotFoundError(f"No project catalog found at {source_db}.")
    if source_db.samefile(target.db_path):
        raise ValueError("Choose a different source project.")
    if mode == "reference" and not os.access(source_db.parent, os.W_OK):
        mode = "copy"  # a read-only mount (an HPC share): the reference hard links cannot be made there
    if shard_rows is not None and not 1 <= shard_rows <= 65536:
        raise ValueError("Molecules per shard must be between 1 and 65,536.")
    selected = None if molecule_ids is None else {int(mid) for mid in molecule_ids}
    ranges = tuple((int(lo), int(hi)) for lo, hi in molecule_ranges)
    if any(not 1 <= lo <= hi < 1 << 63 for lo, hi in ranges):
        raise ValueError("Invalid molecule ID range.")
    policy = validate_prefilter(prefilter) if prefilter else None
    source = ProjectStore.open_readonly(source_db)
    n = 0
    counts: dict[str, int] = {}
    try:
        start = source.change_stamp()
        if source.project_metadata("amdockvs.layout") != LAYOUT:
            raise ValueError("The source project uses an incompatible AMDockVS layout.")
        with ContainerReferences(source, target) as retained:
            def write(_results=None):
                nonlocal n
                n = _import(target, source, retained if mode == "reference" else None, selected, ranges,
                            original=include_original, current=include_current, preparations=include_preparations,
                            descriptors=include_descriptors, properties=include_properties, activities=include_activities,
                            fingerprints=include_fingerprints, sets=include_sets, marks=include_marks, policy=policy, shard_rows=shard_rows, progress=progress, tally=counts, staged=staged,
                            unique=unique, id_map=id_map, roles=roles)
                if source.change_stamp() != start:
                    raise ValueError("The source project changed during import. Retry once its jobs finish.")
                retained.register()
                record_use(target, source_db)  # a library: its revision, to say when it changes

            if operation:
                target.publish_results("project-ligand-import", [(operation, None)], write)
            else:
                with target.publish():
                    write()
        if progress:
            progress(100)
        if tally is not None:
            if n:
                counts[IMPORTED] = n
            for reason, count in counts.items():
                bump(tally, reason, count)
        return n
    finally:
        source.dispose()


def import_project_receptors(destination, source_path: str | Path, *, molecule_ids=None,
                             include_original: bool = True, include_current: bool = True,
                             include_sites: bool = True, include_preparations: bool = True,
                             include_complexes: bool = True,
                             progress=None, tally: dict[str, int] | None = None) -> int:
    """Copy the receptors of a project or library (all when ``molecule_ids`` is None) with their
    binding sites (flexible residues too), docking preparations (each on its site; a
    preparation brings its site) and complexes (with their reference ligand, its pose and site;
    no activity). A receptor whose structure the target holds already (the same
    bytes) is not copied again: its sites and preparations the entry lacks join that entry.
    Returns how many receptors are new."""
    target = resolve_project_store(destination)
    source = ProjectStore.open_readonly(ProjectStore.resolve_db_path(source_path))
    try:
        ids = _receptor_ids(source)
        if molecule_ids is not None:
            ids = (IdSet.from_ids(ids) & IdSet.from_ids(sorted({int(i) for i in molecule_ids}))).ids().tolist()
        known: dict[str, int] = {}
        for mid, digest in _structure_hashes(target).items():
            known.setdefault(digest, mid)
        same = {mid: known[digest] for mid, digest in _structure_hashes(source, ids).items() if digest in known}
        fresh = [mid for mid in ids if mid not in same]
        if tally is not None:
            bump(tally, DUPLICATE, len(same))
        # ponytail: sites, preparations and their bytes go through Python rows: O(receptors), not O(ligands)
        preps = ReceptorPrepStore(source).list(receptor_molecule_ids=ids) if include_preparations and ids else []
        chosen = set(ids)
        # ponytail: scans every complex of the source; filter by receptor in the store if they grow past thousands
        pairs = [c for c in ComplexStore(source).list() if int(c["receptor_molecule_id"]) in chosen] if include_complexes else []
        needed = {int(r["binding_site_id"]) for r in (*preps, *pairs) if r["binding_site_id"]}
        sites = [s for s in BindingSiteStore(source).list(molecule_ids=ids)
                 if include_sites or int(s["id"]) in needed] if ids else []
        merged = sorted(set(same.values()))
        have = {_site_key(s, int(s["molecule_id"])): int(s["id"])
                for s in (BindingSiteStore(target).list(molecule_ids=merged) if merged else [])}
        site_map: dict[int, int] = {}
        for s in sites:
            if int(s["molecule_id"]) in same and (hit := have.get(_site_key(s, same[int(s["molecule_id"])]))):
                site_map[int(s["id"])] = hit
        sites = [s for s in sites if int(s["id"]) not in site_map]
        held = {(int(p["receptor_molecule_id"]), p["family"], int(p["binding_site_id"] or 0))
                for p in (ReceptorPrepStore(target).list(receptor_molecule_ids=merged) if merged else [])}
        preps = [p for p in preps if int(p["receptor_molecule_id"]) not in same
                 or (same[int(p["receptor_molecule_id"])], p["family"], site_map.get(int(p["binding_site_id"] or 0), -1))
                 not in held]
        points = {s["id"]: json.loads(s.get("extra_data_json") or "{}") for s in sites}
        blobs = _copy_blobs(source, target, {int(b) for p in preps for b in (p["rigid_payload_id"], p["flex_payload_id"])
                                             if b is not None}
                            | {int(e["points_payload_id"]) for e in points.values() if e.get("points_payload_id")})
        id_map: dict[int, int] = dict(same)
        with target.publish():
            record_use(target, source_path)
            n = import_project_ligands(target, source_path, mode="copy", molecule_ids=fresh, roles=ROLE_RECEPTOR,
                                       include_original=include_original, include_current=include_current,
                                       include_preparations=False, include_descriptors=False, id_map=id_map,
                                       progress=progress, tally=tally) if fresh else 0
            for extra in points.values():
                if extra.get("points_payload_id"):
                    extra["points_payload_id"] = blobs[int(extra["points_payload_id"])]
            new_sites = BindingSiteStore(target).upsert([
                {**s, "id": None, "molecule_id": id_map[int(s["molecule_id"])],
                 "extra_data_json": json.dumps(points[s["id"]])} for s in sites])
            site_map.update(zip((int(s["id"]) for s in sites), new_sites))
            ReceptorPrepStore(target).upsert([
                {**p, "id": None, "receptor_molecule_id": id_map[int(p["receptor_molecule_id"])],
                 "binding_site_id": site_map[int(p["binding_site_id"])] if p["binding_site_id"] else 0,
                 "rigid_payload_id": blobs.get(p["rigid_payload_id"]), "flex_payload_id": blobs.get(p["flex_payload_id"])}
                for p in preps])
            if pairs:
                import_project_ligands(target, source_path, mode="copy", molecule_ids=sorted({int(c["ligand_molecule_id"]) for c in pairs}),
                                       include_preparations=False, include_marks=False, unique=True, id_map=id_map)
                held = {(int(c["receptor_molecule_id"]), int(c["ligand_molecule_id"]), c["purpose"])
                        for c in ComplexStore(target).list()}
                pairs = [c for c in pairs if int(c["ligand_molecule_id"]) in id_map and (
                    id_map[int(c["receptor_molecule_id"])], id_map[int(c["ligand_molecule_id"])], c["purpose"]) not in held]
                poses = _copy_blobs(source, target, {int(b) for c in pairs for b in (
                    c["reference_receptor_payload_id"], c["reference_ligand_payload_id"]) if b is not None})
                ComplexStore(target).upsert([
                    {**c, "id": None, "receptor_molecule_id": id_map[int(c["receptor_molecule_id"])],
                     "ligand_molecule_id": id_map[int(c["ligand_molecule_id"])], "activity_id": None,
                     "binding_site_id": site_map.get(int(c["binding_site_id"] or 0)),
                     "reference_receptor_payload_id": poses.get(c["reference_receptor_payload_id"]),
                     "reference_ligand_payload_id": poses.get(c["reference_ligand_payload_id"])} for c in pairs])
        return n
    finally:
        source.dispose()


def _receptor_ids(store) -> list[int]:
    found = IdSet()
    for batch in StrataMoleculeStore(store)._molecule_batches(role_mask_any=ROLE_RECEPTOR, include_excluded=True,
                                                              columns=("id",), derive_ro5=False):
        found |= IdSet.from_ids(batch["id"])
    return found.ids().tolist()


def _structure_hashes(store, ids=None) -> dict[int, str]:
    """sha256 of each receptor's imported structure (all receptors when ``ids`` is None): its
    inline record, else its stored one."""
    # ponytail: reads every receptor's bytes on each import; keep the digest as a representation if proteome-sized libraries make it slow
    out, missing = {}, []
    if ids is not None and not ids:
        return out
    for batch in StrataMoleculeStore(store)._molecule_batches(
            role_mask_any=ROLE_RECEPTOR, include_excluded=True, columns=("id", "record"), derive_ro5=False,
            ids=None if ids is None else IdSet.from_ids(sorted(ids))):
        for mid, record in zip(batch["id"].to_pylist(), batch["record"].to_pylist()):
            if record:
                out[mid] = sha256(record).hexdigest()
            else:
                missing.append(mid)
    out.update((mid, sha256(data).hexdigest()) for mid, (data, _kind) in StructureStore(store).read(missing, "stored").items())
    return out


def _site_key(site, molecule_id: int):
    """The same site on a receptor: by its name when it has one, else by its box."""
    if site["site_id"]:
        return molecule_id, site["site_id"]
    return molecule_id, tuple(site[k] for k in ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"))


def _copy_blobs(source, target, ids) -> dict[int, int]:
    """The blobs ``ids`` of ``source`` written into ``target``, each in its series: old id -> new id."""
    out: dict[int, int] = {}
    if not ids:
        return out
    wanted, into = IdSet.from_ids(sorted(ids)), BlobStore(target)
    for series, table in BlobStore(source).tables.items():
        if here := wanted & table.ids():
            rows = table.read(["data", "kind"], ids=here)
            new = into.put(list(zip(rows["data"].to_pylist(), rows["kind"].to_pylist(), [series] * rows.num_rows)))
            out.update(zip(rows["id"].to_pylist(), new))
    return out


def _import(target, source, retained, selected, ranges, *, original, current, preparations,
            descriptors, properties, activities, policy, fingerprints=False, sets=False, marks=True, shard_rows, progress, tally, staged, unique=False, id_map=None, roles=_ROLES):
    if selected is not None and not selected and not ranges:
        return 0
    source_store, target_store = StrataMoleculeStore(source), StrataMoleculeStore(target)
    source_structures = StructureStore(source)
    prepared_only = LigandPrepStore(source) if preparations and not (original or current) else None
    collections = {
        kind: {int(item["id"]): item for item in Table.versioned(source, name).files(role_mask_any=roles, summary=True)}
        for kind, (name, _folder) in MOLECULE_COLLECTIONS.items()
    }
    target_last = id_high_water(target)
    source_last = id_high_water(source)
    structure_slots = tuple(slot for slot, wanted in (("stored", original), ("current", current)) if wanted)
    linked_groups = (*structure_slots, *(f"{family}_pdbqt" for family in LIGAND_FAMILIES if preparations))
    if (roles == _ROLES and not unique and staged is None and policy is None and retained is None and selected is None and not ranges
            and not activities and source_last > target_last
            and _disjoint_file_ids(collections, target_last, source_last)
            and not any(input_links(source, name).presence(name) for name in linked_groups)):
        ordered = {kind: _ordered_shards(files) for kind, files in collections.items()}
        if all(sources is not None for sources in ordered.values()):
            return _copy_columns(source_store, target_store, collections, ordered, structure_slots=structure_slots,
                                 preparations=preparations, descriptors=descriptors, properties=properties,
                                 fingerprints=fingerprints, sets=sets, marks=marks, shard_rows=shard_rows, progress=progress, tally=tally)

    total = len(selected) if selected and not ranges else sum(
        int(file["n_records"]) for files in collections.values() for file in files.values()
    )
    columns = _candidate_columns(descriptors, properties or activities or policy is not None, marks=marks)
    count = scanned = 0
    missing = set(selected or ())
    known = _known_keys(target_store) if unique else {}
    duplicates = []  # (source id, key, properties_json)
    # ponytail: a Python dict of every imported id, only when sets travel or asked; an IdSet pair if it grows big
    if id_map is None and sets:
        id_map = {}
    for kind, files in collections.items():
        if not files:
            continue
        applicable = policy if policy and policy.applies_to(kind) else None
        pending = []
        with target_store.bulk_publisher(kind, shard_rows=shard_rows if kind == "small_molecule" else None) as writer:
            size = writer[0][3]
            if staged is None:
                batches = source_store._molecule_batches(
                    role_mask_any=roles, molecule_types=[kind], include_excluded=True, columns=columns,
                    ids=selected if not ranges else None, batch_shards=8, derive_ro5=False)
                scan = _candidate_scan(source_structures, files, kind, selected, ranges,
                                       original=original, current=current, policy=policy)
                candidates_by_batch = (scan(batch) for batch in batches)
            else:
                candidates_by_batch = staged(source, kind)
            for candidates, found, examined in candidates_by_batch:
                scanned += examined
                missing.difference_update(found)
                if prepared_only is not None:
                    candidates = _prepared_candidates(candidates, prepared_only, tally)
                if unique:
                    candidates = _first_of_each(candidates, known, duplicates)
                pending.extend(candidates)
                full = len(pending) // size * size
                for offset in range(0, full, 16 * size):
                    chunk = pending[offset:min(full, offset + 16 * size)]
                    count += _remember(chunk, _store(target_store, source, kind, chunk, writer, retained,
                                                     original, current, preparations, descriptors, properties,
                                                     activities, applicable, target_last, source_last,
                                                     fingerprints=fingerprints, id_map=id_map, roles=roles), known)
                if full:
                    del pending[:full]
                if progress and total:
                    progress(min(98, 98 * scanned / total))
            if pending:
                count += _remember(pending, _store(target_store, source, kind, pending, writer, retained,
                                                   original, current, preparations, descriptors, properties,
                                                   activities, applicable, target_last, source_last,
                                                   fingerprints=fingerprints, id_map=id_map, roles=roles), known)
    if missing:
        raise ValueError(f"{len(missing)} selected ligand(s) could not be found in the source.")
    if duplicates:
        bump(tally, DUPLICATE, len(duplicates))
        _merge_duplicates(source, target_store, duplicates, known, properties=properties, activities=activities)
    if id_map is not None:
        id_map.update((mid, known[key]) for mid, key, _props in duplicates)
    if sets:
        _import_sets(source, target_store.db,
                     lambda ids: np.array([id_map[i] for i in ids.tolist() if i in id_map], dtype=np.int64))
    return count


def _known_keys(store):
    """InChIKey -> molecule id of what the target holds already."""
    return {key: mid for batch in store._molecule_batches(include_excluded=True, columns=("id", "inchikey"),
                                                          derive_ro5=False)
            for mid, key in zip(batch["id"].to_pylist(), batch["inchikey"].to_pylist()) if key}


def _first_of_each(candidates, known, duplicates):
    """The candidates whose InChIKey is new; the others go to ``duplicates``. A ligand with no key
    (its kind has no identity) is kept as it is."""
    for candidate in candidates:
        key = candidate.row.get("inchikey") or ""
        if key and key in known:
            duplicates.append((candidate.row["id"], key, candidate.row.get("properties_json")))
            continue
        if key:
            known[key] = None  # stored with this batch; `_remember` fills in its id
        yield candidate


def _remember(candidates, local_ids, known):
    for candidate, mid in zip(candidates, local_ids):
        if candidate.row.get("inchikey"):
            known[candidate.row["inchikey"]] = mid
    return len(local_ids)


def _merge_duplicates(source, store, duplicates, known, *, properties, activities):
    """What a duplicate brings onto the entry that has its InChIKey: activities the entry lacks
    (the same type, value, unit and kind once) and property keys the entry has not."""
    onto = {mid: known[key] for mid, key, _props in duplicates}
    if activities:
        activity_store = ActivityStore(store.db)
        same = lambda a: (a["molecule_id"], a["activity_type"], a["value"], a["unit"], a["kind"])  # noqa: E731
        have = {same(a) for a in activity_store.list(molecule_ids=sorted(set(onto.values())))}
        new = []
        for row in ActivityStore(source).list(molecule_ids=list(onto)):
            row = {**row, "id": None, "molecule_id": onto[row["molecule_id"]]}
            if same(row) not in have:
                have.add(same(row))
                new.append(row)
        if new:
            activity_store.insert(new)
    if properties:
        current = {mid: json.loads(value or "{}") for batch in store._molecule_batches(
                       include_excluded=True, ids=set(onto.values()), columns=("id", "properties_json"),
                       derive_ro5=False)
                   for mid, value in zip(batch["id"].to_pylist(), batch["properties_json"].to_pylist())}
        merged = {mid: dict(props) for mid, props in current.items()}
        for _mid, key, props in duplicates:
            for name, value in json.loads(props or "{}").items():
                merged[known[key]].setdefault(name, value)
        store.update([{"id": mid, "properties_json": json.dumps(props)}
                      for mid, props in merged.items() if props != current[mid]])


def _candidate_columns(descriptors, properties, *, marks=True):
    # The rows carry their exclusion: the store makes it a cut of the same reason.
    return [name for name in (*MOLECULE_SCHEMA.names, *(("excluded", "exclusion_reason") if marks else ()))
            if name != "record" and (descriptors or name not in _DESCRIPTOR_FIELDS)
            and (properties or name != "properties_json")]


def _candidate_scan(store, files, kind, selected, ranges, *, original, current, policy):
    passes = htp_mol_filter(policy, kind)
    applicable = policy if policy and policy.applies_to(kind) else None
    prepare = _preparation(applicable)
    identity = applicable.identity_keys() if applicable else ()
    needs_molecule = passes is not None or prepare is not None or bool(identity)
    selected = selected or set()

    def scan(batch):
        rows, found = [], set()
        for row in batch.to_pylist():
            mid, entity = row["id"], row["entity_id"]
            if mid in selected:
                found.add(mid)
            if entity in selected:
                found.add(entity)
            if not ranges or mid in selected or entity in selected or any(lo <= mid <= hi for lo, hi in ranges):
                rows.append(row)
        places = _structure_places(store, rows, files, original=original or needs_molecule,
                                   current=current or needs_molecule) if rows else {}
        candidates = _candidates(rows, places, kind, passes, prepare, identity) if rows else ()
        return candidates, found, batch.num_rows

    return scan


def _disjoint_file_ids(collections, target_last, source_last):
    for files in collections.values():
        for file in files.values():
            bounds = json.loads(file.get("summary_json") or "{}")
            if not file["ready"] or not target_last < bounds.get("first_id", 0) <= bounds.get("last_id", 0) <= source_last:
                return False
    return True


def _ordered_shards(files):
    """The source shards in logical order, even when workers committed them out of order."""
    sources, entries = {}, []
    for cid, row in files.items():
        file = sources[cid] = Table.file(row["path"])
        for shard in file.index.slice(0, row["n_rows"]).to_pylist():
            if not shard["retired"]:
                bounds = json.loads(shard["meta"] or "{}")
                if "first_id" not in bounds or "last_id" not in bounds:
                    return None
                entries.append((bounds["first_id"], bounds["last_id"], cid, shard))
    entries.sort(key=lambda item: item[0])
    if any(a[1] >= b[0] for a, b in zip(entries, entries[1:])):
        return None
    return [(cid, sources[cid], [entry[3] for entry in run])
            for cid, run in groupby(entries, key=lambda item: item[2])]


def _copy_columns(source, target, collections, ordered, *, structure_slots, preparations, descriptors, properties,
                  shard_rows, progress, tally, fingerprints=False, sets=False, marks=True):
    """Transfer selected Strata groups as IPC and write the base columns in destination shards."""
    prepared_only = preparations and not structure_slots
    ready_by_family, available = {}, IdSet()
    if preparations:
        src = LigandPrepStore(source.db).groups
        dst = LigandPrepStore(target.db).groups
        for family in LIGAND_FAMILIES:
            ok = f"{family}_ok"
            status = src.read([ok])
            ready = IdSet.from_ids(status["id"].filter(status[ok]))
            ready_by_family[family] = ready
            available |= ready
    total = sum(file["n_records"] for files in collections.values() for file in files.values())
    if progress:
        progress(5)
    selected, scanned, last_id = IdSet(), 0, 0
    reset = {"properties_payload_id": None, "import_batch_id": None}
    if "stored" not in structure_slots:
        reset.update(format="", record=b"", has_stored=False)
    if "current" not in structure_slots:
        reset["has_current"] = False
    if not (structure_slots or preparations):
        reset.update(has_3d=False, has_hs=False, is_minimized=False, conformer_count=0)
    if not descriptors:
        reset.update(dict.fromkeys(_DESCRIPTOR_FIELDS))
    if not properties:
        reset["properties_json"] = None
    columns = [name for name in MOLECULE_SCHEMA.names if name not in reset]
    for kind, files in collections.items():
        if not files:
            continue
        with target.bulk_publisher(kind, shard_rows=shard_rows if kind == "small_molecule" else None) as (version, writer):
            size = version[3]
            pending = MOLECULE_SCHEMA.empty_table()
            for batch in source._molecule_batches(
                role_mask_any=_ROLES, molecule_types=[kind], include_excluded=True, columns=columns,
                batch_shards=16 if "stored" in structure_slots else 128, derive_ro5=False, sources=ordered[kind],
            ):
                scanned += batch.num_rows
                if prepared_only:
                    batch = batch.filter(pa.array(available.contains(batch["id"])))
                if batch.num_rows:
                    selected |= IdSet.from_ids(batch["id"])
                    last_id = max(last_id, pc.max(batch["id"]).as_py())
                    pending = pa.concat_tables([pending, _import_base(batch, reset, source.db.db_path)])
                    if len(pending) >= 16 * 1024 or pending.nbytes >= 64 << 20:
                        full = len(pending) // size * size
                        if full:
                            _publish_base(target, pending.slice(0, full), kind, version, writer)
                            pending = pending.slice(full)
                if progress and total:
                    progress(min(78, 5 + 73 * scanned / total))
            if pending.num_rows:
                _publish_base(target, pending, kind, version, writer)

    advance_id_sequence(target.db, last_id)
    for reason, ids in molecule_marks.by_reason(source.db).items() if marks else ():
        molecule_marks.exclude(target.db, selected & ids, reason)
    if prepared_only and (missing := scanned - len(selected)):
        bump(tally, NO_PREPARED_INPUT, missing)
    if structure_slots:
        source_structures = StructureStore(source.db).groups
        target_structures = StructureStore(target.db).groups
        for slot in structure_slots:
            _transfer_group(source_structures, target_structures, slot, selected, f"{slot}_kind")
    for family, ready in ready_by_family.items():
        _transfer_group(src, dst, family, selected, f"{family}_ok")
        _transfer_group(src, dst, f"{family}_pdbqt", selected & ready, f"{family}_pdbqt", require_all=True)
    if descriptors:
        src_blocks, dst_blocks = DescriptorBlockStore(source.db), DescriptorBlockStore(target.db)
        _transfer_group(src_blocks.groups, dst_blocks.groups, RDKIT2D, selected, "rdkit")
    if fingerprints:  # the ids are kept on this path
        src_fp, dst_fp = FingerprintStore(source.db), FingerprintStore(target.db)
        for kind in src_fp.kinds():
            _transfer_group(src_fp._table(*kind), dst_fp._table(*kind), "bits", selected, "fp_binary")
    if sets:
        _import_sets(source.db, target.db, lambda ids: ids[selected.contains(ids)])
    if progress:
        progress(98)
    return len(selected)


def _import_base(batch, reset, catalog):
    data = {name: pa.repeat(pa.scalar(default, type=MOLECULE_SCHEMA.field(name).type), batch.num_rows)
            for name, default in reset.items()}
    data["role_mask"] = pc.bit_wise_and(batch["role_mask"], _ROLES)
    # Keep the provenance that row-wise import attaches while avoiding JSON parsing for each record.
    extra = pc.fill_null(batch["extra_data_json"], "{}")
    prefix = pc.if_else(pc.match_substring_regex(extra, r"^\s*(\{\s*\})?\s*$"), "{",
                        pc.binary_join_element_wise(pc.replace_substring_regex(extra, r"\}\s*$", ""), ",", ""))
    data["extra_data_json"] = pc.binary_join_element_wise(
        prefix, f'"project_import":{{"catalog":{json.dumps(str(catalog))},"id":',
        pc.cast(batch["id"], pa.string()), ',"entity_id":', pc.cast(batch["entity_id"], pa.string()), "}}", "")
    return pa.Table.from_arrays(
        [data[name] if name in data else batch[name].cast(MOLECULE_SCHEMA.field(name).type)
         for name in MOLECULE_SCHEMA.names], schema=MOLECULE_SCHEMA)


def _publish_base(target, table, kind, version, writer):
    collection, generation, folder, size = version
    table = table.combine_chunks()
    target._commit_part(table, mtype=kind, col_name=collection, ver=generation, folder=folder,
                        shard_size=size, union_mask=int(bitwise_or.reduce(table["role_mask"].to_numpy())), scope=None,
                        return_ids=False, writer=writer)


def _transfer_group(source, target, group, ids, required, *, require_all=False):
    if not ids:
        return
    if require_all and ids - (source.presence(group) - source.deleted()):
        raise ValueError("The source has a prepared ligand with no stored input.")
    if target.copy_group_from(source, group, ids):
        return
    written = 0
    with target.buffered():
        for table in source.batches(source.groups[group].names, ids=ids):
            table = table.filter(pc.is_valid(table[required]))
            written += target.write(group, table)
    if require_all and written != len(ids):
        raise ValueError("The source has a prepared ligand with no stored input.")


def _prepared_candidates(candidates, store, tally):
    items = list(candidates)
    ready = {row["molecule_id"] for row in store.list(molecule_ids=[item.row["id"] for item in items])
             if row["prepared"]}
    for item in items:
        if item.structure is not None or (item.unchanged and item.row["id"] in ready):
            yield item
        else:
            bump(tally, NO_PREPARED_INPUT)


def _structure_places(store, rows, files, *, original, current):
    ids = [row["id"] for row in rows]
    places = {"stored": store.places(ids, "stored") if original else {},
              "current": store.places(ids, "current") if current else {}}
    if not original:
        return places
    stored = places["stored"]
    for row in rows:
        mid = row["id"]
        _, kind = inline_structure(row)
        if mid not in stored and kind:
            cid, shard, index = unpack_entity_id(row["entity_id"])
            stored[mid] = ((files[cid]["path"], shard, index), "record", kind)
    return places


def _candidates(rows, places, kind, passes, prepare, identity):
    if passes is None and prepare is None and not identity:
        for row in rows:
            yield _Candidate(row, {slot: data[row["id"]] for slot, data in places.items() if row["id"] in data})
        return
    effective = {**places["stored"], **places["current"]}
    data = read_input_places(effective)
    for row in rows:
        mid = row["id"]
        if mid not in data:
            continue
        fmt = effective[mid][2]
        mol = (mol_from_record(data[mid].decode(), "smiles") if fmt in ("smi", "smiles")
               else mol_from_bytes(data[mid], fmt))
        if mol is None or not mol.GetNumAtoms():
            continue
        if row["name"]:
            mol.SetProp("_Name", row["name"])
        passed = passes is None or passes(_largest_fragment(mol))
        if prepare is None:
            variants = [(mol, True)] if passed else []
        else:
            variants, _reason = prepare(mol, kind, keep_record=passed, passes=passes)
        for variant, own in variants:
            same = variant is mol and own
            variant_row = dict(row)
            if identity:
                values = identity_fields(variant, identity)
                if "canonical_smiles" in values:
                    variant_row["smiles"] = values["canonical_smiles"]
                if "inchikey" in values:
                    variant_row["inchikey"] = values["inchikey"]
            transformed = None
            inputs = {slot: values[mid] for slot, values in places.items() if mid in values and own}
            if not same:
                state = _record_info(variant, {}, prefilter=None)
                variant_row.update({key: state[key] for key in ("n_atoms", "has_3d", "has_hs", "conformer_count")})
                variant_row["is_minimized"] = False
                variant_row["name"] = variant.GetProp("_Name") if variant.HasProp("_Name") else row["name"]
                if not identity or "canonical_smiles" not in identity:
                    variant_row["smiles"] = ""
                if not identity or "inchikey" not in identity:
                    variant_row["inchikey"] = ""
                inputs.pop("current", None)
                transformed = sdf_payload(variant)
            yield _Candidate(variant_row, inputs, same, transformed, own)


def _store(store, source, kind, candidates, writer, retained, original, current, preparations,
           descriptors, properties, activities, policy, target_last, source_last, *, fingerprints=False, id_map=None, roles=_ROLES):
    source_ids, records, activity_indices = [], [], {}
    places = {slot: {} for slot in STRUCTURE_SLOTS}
    for index, candidate in enumerate(candidates):
        row, inputs = candidate.row, candidate.places
        mid = row.pop("id")
        source_ids.append(mid)
        if candidate.unchanged and target_last < mid <= source_last:
            row["id"] = mid
        if candidate.own:
            activity_indices[mid] = index
        row["role_mask"] &= roles
        row["import_batch_id"] = None
        row["properties_payload_id"] = None
        metadata = json.loads(row.get("extra_data_json") or "{}")
        metadata["project_import"] = {"catalog": str(source.db_path), "id": mid, "entity_id": row["entity_id"]}
        row["extra_data"] = metadata
        if not descriptors or not candidate.unchanged:
            for name in _DESCRIPTOR_FIELDS:
                row.pop(name, None)
        if original and "stored" in inputs:
            places["stored"][index] = inputs["stored"]
        if current and "current" in inputs:
            places["current"][index] = inputs["current"]
        if candidate.structure is not None:
            row["current_structure"] = candidate.structure
        elif not (original or current or preparations):
            row.update(has_3d=False, has_hs=False, is_minimized=False, conformer_count=0)
        records.append(row)

    for slot, locations in places.items():
        if retained is not None:
            for index in locations:
                records[index].setdefault("linked_slots", []).append(slot)
        else:
            for index, data in read_input_places(locations).items():
                _place, column, fmt = locations[index]
                if slot == "stored" and column == "record":
                    records[index]["record"] = data
                    records[index]["format"] = fmt
                else:
                    records[index][f"{slot}_structure"] = (data, fmt)
    derived_activities = _activity_rows(source, activity_indices, records, activities, policy)
    if not properties:
        for row in records:
            row.pop("properties_json", None)
    if not original:
        for row in records:
            row["format"] = ""
    if source_last > target_last:
        # An ID allocated during this import must also avoid the IDs of later source batches.
        highest = (max(row["id"] for row in records)
                   if not activities and all("id" in row for row in records) else source_last)
        advance_id_sequence(store.db, highest)
    local_ids = store.append(records, molecule_type=kind, publisher=writer)
    if retained is not None:
        for slot, entries in places.items():
            write_links(store.db, slot, {local_ids[index]: value for index, value in entries.items()}, retained)
    mapped = {mid: local_ids[index] for index, (mid, candidate) in enumerate(zip(source_ids, candidates))
              if candidate.unchanged}
    if mapped and preparations:
        _import_preparations(LigandPrepStore(source), LigandPrepStore(store.db), mapped, retained)
    if mapped and descriptors:
        _import_descriptors(source, store.db, mapped)
    if mapped and fingerprints:
        _import_fingerprints(source, store.db, mapped)
    if id_map is not None:
        id_map.update(zip(source_ids, local_ids))
    if derived_activities:
        ActivityStore(store.db).insert([{**row, "id": None, "molecule_id": local_ids[index]}
                                        for index, row in derived_activities])
    return local_ids


def _activity_rows(source, indices, records, copy, policy):
    out = []
    if copy and indices:
        out.extend((indices[row["molecule_id"]], row)
                   for row in ActivityStore(source).list(molecule_ids=list(indices)))
    if policy is not None and (policy.activity_property or policy.activity_columns):
        for i in indices.values():
            row = records[i]
            props = json.loads(row.get("properties_json") or "{}")
            found = policy.activity_specs_from_properties([{"key": key, "value_text": value}
                                                           for key, value in props.items()])
            out.extend((i, activity) for activity in found or () if activity.get("value") is not None)
    return out


def _import_descriptors(source, target, mapped):
    src, dst = DescriptorBlockStore(source), DescriptorBlockStore(target)
    table = src.groups.read(["rdkit", *src.names], ids=IdSet.from_ids(list(mapped)))
    table = table.filter(pc.is_valid(table["rdkit"]))
    if table.num_rows:
        ids = pa.array([mapped[mid] for mid in table["id"].to_pylist()], type=pa.int64())
        dst.groups.write(RDKIT2D, table.set_column(0, "id", ids))


def _import_fingerprints(source, target, mapped):
    src, dst = FingerprintStore(source), FingerprintStore(target)
    ids = IdSet.from_ids(list(mapped))
    for kind in src.kinds():
        table = src._table(*kind).read(["fp_binary"], ids=ids)
        table = table.filter(pc.is_valid(table["fp_binary"]))
        if table.num_rows:
            local = pa.array([mapped[mid] for mid in table["id"].to_pylist()], type=pa.int64())
            dst._table(*kind).write("bits", table.set_column(0, "id", local))


def _import_sets(source, target, translate):
    """Each set of ``source`` with its members ``translate``d to target ids (the ones not imported
    dropped), into the target set of the same name or a new one."""
    src, dst = MoleculeSetStore(source), MoleculeSetStore(target)
    have = {item["name"]: item["id"] for item in dst.list_sets()}
    for item in src.list_sets():
        members = translate(src.member_ids(item["id"]).astype(np.int64)).tolist()
        if not members:
            continue
        if item["name"] in have:
            dst.add(have[item["name"]], members)
        else:
            have[item["name"]] = dst.create(item["name"], members, purpose=item["purpose"],
                                            description=item["description"])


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
