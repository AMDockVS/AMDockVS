"""Strata-native domain stores for AMDockVS (the sole storage backend).

All domain datasets (molecules partitioned by molecular class/size, molecule state/models/
representations, binding sites, complexes, experimental activities, fingerprints, descriptor
blocks, ligand/receptor preparations, screening targets, docking results, interactions,
QSAR model members/predictions, and molecule set members) live exclusively in Strata
``.arrows`` containers and Arrow IPC sidecars under ``data/``.

``project.db`` holds strictly 15 tables: 9 ``ms_*`` Strata catalog tables + 6 O(operations)
``amd_*`` control tables (codes, import batches, docking runs, QSAR models, clustering runs,
molecule set headers).
"""
from __future__ import annotations

import json
import logging
from contextlib import contextmanager, nullcontext, suppress
from pathlib import Path
import math
from collections import Counter, defaultdict
from itertools import chain
from typing import Any, Iterable, Iterator, Mapping, Sequence
from uuid import uuid4

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from ms_flow.api import resolve_project_store
from ms_flow.payloads import Payload, PayloadPart
from ms_flow.strata_layout import for_project
from ms_flow.table import Expr, all_of, col
from ms_flow.strata import (
    MAX_FILE_BYTES,
    SET_NULL,
    Table,
    cascade_delete,
    IdSet,
    Relation,
    active_role_overrides,
    add_to_entity_set,
    allocate,
    delete_entity_set,
    is_dense,
    pack_entity_id,
    read_entity_set,
    remove_from_entity_set,
    shards_with_ids,
    set_role_overrides,
    split_shard_id,
    unpack_entity_id,
    write_entity_set,
)

from amdockvs.core.payloads import structure_pair
from amdockvs.core.rows import (
    BYTES_SPAN, encoded_ligand_preps, encoded_structures, ligand_prep_fields, molecule_model_table, structure_fields,
)
from amdockvs.core.vocab import (
    CODES,
    BindingSiteSource,
    ComplexPurpose,
    ModelSource,
    MoleculeType,
    MoleculeUsageClass,
    SetPurpose,
    TargetState,
)
from amdockvs.project import molecule_marks
from amdockvs.project.input_links import input_links, linked_places, read_input_places
from amdockvs.project.molecule_marks import MARK_FIELDS
from amdockvs.project.molecule_schema import (
    DESCRIPTOR_COLUMNS,
    MOLECULE_COLLECTIONS,
    MOLECULE_SCHEMA,
    MOLECULE_SHARD_SIZES,
    ROLE_BOTH,
    ROLE_LIGAND,
    ROLE_NONE,
    ROLE_RECEPTOR,
    ROLE_REFERENCE,
    write_part,
)
from amdockvs.models import (
    BindingSite,
    ComplexRecord,
    DescriptorBlockRecord,
    DockingResult,
    FingerprintRecord,
    InteractionsResult,
    LigandActivity,
    LigandPrep,
    MoleculeModel,
    MoleculeRecord,
    MoleculeRepresentation,
    QSARModelMember,
    QSARPrediction,
    ReceptorPrep,
)

_ENTITY_ID_SHIFT = 32  # pack_entity_id(cid >= 1, ...) is always >= 2**32


def is_entity_id(value: int) -> bool:
    return int(value) >= (1 << _ENTITY_ID_SHIFT)


def _opt_int(value: Any) -> int | None:
    if value is None or value == "":
        return None
    if isinstance(value, float) and math.isnan(value):
        return None
    return int(value)


def _opt_float(value: Any) -> float | None:
    if value is None or value == "":
        return None
    v = float(value)
    return None if math.isnan(v) else v


def _one_or_many(one: Any, many: Sequence[int] | None) -> int | list[int] | None:
    """A filter's value: ``one`` id when given, else the ids of ``many``, else none."""
    return int(one) if one is not None else None if many is None else [int(v) for v in many]


def _json_dump(value: Any, default: str = "{}") -> str:
    if value is None:
        return default
    if isinstance(value, str):
        return value
    return json.dumps(value)


def _json_load(value: Any, default: Any) -> Any:
    if value is None:
        return default
    if not isinstance(value, str):
        return value
    text = value.strip()
    if not text:
        return default
    try:
        return json.loads(text)
    except (TypeError, ValueError):
        return default


def _normalize_mol_type(molecule_type: str | None) -> str:
    value = str(molecule_type or MoleculeType.SMALL_MOLECULE).strip().lower()
    if value not in MOLECULE_COLLECTIONS:
        return MoleculeType.SMALL_MOLECULE
    return value


def molecule_version(db, molecule_type: str, *, shard_rows: int | None = None) -> tuple[str, int, Path, int]:
    """The collection of ``molecule_type`` (made on first use) and where its writes go:
    ``(collection, active version, folder, shard rows)``. The import's workers write there too."""
    mtype = _normalize_mol_type(molecule_type)
    col_name, directory = MOLECULE_COLLECTIONS[mtype]
    library = Table.versioned(db, col_name)
    shard_size = shard_rows or int(library.policy().get("shard_rows") or MOLECULE_SHARD_SIZES[mtype])
    ver = library.declare(directory=f"data/{directory}", step="import",
                          policy_json=json.dumps({"shard_rows": shard_size, "molecule_type": mtype}, sort_keys=True))
    # The layout's series root (configure_strata_storage): the containers land there too.
    layout = for_project(db)
    folder = layout.root(col_name) if layout is not None else None
    if folder is None:  # a bare project store (no layout configured)
        folder = Path(db.db_path).parent / "data" / directory / f"v{int(ver)}"
    folder.mkdir(parents=True, exist_ok=True)
    return col_name, int(ver), Path(folder), shard_size


def _molecule_index_summary(index: pa.Table) -> str:
    # Import parts commit in completion order: shards need not be id-ascending, only disjoint.
    first = last = None
    facets = Counter()
    for meta, retired in zip(index["meta"].to_pylist(), index["retired"].to_pylist()):
        if retired:
            continue
        shard = _json_load(meta, {})
        if not shard.get("facets"):
            return ""
        first = shard["first_id"] if first is None else min(first, shard["first_id"])
        last = shard["last_id"] if last is None else max(last, shard["last_id"])
        for mask, usage, excluded, count in shard["facets"]:
            facets[mask, usage, excluded] += count
    if first is None:
        return ""
    return json.dumps({"first_id": first, "last_id": last, "facets": [[*facet, n] for facet, n in facets.items()]})


# ---------------------------------------------------------------------------
# Arrow Schemas
# ---------------------------------------------------------------------------

MOLECULE_STATE_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("name", pa.string()),
    pa.field("molecule_type", pa.string()),
    pa.field("usage_class", pa.string()),
    pa.field("import_batch_id", pa.int64()),
    pa.field("has_stored", pa.bool_()),
    pa.field("has_current", pa.bool_()),
    pa.field("properties_payload_id", pa.int64()),
    pa.field("n_atoms", pa.int32()),
    pa.field("has_3d", pa.bool_()),
    pa.field("has_hs", pa.bool_()),
    pa.field("is_minimized", pa.bool_()),
    pa.field("conformer_count", pa.int32()),
    *(pa.field(n, t) for n, t in DESCRIPTOR_COLUMNS),
    pa.field("pains_matches_json", pa.string()),
    pa.field("pains_any", pa.bool_()),
    pa.field("extra_data_json", pa.string()),
    pa.field("properties_json", pa.string()),  # set only when merged onto after import (libraries)
])

# The state is one table of column groups: a write touches only the groups it changes.
_DESCRIPTOR_NAMES = frozenset(name for name, _ in DESCRIPTOR_COLUMNS)
STATE_GROUPS = {
    "core": [f for f in MOLECULE_STATE_SCHEMA if f.name != "id" and f.name not in _DESCRIPTOR_NAMES
             and f.name not in ("pains_matches_json", "pains_any", "extra_data_json", "properties_json")],
    "descriptors": [f for f in MOLECULE_STATE_SCHEMA if f.name in _DESCRIPTOR_NAMES],
    "pains": [MOLECULE_STATE_SCHEMA.field("pains_matches_json"), MOLECULE_STATE_SCHEMA.field("pains_any")],
    "extras": [MOLECULE_STATE_SCHEMA.field("extra_data_json")],
    "properties": [MOLECULE_STATE_SCHEMA.field("properties_json")],
}
STATE_GROUP_OF = {f.name: group for group, fields in STATE_GROUPS.items() for f in fields}
HAS = "__has_"  # a state column of a group replaces the base only where the group holds the id


def _state_columns(columns):
    return [n for n in (MOLECULE_STATE_SCHEMA.names if columns is None else columns) if n in STATE_GROUP_OF]


def _state_tables(reads, presence):
    for load in reads:
        table = load()
        keys = table["id"].to_numpy()
        for group, bits in presence.items():
            table = table.append_column(HAS + group, pa.array(bits.contains(keys)))
        yield table


def state_batches(state, columns=None, *, ids=None):
    """State columns with one presence flag per group, in id order, excluding tombstones."""
    names = _state_columns(columns)
    if names:
        reads, presence, _ = state.read_plan(names)
        yield from _state_tables(reads(ids), presence)


def _state_reader(state, columns):
    names = _state_columns(columns)
    stamp = object()
    plan = None

    def overlay(ids=None):
        nonlocal stamp, plan
        current = state.db.change_stamp()
        if current is None or stamp != current:
            stamp = current
            plan = state.read_plan(names) if names else (None, {}, state.deleted())
        reads, presence, dead = plan
        want = None
        if ids is not None:
            if isinstance(ids, (pa.Array, pa.ChunkedArray)):
                ids = ids.to_numpy()
            elif not isinstance(ids, np.ndarray):
                ids = np.fromiter(ids, dtype=np.int64)
            if dead:
                dead = IdSet.from_ids(ids[dead.contains(ids)])
            if names:
                if not is_dense(ids):
                    # A batch can mix physical and sequential ids.
                    found = np.zeros(len(ids), dtype=bool)
                    for bits in presence.values():
                        found |= bits.contains(ids)
                    ids = ids[found]
                want = IdSet.from_ids(ids)
        tables = list(_state_tables(reads(want), presence)) if reads is not None else []
        return (pa.concat_tables(tables) if tables else None,
                pa.array(dead.ids(), pa.int64()) if dead else None)

    return overlay


def state_overlay(state, columns=None, *, ids=None) -> tuple[pa.Table | None, pa.Array | None]:
    """The projected state and tombstones, restricted to `ids` if supplied."""
    return _state_reader(state, columns)(ids)


MOLECULE_TABLE_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("entity_id", pa.uint64()),
    pa.field("name", pa.string()),
    pa.field("molecule_type", pa.string()),
    pa.field("usage_class", pa.string()),
    pa.field("role_mask", pa.uint8()),
    pa.field("is_ligand", pa.bool_()),
    pa.field("is_receptor", pa.bool_()),
    pa.field("is_reference", pa.bool_()),
    pa.field("format", pa.string()),
    pa.field("has_stored", pa.bool_()),
    pa.field("has_current", pa.bool_()),
    pa.field("properties_payload_id", pa.int64()),
    pa.field("import_batch_id", pa.int64()),
    pa.field("source_index", pa.int64()),
    pa.field("n_atoms", pa.int32()),
    pa.field("has_3d", pa.bool_()),
    pa.field("has_hs", pa.bool_()),
    pa.field("is_minimized", pa.bool_()),
    pa.field("conformer_count", pa.int32()),
    pa.field("excluded", pa.bool_()),
    pa.field("exclusion_reason", pa.string()),
    pa.field("in_set", pa.bool_()),
    *(pa.field(n, t) for n, t in DESCRIPTOR_COLUMNS),
    pa.field("ro5_violations", pa.int32()),
    pa.field("pains_matches_json", pa.string()),
    pa.field("pains_any", pa.bool_()),
    pa.field("extra_data_json", pa.string()),
    pa.field("smiles", pa.string()),
    pa.field("inchikey", pa.string()),
])
# Columns only the containers hold (the record bytes, its imported properties): read when named.
_CONTAINER_ONLY = frozenset(MOLECULE_SCHEMA.names) - frozenset(MOLECULE_TABLE_SCHEMA.names)

MOLECULE_MODEL_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("molecule_id", pa.int64()),
    pa.field("source", pa.string()),
    pa.field("build", pa.int64()),  # shared by the rows of one Build
    # The molecule structure the model is ("stored" / "current"), else its bytes are its own.
    pa.field("slot", pa.string()),
    pa.field("kind", pa.string()),
])

MOLECULE_REPR_SCHEMA = pa.schema([
    pa.field("molecule_id", pa.int64()),
    pa.field("repr_type", pa.string()),
    pa.field("value", pa.string()),
])

BINDING_SITE_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("molecule_id", pa.int64()),
    pa.field("site_id", pa.string()),
    pa.field("is_active", pa.bool_()),
    pa.field("name", pa.string()),
    pa.field("source", pa.string()),
    pa.field("source_ref", pa.string()),
    pa.field("center_x", pa.float64()),
    pa.field("center_y", pa.float64()),
    pa.field("center_z", pa.float64()),
    pa.field("size_x", pa.float64()),
    pa.field("size_y", pa.float64()),
    pa.field("size_z", pa.float64()),
    pa.field("score", pa.float64()),
    pa.field("flex_residues_json", pa.string()),
    pa.field("extra_data_json", pa.string()),
])

COMPLEX_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("name", pa.string()),
    pa.field("receptor_molecule_id", pa.int64()),
    pa.field("ligand_molecule_id", pa.int64()),
    pa.field("reference_receptor_payload_id", pa.int64()),
    pa.field("reference_ligand_payload_id", pa.int64()),
    pa.field("binding_site_id", pa.int64()),
    pa.field("activity_id", pa.int64()),
    pa.field("purpose", pa.string()),
    pa.field("metadata_json", pa.string()),
])

ACTIVITY_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("molecule_id", pa.int64()),
    pa.field("value", pa.float64()),
    pa.field("unit", pa.string()),
    pa.field("activity_type", pa.string()),
    pa.field("kind", pa.string()),
    pa.field("description", pa.string()),
    pa.field("source", pa.string()),
])

FINGERPRINT_SCHEMA = pa.schema([
    pa.field("molecule_id", pa.int64()),
    pa.field("fp_type", pa.string()),
    pa.field("nbits", pa.int32()),
    pa.field("radius", pa.int32()),
    pa.field("radius_key", pa.int32()),
    pa.field("fp_binary", pa.binary()),
])

RDKIT2D = "rdkit2d"
logger = logging.getLogger(__name__)

LIGAND_FAMILIES = ("ad4",)  # the ligand preparation families (docking.preparation.profiles)
LIGAND_PREP_SCHEMA = pa.schema([  # LigandPrepStore.table(): status only, never the bytes
    pa.field("molecule_id", pa.int64()),
    pa.field("family", pa.string()),
    pa.field("prepared", pa.bool_()),
    pa.field("error", pa.string()),
])

RECEPTOR_PREP_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("receptor_molecule_id", pa.int64()),
    pa.field("family", pa.string()),
    pa.field("binding_site_id", pa.int64()),
    pa.field("rigid_payload_id", pa.int64()),
    pa.field("flex_payload_id", pa.int64()),
    pa.field("error", pa.string()),
    pa.field("warnings", pa.string()),
])

SCREENING_TARGET_SCHEMA = pa.schema([
    pa.field("docking_run_id", pa.int64()),
    pa.field("receptor_entity_id", pa.uint64()),
    pa.field("receptor_name", pa.string()),
    pa.field("engine", pa.string()),
    pa.field("state", pa.string()),
    pa.field("ligands_total", pa.int64()),
    pa.field("ligands_done", pa.int64()),
    pa.field("hits", pa.int64()),
    pa.field("imported", pa.int64()),
    pa.field("state_keys", pa.string()),
])

DOCKING_RESULT_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("docking_run_id", pa.int64()),
    pa.field("receptor_molecule_id", pa.int64()),
    pa.field("ligand_molecule_id", pa.int64()),
    pa.field("binding_site_id", pa.int64()),
    pa.field("complex_id", pa.int64()),
    pa.field("pose_rank", pa.int32()),
    pa.field("score", pa.float64()),
    pa.field("score_type", pa.string()),
    pa.field("rmsd_vs_reference", pa.float64()),
    pa.field("ligand_efficiency", pa.float64()),
    pa.field("predicted_pki", pa.float64()),
    pa.field("lle", pa.float64()),
    pa.field("fit_quality", pa.float64()),
    pa.field("bei", pa.float64()),
    pa.field("sei", pa.float64()),
    pa.field("pose_payload_id", pa.int64()),
    pa.field("receptor_payload_id", pa.int64()),
    pa.field("input_key", pa.string()),
    pa.field("error", pa.string()),
    pa.field("extra_json", pa.string()),
])

INTERACTION_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("receptor_payload_id", pa.int64()),
    pa.field("pose_payload_id", pa.int64()),
    pa.field("interaction_type", pa.string()),
    pa.field("residue", pa.string()),
    pa.field("residue_index", pa.int32()),
    pa.field("distance", pa.float64()),
    pa.field("geometry_json", pa.string()),
])

QSAR_MODEL_MEMBER_SCHEMA = pa.schema([
    pa.field("model_id", pa.int64()),
    pa.field("molecule_id", pa.int64()),
    pa.field("role", pa.string()),
    pa.field("fold", pa.int32()),
    pa.field("observed", pa.float64()),
    pa.field("predicted", pa.float64()),
    pa.field("probability", pa.float64()),
    pa.field("oof_predicted", pa.float64()),
    pa.field("oof_probability", pa.float64()),
])

QSAR_PREDICTION_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("molecule_id", pa.int64()),
    pa.field("model_id", pa.int64()),
    pa.field("value", pa.float64()),
    pa.field("confidence", pa.float64()),
    pa.field("positive_probability", pa.float64()),
    pa.field("ad_similarity", pa.float64()),
])


# ---------------------------------------------------------------------------
# StrataMoleculeStore
# ---------------------------------------------------------------------------

def _role_mask_from_row(rec: Mapping[str, Any], default_mask: int) -> int:
    if rec.get("role_mask") is not None:
        return int(rec["role_mask"]) & 0xFF
    if "is_ligand" in rec or "is_receptor" in rec or "usage_class" in rec:
        mask = 0
        if rec.get("is_ligand"):
            mask |= ROLE_LIGAND
        if rec.get("is_receptor"):
            mask |= ROLE_RECEPTOR
        if str(rec.get("usage_class") or "") == MoleculeUsageClass.REFERENCE:
            mask |= ROLE_REFERENCE
        return mask if mask else (int(default_mask) & 0xFF)
    return int(default_mask) & 0xFF


def _pains_to_json(value: Any) -> str | None:
    if value is None:
        return None
    if isinstance(value, str):
        return value
    return json.dumps(list(value))


def pains_any_column(pains_json):
    """Whether each molecule has PAINS, from its matches JSON: null where they were never computed.
    Filters read this flag, never the JSON."""
    text = pc.utf8_trim_whitespace(pains_json)
    return pc.if_else(pc.starts_with(text, "["), pc.not_equal(text, "[]"), pa.scalar(None, pa.bool_()))


def _pains_any(pains_json: str | None) -> bool | None:
    """`pains_any_column` for one molecule: no Arrow call, a write makes one per row."""
    text = (pains_json or "").strip()
    return text != "[]" if text.startswith("[") else None


def _pains_from_json(value: Any) -> list[str] | None:
    if value is None:
        return None
    if isinstance(value, list):
        return value
    text = str(value).strip()
    if not text or text == "null":
        return None
    try:
        parsed = json.loads(text)
        return list(parsed) if isinstance(parsed, list) else []
    except (TypeError, ValueError):
        return []


def _molecule_record_from_dict(row: Mapping[str, Any]) -> MoleculeRecord:
    return MoleculeRecord(
        id=int(row["id"]),
        name=str(row.get("name") or ""),
        molecule_type=str(row.get("molecule_type") or MoleculeType.UNKNOWN),
        import_batch_id=_opt_int(row.get("import_batch_id")),
        source_index=int(row.get("source_index") or 0),
        is_receptor=bool(row.get("is_receptor", False)),
        is_ligand=bool(row.get("is_ligand", False)),
        has_stored=bool(row.get("has_stored")),
        has_current=bool(row.get("has_current")),
        properties_payload_id=_opt_int(row.get("properties_payload_id")),
        format=str(row.get("format") or ""),
        record=row.get("record") or None,
        n_atoms=int(row.get("n_atoms") or 0),
        pains_matches=_pains_from_json(row.get("pains_matches_json")),
        conformer_count=int(row.get("conformer_count") or 0),
        has_3d=bool(row.get("has_3d", False)),
        has_hs=bool(row.get("has_hs", False)),
        is_minimized=bool(row.get("is_minimized", False)),
        excluded=bool(row.get("excluded", False)),
        exclusion_reason=str(row.get("exclusion_reason") or ""),
        in_set=bool(row.get("in_set", False)),
        usage_class=str(row.get("usage_class") or MoleculeUsageClass.GENERAL),
        extra_data=_json_load(row.get("extra_data_json"), {}),
        mw=_opt_float(row.get("mw")),
        logp=_opt_float(row.get("logp")),
        hbd=_opt_int(row.get("hbd")),
        hba=_opt_int(row.get("hba")),
        tpsa=_opt_float(row.get("tpsa")),
        rotatable_bonds=_opt_int(row.get("rotatable_bonds")),
        fragment_count=_opt_int(row.get("fragment_count")),
        ring_count=_opt_int(row.get("ring_count")),
        aromatic_ring_count=_opt_int(row.get("aromatic_ring_count")),
        hetero_atom_count=_opt_int(row.get("hetero_atom_count")),
        heavy_atom_count=_opt_int(row.get("heavy_atom_count")),
        formal_charge=_opt_int(row.get("formal_charge")),
        fraction_csp3=_opt_float(row.get("fraction_csp3")),
    )


def ro5_violations_column(data):
    violations = [
        pc.cast(pc.fill_null(pc.greater(data[name], cutoff), False), pa.int32())
        for name, cutoff in (("mw", 500), ("logp", 5), ("hbd", 5), ("hba", 10))
    ]
    total = pc.add(pc.add(*violations[:2]), pc.add(*violations[2:]))
    known = pc.and_(pc.is_valid(data["logp"]), pc.is_valid(data["hba"]))
    return pc.if_else(known, total, pa.scalar(None, pa.int32()))


class StrataMoleculeStore:
    """Unified molecule store partitioned into typed Strata collections by molecular class/size.

    Base rows are immutable inside ``molecules:<type>`` containers with per-type shard sizing
    (small_molecule=256, peptide=64, protein=4, nucleotide=4, polymer=16). Mutable properties
    (``has_current``, descriptors, PAINS, ``extra_data``, soft-delete tombstones) live in
    the ``molecule_state`` table (`STATE_GROUPS`); exclusions and sets are id bitsets.
    Per-molecule role overrides live in ``ms_flow.strata.set_role_overrides`` with O(1)
    container-level ``role_mask`` pruning.
    """

    def __init__(self, project_db):
        self.db = resolve_project_store(project_db)
        self.state = Table.grouped(self.db, "molecule_state", STATE_GROUPS, folder="molecules/state",
                                   join_after=32)

    @staticmethod
    def collection_info(molecule_type: str) -> tuple[str, str, int]:
        mtype = _normalize_mol_type(molecule_type)
        col_name, directory = MOLECULE_COLLECTIONS[mtype]
        return col_name, directory, MOLECULE_SHARD_SIZES[mtype]

    def _write_typed_batch(
        self,
        records: Sequence[Mapping[str, Any]],
        *,
        mtype: str,
        effective_default_mask: int,
        import_batch_id: int = 0,
        publisher=None,
    ) -> tuple[list[int], list[int]]:
        """Write homogeneous ``mtype`` batch; returns ``(sequential_ids, physical_entity_ids)``."""
        col_name, ver, folder, shard_size = publisher[0] if publisher else molecule_version(self.db, mtype)

        need_ids = sum(1 for r in records if r.get("id") is None)
        # One sequence with the library ranges (`io.jobs`): a molecule and a library record
        # never share an ID, so the mixed molecule table can show both.
        next_id = allocate(self.db, need_ids) if need_ids else 0

        rows = []
        seq_ids: list[int] = []
        union_mask = 0
        for rec in records:
            if rec.get("id") is not None:
                mid = int(rec["id"])
            else:
                mid = next_id
                next_id += 1
            seq_ids.append(mid)
            mask = _role_mask_from_row(rec, effective_default_mask)
            union_mask |= mask
            raw = rec.get("record", b"")
            if isinstance(raw, str):
                raw = raw.encode("utf-8")
            pains_val = rec["pains_matches"] if "pains_matches" in rec else (
                _pains_from_json(rec.get("pains_matches_json")) if "pains_matches_json" in rec else []
            )
            extra_val = rec["extra_data"] if "extra_data" in rec else rec.get("extra_data_json", {})
            batch_val = _opt_int(rec.get("import_batch_id"))
            if batch_val is None and import_batch_id:
                batch_val = int(import_batch_id)
            row = {
                "id": mid,
                "name": str(rec.get("name") or ""),
                "molecule_type": str(rec.get("molecule_type") or mtype),
                "usage_class": str(rec.get("usage_class") or MoleculeUsageClass.GENERAL),
                "role_mask": mask,
                "format": str(rec.get("format") or ""),
                "record": bytes(raw or b""),
                "has_stored": rec.get("stored_structure") is not None or "stored" in rec.get("linked_slots", ()),
                "has_current": rec.get("current_structure") is not None or "current" in rec.get("linked_slots", ()),
                "properties_payload_id": _opt_int(rec.get("properties_payload_id")),
                "properties_json": rec.get("properties_json"),
                "import_batch_id": batch_val,
                "source_index": int(rec.get("source_index") or 0),
                "n_atoms": int(rec.get("n_atoms") or 0),
                "has_3d": bool(rec.get("has_3d", False)),
                "has_hs": bool(rec.get("has_hs", False)),
                "is_minimized": bool(rec.get("is_minimized", False)),
                "conformer_count": int(rec.get("conformer_count") or 0),
                "pains_matches_json": _pains_to_json(pains_val),
                "pains_any": _pains_any(_pains_to_json(pains_val)),
                "extra_data_json": _json_dump(extra_val, "{}"),
                "smiles": str(rec.get("smiles") or ""),
                "inchikey": str(rec.get("inchikey") or ""),
            }
            for col_name_d, col_type in DESCRIPTOR_COLUMNS:
                val = rec.get(col_name_d)
                row[col_name_d] = _opt_float(val) if pa.types.is_floating(col_type) else _opt_int(val)
            rows.append(row)

        for slot in STRUCTURE_SLOTS:
            StructureStore(self.db).write(slot, {mid: rec[f"{slot}_structure"] for rec, mid in zip(records, seq_ids)
                                                 if rec.get(f"{slot}_structure") is not None})
        entity_ids = self._commit_part(rows, mtype=mtype, col_name=col_name, ver=ver, folder=folder,
                                       shard_size=shard_size, union_mask=union_mask,
                                       scope=int(import_batch_id) if import_batch_id else None,
                                       writer=publisher[1] if publisher else None,
                                       return_ids=publisher is None)
        # Rows that arrive excluded (a record copied as is) are cut like any other.
        self._route_marks([{**rec, "id": mid} for rec, mid in zip(records, seq_ids) if rec.get("excluded")])
        return seq_ids, entity_ids

    def _commit_part(self, rows: list[dict] | pa.Table, *, mtype: str, col_name: str, ver: int, folder: Path,
                     shard_size: int, union_mask: int, scope: int | None, return_ids=True, writer=None) -> list[int]:
        """``rows`` (MOLECULE_SCHEMA) as one part committed into version ``ver`` of ``col_name``;
        their physical entity ids, in order."""
        tmp_dir = folder / f".tmp-{uuid4().hex}"  # its own: removed once the part is in
        tmp_dir.mkdir(parents=True, exist_ok=True)
        part_path = tmp_dir / f"part-{uuid4().hex}.arrows"
        entity_ids: list[int] = []
        try:
            chunk_sizes = write_part(part_path, rows, molecule_type=mtype, shard_size=shard_size, scope=scope)
            library = Table.versioned(self.db, col_name)
            receipt = Table.part_receipt(part_path, role=col_name, generation_id=ver, part=uuid4().hex)
            if writer is not None and receipt["end"] > MAX_FILE_BYTES:
                if len(rows) < 2:
                    raise ValueError("A single molecule exceeds the Strata container size limit.")
                split = sum(chunk_sizes[:len(chunk_sizes) // 2]) or len(rows) // 2
                for part in (rows[:split], rows[split:]):
                    entity_ids.extend(self._commit_part(
                        part, mtype=mtype, col_name=col_name, ver=ver, folder=folder, shard_size=shard_size,
                        union_mask=union_mask, scope=scope, return_ids=return_ids, writer=writer))
                return entity_ids
            with (nullcontext(writer) if writer is not None else
                  library.part_writer(folder, version=ver, index_summary=_molecule_index_summary)) as publisher:
                (res,) = publisher.commit([receipt], role_mask=union_mask)
                if res.get("error"):
                    raise RuntimeError(res["error"])
                if return_ids:
                    for sid, count in zip(res.get("shards") or (), chunk_sizes):
                        cid, shard_idx = split_shard_id(sid)
                        entity_ids.extend(pack_entity_id(cid, shard_idx, row_idx) for row_idx in range(count))
        finally:
            Table.file(part_path).unlink()
            with suppress(OSError):
                tmp_dir.rmdir()
        return entity_ids

    def repack(self, *, min_dead: float = 0.0, part_rows: int = 65536) -> dict[str, int]:
        """Rewrite the base rows of each molecule collection without its deleted molecules.

        A deletion is a tombstone in ``molecule_state``: the immutable base containers keep the
        row (and its record bytes) until this. A collection whose deleted rows are more than
        ``min_dead`` of its rows (any, at 0) gets a new version holding only the live ones, ids
        kept and in id order, then made the active one. Each row takes its current state and
        effective role with it, so the new containers' role masks prune as before. Excluded
        molecules stay: a cut is undone by including them again, not by importing them again.

        Changes the physical entity ids: only when no job reads the molecules (the caller's
        check). The version it replaces, and its files, go at once. Returns, per collection
        repacked, the rows dropped."""
        gone = self.state.deleted()
        if not gone:
            return {}
        dropped: dict[str, int] = {}
        for mtype, (col_name, directory) in MOLECULE_COLLECTIONS.items():
            library = Table.versioned(self.db, col_name)
            # Every live shard, in id order: the pager wants the new shards disjoint and ascending.
            shards, total = [], 0
            for crow in library.files():
                file = Table.file(crow["path"])
                for entry in file.index.slice(0, crow["n_rows"]).to_pylist():
                    if not entry["retired"]:
                        first = _json_load(entry["meta"], {}).get("first_id", 0)
                        shards.append((first, int(crow["id"]), file, entry))
                        total += int(entry["n_records"]) + int(entry["n_dropped"])
            dead = sum(int(gone.contains(batch["id"].to_numpy()).sum())
                       for batch in self._molecule_batches(
                           molecule_types=[mtype], include_excluded=True, columns=("id",), derive_ro5=False,
                           overlays=(None, None), roles={}))
            if not dead or dead <= min_dead * total:
                continue
            shards.sort(key=lambda item: item[0])
            new_ver = library.new_version(step="repack")
            layout = for_project(self.db)
            folder = layout.root(col_name) if layout is not None else None
            if folder is None:
                folder = Path(self.db.db_path).parent / "data" / directory / f"v{int(new_ver)}"
            folder = Path(folder)
            folder.mkdir(parents=True, exist_ok=True)
            names = MOLECULE_SCHEMA.names
            parts = []
            n_rows = 0

            def flush() -> None:
                nonlocal n_rows
                table = pa.concat_tables(parts).cast(MOLECULE_SCHEMA)
                mask = int(np.bitwise_or.reduce(pc.unique(table["role_mask"]).drop_null().to_numpy(), initial=0))
                batches = pc.unique(table["import_batch_id"])
                scope = batches[0].as_py() if len(batches) == 1 else None
                self._commit_part(table, mtype=mtype, col_name=col_name, ver=new_ver, folder=folder,
                                  shard_size=MOLECULE_SHARD_SIZES[mtype], union_mask=mask, scope=scope or None,
                                  return_ids=False)
                parts.clear()
                n_rows = 0

            with self.db.publish():
                # Each row as it reads now (state and role merged in), deleted ones left out.
                for batch in self._molecule_batches(
                        include_excluded=True, columns=names, derive_ro5=False,
                        sources=((cid, file, [entry]) for _first, cid, file, entry in shards)):
                    parts.append(batch.sort_by("id").select(names))
                    n_rows += batch.num_rows
                    if n_rows >= part_rows:
                        flush()
                if n_rows:
                    flush()
                library.publish(new_ver, replace_parent=True)
            dropped[col_name] = int(dead)
        return dropped

    def append(
        self,
        records: Sequence[Mapping[str, Any]],
        *,
        molecule_type: str = MoleculeType.SMALL_MOLECULE,
        role_mask: int | None = None,
        default_role_mask: int = ROLE_LIGAND,
        import_batch_id: int = 0,
        publisher=None,
    ) -> list[int]:
        """Append homogeneous molecules and return their sequential ``id``s (stable across repacks)."""
        if not records:
            return []
        effective_default = default_role_mask if role_mask is None else int(role_mask)
        mtype = _normalize_mol_type(molecule_type)
        with self.db.publish():
            seq_ids, _entity_ids = self._write_typed_batch(
                records, mtype=mtype, effective_default_mask=effective_default, import_batch_id=import_batch_id,
                publisher=publisher,
            )
        return seq_ids

    @contextmanager
    def bulk_publisher(self, molecule_type: str, *, shard_rows: int | None = None):
        """Keep a publisher open across write batches of a single import transaction, in a folder of
        its own: it holds the lock all along, which a job writing the collection meanwhile would meet."""
        version = molecule_version(self.db, molecule_type, shard_rows=shard_rows)
        collection, generation, folder, _shard_size = version
        library = Table.versioned(self.db, collection)
        with library.part_writer(folder, segment=uuid4().hex, version=generation,
                                 index_summary=_molecule_index_summary, isolated=True) as writer:
            yield version, writer

    def append_records(
        self,
        records: Sequence[Mapping[str, Any]],
        *,
        default_molecule_type: str = MoleculeType.SMALL_MOLECULE,
        default_role_mask: int = ROLE_LIGAND,
        import_batch_id: int = 0,
        publishers: dict | None = None,
    ) -> list[int]:
        """Append possibly mixed-type molecule rows, routing each to its typed container.

        Returns sequential positive integer ``id``s in the exact input order. ``publishers``: the
        job's own folders by molecule type, named here the first time a type comes. Each job's
        container sits in a folder of its own, so two jobs writing one collection at once (ligands
        imported while the receptors bring their cofactors) never meet on its lock; and each commit
        appends to it instead of making a container of its own.
        """
        if not records:
            return []
        groups: dict[str, list[tuple[int, Mapping[str, Any]]]] = {}
        for idx, rec in enumerate(records):
            mtype = _normalize_mol_type(rec.get("molecule_type") or default_molecule_type)
            groups.setdefault(mtype, []).append((idx, rec))
        out_ids = [0] * len(records)
        with self.db.publish():
            for mtype, indexed in groups.items():
                sub_rows = [r for _, r in indexed]
                writer = nullcontext()
                if publishers is not None:
                    # Version and writer resolved for this commit only: a rollback takes back what
                    # it made (the collection's first version, the container), which state kept
                    # from the last commit would not know. Only the folder's name is the job's.
                    version = molecule_version(self.db, mtype)
                    writer = Table.versioned(self.db, version[0]).part_writer(
                        version[2], segment=publishers.setdefault(mtype, uuid4().hex), version=version[1],
                        index_summary=_molecule_index_summary, isolated=True, append_in_publication=True)
                with writer as opened:
                    sub_ids, _eids = self._write_typed_batch(
                        sub_rows, mtype=mtype, effective_default_mask=default_role_mask,
                        import_batch_id=import_batch_id, publisher=None if opened is None else (version, opened),
                    )
                for (orig_idx, _), mid in zip(indexed, sub_ids):
                    out_ids[orig_idx] = mid
        return out_ids

    def _state_map(self, ids=None, columns=None) -> tuple[pa.Table | None, pa.Array | None]:
        """``(state rows, deleted ids)`` (`state_overlay`); ``ids`` limits the read to those molecules."""
        if ids is not None and not isinstance(ids, np.ndarray):
            ids = sorted(ids)
        return state_overlay(self.state, columns, ids=ids if ids is not None and len(ids) else None)

    def update(self, patches: Sequence[Mapping[str, Any]]) -> int:
        """Apply sparse field updates to existing molecules via ``molecule_state``."""
        if not patches:
            return 0
        with self.db.publish():
            return self._update(patches)

    def write_table(self, table: pa.Table) -> int:
        """State columns (`MOLECULE_STATE_SCHEMA`) of molecules that exist, as a table: what `update`
        does row by row for patches of any columns. A column the table does not have keeps its value."""
        groups = {STATE_GROUP_OF[name] for name in table.column_names if name != "id"}
        missing = [f.name for g in groups for f in STATE_GROUPS[g] if f.name not in table.column_names]
        if "pains_any" in missing or "pains_matches_json" in missing:
            raise ValueError("the PAINS matches and their flag are written together")
        held = pa.concat_tables([batch.select(["id", *missing]) for batch in self._molecule_batches(
            ids=IdSet.from_ids(table["id"].to_numpy()), include_excluded=True, columns=("id", *missing), derive_ro5=False)]
            or [pa.table({"id": pa.array([], pa.int64()), **{name: pa.nulls(0) for name in missing}})]).combine_chunks()
        at = pc.index_in(table["id"], value_set=held["id"]).combine_chunks()
        if at.null_count:  # deleted while the job ran
            table, at = table.filter(at.is_valid()), at.drop_null()
        for name in missing:  # a group replaces the molecule's own columns together
            table = table.append_column(name, pc.take(held[name], at))
        with self.db.publish():
            for group in groups:
                self.state.write(group, table.select(["id", *(f.name for f in STATE_GROUPS[group])]))
        return table.num_rows

    def _update(self, patches: Sequence[Mapping[str, Any]]) -> int:
        patches = self._route_structures(self._route_marks(patches))
        target_ids = {int(p["id"]) for p in patches if p.get("id") is not None}
        if not target_ids:
            return 0
        current = {
            int(row["id"]): row
            for batch in self._molecule_batches(include_excluded=True, ids=target_ids)
            for row in batch.to_pylist()
        }
        upserts: dict[str, list[dict]] = defaultdict(list)
        current_done: set[int] = set()
        role_changes: dict[int, int] = {}
        role_containers: dict[int, int] = {}
        for patch in patches:
            mid = _opt_int(patch.get("id"))
            if mid is None or mid not in current:
                continue
            merged = dict(current[mid])
            # Track role updates if is_ligand/is_receptor/role_mask present
            if any(k in patch for k in ("role_mask", "is_ligand", "is_receptor")):
                mask = int(merged.get("role_mask") or 0)
                if "role_mask" in patch and patch["role_mask"] is not None:
                    mask = int(patch["role_mask"]) & 0xFF
                else:
                    if "is_ligand" in patch:
                        mask = (mask | ROLE_LIGAND) if patch["is_ligand"] else (mask & ~ROLE_LIGAND)
                    if "is_receptor" in patch:
                        mask = (mask | ROLE_RECEPTOR) if patch["is_receptor"] else (mask & ~ROLE_RECEPTOR)
                role_changes[mid] = mask
                role_containers[mid] = unpack_entity_id(int(merged["entity_id"]))[0]
            for field_name in MOLECULE_STATE_SCHEMA.names:
                if field_name == "id":
                    continue
                if field_name == "pains_matches_json" and "pains_matches" in patch:
                    merged["pains_matches_json"] = _pains_to_json(patch["pains_matches"])
                elif field_name == "extra_data_json" and "extra_data" in patch:
                    merged["extra_data_json"] = _json_dump(patch["extra_data"], "{}")
                elif field_name in patch:
                    merged[field_name] = patch[field_name]
            state_row: dict[str, Any] = {
                "id": mid,
                "name": str(merged.get("name") or ""),
                "molecule_type": str(merged.get("molecule_type") or MoleculeType.UNKNOWN),
                "usage_class": str(merged.get("usage_class") or MoleculeUsageClass.GENERAL),
                "import_batch_id": _opt_int(merged.get("import_batch_id")),
                "has_stored": bool(merged.get("has_stored")),
                "has_current": bool(merged.get("has_current")),
                "properties_payload_id": _opt_int(merged.get("properties_payload_id")),
                "n_atoms": int(merged.get("n_atoms") or 0),
                "has_3d": bool(merged.get("has_3d", False)),
                "has_hs": bool(merged.get("has_hs", False)),
                "is_minimized": bool(merged.get("is_minimized", False)),
                "conformer_count": int(merged.get("conformer_count") or 0),
                "pains_matches_json": merged.get("pains_matches_json"),
                "pains_any": _pains_any(merged.get("pains_matches_json")),
                "extra_data_json": _json_dump(merged.get("extra_data_json"), "{}"),
                "properties_json": merged.get("properties_json"),
            }
            for col_name_d, col_type in DESCRIPTOR_COLUMNS:
                val = merged.get(col_name_d)
                state_row[col_name_d] = _opt_float(val) if pa.types.is_floating(col_type) else _opt_int(val)
            current[mid] = {**merged, **state_row}
            current_done.add(mid)
            fields = {{"pains_matches": "pains_matches_json", "extra_data": "extra_data_json"}.get(k, k) for k in patch}
            for group in {STATE_GROUP_OF[name] for name in fields if name in STATE_GROUP_OF}:
                upserts[group].append({"id": mid, **{f.name: state_row[f.name] for f in STATE_GROUPS[group]}})
        if role_changes:
            set_role_overrides(self.db, role_changes, containers=role_containers)
        for group, rows in upserts.items():  # a whole group per row: its columns replace the base together
            self.state.write(group, pa.Table.from_pylist(rows, schema=self.state.schema_of(group)))
        return len(current_done)

    def _route_structures(self, patches: Sequence[Mapping[str, Any]]) -> list[Mapping[str, Any]]:
        """Patches whose ``<slot>_structure`` (bytes, or None to clear) went to the `StructureStore`,
        left with the ``has_<slot>`` flag the molecule row keeps."""
        writes: dict[str, dict[int, Any]] = defaultdict(dict)
        out = []
        for patch in patches:
            keys = [slot for slot in STRUCTURE_SLOTS if f"{slot}_structure" in patch]
            if not keys or patch.get("id") is None:
                out.append(patch)
                continue
            patch = dict(patch)
            for slot in keys:
                value = patch.pop(f"{slot}_structure")
                writes[slot][int(patch["id"])] = value
                patch[f"has_{slot}"] = value is not None
            out.append(patch)
        for slot, structures in writes.items():
            StructureStore(self.db).write(slot, structures)
        return out

    def _route_marks(self, patches: Sequence[Mapping[str, Any]]) -> list[Mapping[str, Any]]:
        """Patches without ``excluded``/``exclusion_reason``/``in_set``: an exclusion becomes a cut
        per reason, an inclusion takes the ids out of their cuts; ``in_set`` follows the sets."""
        out, cut, back = [], defaultdict(list), []
        for patch in patches:
            if not MARK_FIELDS & patch.keys():
                out.append(patch)
                continue
            mid = _opt_int(patch.get("id"))
            if mid is not None and "excluded" in patch:
                (cut[str(patch.get("exclusion_reason") or "")] if patch["excluded"] else back).append(mid)
            rest = {k: v for k, v in patch.items() if k not in MARK_FIELDS}
            if rest.keys() - {"id"}:
                out.append(rest)
        if back:
            molecule_marks.include(self.db, back)
        for reason, ids in cut.items():
            molecule_marks.exclude(self.db, ids, reason)
        return out

    def deleted(self, ids: Iterable[int]) -> set[int]:
        """Those of ``ids`` a deletion holds: a tombstone keeps the ID, it is never handed out again."""
        ids = sorted({int(i) for i in ids})
        if not ids:
            return set()
        hit = self.state.deleted().contains(np.array(ids, dtype=np.int64))
        return {i for i, gone in zip(ids, hit) if gone}

    def delete(self, ids: Sequence[int]) -> int:
        """Soft-delete molecules by sequential ``id`` via ``molecule_state`` tombstones."""
        clean = [int(x) for x in ids if x is not None]
        return self.state.delete(clean) if clean else 0

    def set_roles(self, overrides: Mapping[int, int], *, reason: str = "") -> int | None:
        """Override ``role_mask`` for specific molecules (sequential ``id`` or physical ``entity_id``).

        Overrides are stored by sequential ``id``, so they survive a repack of the containers.
        """
        if not overrides:
            return None
        wanted = {int(k): int(v) & 0xFF for k, v in overrides.items()}
        resolved: dict[int, int] = {}
        containers: dict[int, int] = {}
        for batch in self._molecule_batches(ids=set(wanted), include_excluded=True, columns=("id",)):
            for mid, eid in zip(batch["id"].to_pylist(), batch["entity_id"].to_pylist()):
                mask = wanted.get(int(mid), wanted.get(int(eid)))
                resolved[int(mid)] = mask
                containers[int(mid)] = unpack_entity_id(int(eid))[0]
        return set_role_overrides(self.db, resolved, containers=containers, reason=reason) if resolved else None

    def logical_ids(self, ids: Iterable[int]) -> list[int]:
        """Sequential ``id``s for ``ids``; physical ``entity_id``s are resolved, order kept."""
        out = [int(i) for i in ids]
        physical = {i for i in out if is_entity_id(i)}
        if not physical:
            return out
        mapping = {
            int(eid): int(mid)
            for batch in self._molecule_batches(ids=physical, include_excluded=True, columns=("id",))
            for mid, eid in zip(batch["id"].to_pylist(), batch["entity_id"].to_pylist())
        }
        return [mapping.get(i, i) if i in physical else i for i in out]

    def _molecule_batches(
        self,
        *,
        role_mask_any: int | None = None,
        molecule_types: Sequence[str] | None = None,
        include_excluded: bool = False,
        columns: Sequence[str] | None = None,
        ids: IdSet | set[int] | None = None,
        sources=None,
        overlays=None,
        roles=None,
        shard_selected=None,
        batch_shards: int = 128,
        derive_ro5: bool = True,
    ) -> Iterator[pa.Table]:
        include_ro5 = derive_ro5 or columns is None or "ro5_violations" in columns
        fields = MOLECULE_TABLE_SCHEMA if columns is None else pa.schema([
            MOLECULE_SCHEMA.field(name) if name in _CONTAINER_ONLY else MOLECULE_TABLE_SCHEMA.field(name)
            for name in dict.fromkeys((*columns, "id", "entity_id", "role_mask",
                                       "is_ligand", "is_receptor", "is_reference",
                                       *(("ro5_violations",) if include_ro5 else ())))
        ])
        read_cols = [name for name in fields.names if name in MOLECULE_SCHEMA.names]
        marked = MARK_FIELDS & {*fields.names, *(() if include_excluded else ("excluded",))}
        marks = molecule_marks.Marks(self.db, marked) if marked else None
        if include_ro5:
            read_cols.extend(name for name in ("mw", "logp", "hbd", "hba") if name not in read_cols)
        if "pains_any" in read_cols and "pains_matches_json" not in read_cols:
            read_cols.append("pains_matches_json")  # rows written before the flag existed derive it

        # ``ids``: an IdSet (sequential ids, sorted, no Python ints) or a set that may mix in
        # entity ids (older sidecars and physical lookups).
        if isinstance(ids, IdSet):
            logical, entities = ids.ids(), []
        elif ids:
            logical = np.array(sorted(i for i in ids if not is_entity_id(i)), dtype=np.int64)
            entities = [i for i in ids if is_entity_id(i)]
        else:
            logical, entities = np.zeros(0, np.int64), []
        ids = bool(len(logical) or entities) if ids is not None else None  # from here on: "a lookup"
        if overlays is None and ids and not entities:
            overlays = self._state_map(logical, read_cols)
        state, deleted = (None, None) if overlays is None else overlays
        if overlays is None:
            read_state = _state_reader(self.state, read_cols)
        roles = active_role_overrides(self.db) if roles is None else roles
        # Overrides are keyed by sequential id; older sidecars hold entity ids.
        by_id = {k: v for k, v in roles.items() if not is_entity_id(k)}
        by_entity = {k: v for k, v in roles.items() if is_entity_id(k)}
        override_ids = pa.array(list(by_id), type=pa.int64()) if by_id else None
        override_masks = pa.array(list(by_id.values()), type=pa.uint8()) if by_id else None
        legacy_ids = pa.array(list(by_entity), type=pa.uint64()) if by_entity else None
        legacy_masks = pa.array(list(by_entity.values()), type=pa.uint8()) if by_entity else None
        wanted_ids = pa.array(logical, type=pa.int64()) if ids else None
        wanted_entities = pa.array(entities, type=pa.uint64()) if ids else None
        physical = {}
        if wanted_entities is not None:
            for eid in wanted_entities.to_pylist():
                cid, shard, _ = unpack_entity_id(eid)
                physical.setdefault(cid, set()).add(shard)
        def covers_id(entry):
            bounds = json.loads(entry.get("meta") or "{}")
            if "first_id" not in bounds or "last_id" not in bounds:
                return bool(len(logical))
            at = int(np.searchsorted(logical, int(bounds["first_id"])))
            return at < len(logical) and logical[at] <= int(bounds["last_id"])

        if sources is None:
            def all_sources():
                types = [_normalize_mol_type(t) for t in molecule_types] if molecule_types else MOLECULE_COLLECTIONS
                for mtype in types:
                    col_name, _directory, _shard_size = self.collection_info(mtype)
                    library = Table.versioned(self.db, col_name)
                    for crow in library.files(role_mask_any=role_mask_any, summary=True):
                        cid = int(crow["id"])
                        if ids and cid not in physical:
                            if not len(logical):
                                continue
                            bounds = _json_load(crow.get("summary_json"), {})
                            if "first_id" in bounds:
                                at = int(np.searchsorted(logical, int(bounds["first_id"])))
                                if at == len(logical) or logical[at] > int(bounds["last_id"]):
                                    continue
                        file = Table.file(crow["path"])
                        index = file.index.slice(0, crow["n_rows"])
                        near = shards_with_ids(crow, logical) if ids and not physical else None
                        yield cid, file, (index if near is None else index.take(near)).to_pylist()
            sources = all_sources()

        for cid, file, entries in sources:
            available = set(file.schema.names)
            projection = [name for name in read_cols if name in available]
            entries = [
                entry for entry in entries if not entry["retired"]
                and (not ids or int(entry["shard"]) in physical.get(cid, ()) or covers_id(entry))
                and (shard_selected is None or shard_selected(entry))
                and (include_excluded or not marks.hides(entry))
            ]
            for start in range(0, len(entries), batch_shards):
                group = entries[start:start + batch_shards]
                base = file.read(group, projection)
                n = base.num_rows
                data = {
                    name: base[name] if name in available else pa.nulls(n, MOLECULE_SCHEMA.field(name).type)
                    for name in read_cols
                }
                positions = []
                for entry in group:
                    count = int(entry["n_records"]) + int(entry["n_dropped"])
                    shard = int(entry["shard"])
                    eid = pack_entity_id(cid, shard, 0)
                    positions.append(np.arange(eid, eid + count, dtype=np.uint64))
                entity_ids = pa.array(np.concatenate(positions), type=pa.uint64())
                data["entity_id"] = entity_ids
                missing_id = pc.equal(pc.fill_null(data["id"], 0), 0)
                data["id"] = pc.if_else(missing_id, pc.cast(entity_ids, pa.int64()), data["id"])
                keep = None
                if ids:
                    keep = pc.or_(pc.is_in(data["id"], value_set=wanted_ids),
                                  pc.is_in(entity_ids, value_set=wanted_entities))
                    if not pc.any(keep).as_py():
                        continue
                if overlays is None:
                    keys = data["id"] if keep is None else data["id"].filter(keep)
                    state, deleted = read_state(keys)
                if deleted is not None:
                    live = pc.invert(pc.is_in(data["id"], value_set=deleted))
                    keep = live if keep is None else pc.and_(keep, live)
                if keep is not None and not pc.any(keep).as_py():
                    continue
                if ids:  # a few rows of each batch: only they go on
                    data = {name: value.filter(keep) for name, value in data.items()}
                    entity_ids, keep = data["entity_id"], None
                if state is not None:
                    index = pc.index_in(data["id"], value_set=state["id"])
                    for name in state.column_names:
                        if name != "id" and name in data:
                            has = pc.fill_null(pc.take(state[HAS + STATE_GROUP_OF[name]], index), False)
                            data[name] = pc.if_else(has, pc.take(state[name], index), data[name])
                effective_roles = pc.fill_null(data["role_mask"], 0)
                if legacy_ids is not None:
                    effective_roles = pc.coalesce(
                        pc.take(legacy_masks, pc.index_in(entity_ids, value_set=legacy_ids)), effective_roles)
                if override_ids is not None:
                    effective_roles = pc.coalesce(
                        pc.take(override_masks, pc.index_in(data["id"], value_set=override_ids)), effective_roles)
                data["role_mask"] = effective_roles
                for name, flag in (("is_ligand", ROLE_LIGAND), ("is_receptor", ROLE_RECEPTOR),
                                   ("is_reference", ROLE_REFERENCE)):
                    data[name] = pc.not_equal(pc.bit_wise_and(effective_roles, flag), 0)
                if marks is not None:
                    marks.apply(data)
                if not include_excluded:
                    visible = pc.invert(data["excluded"])
                    keep = visible if keep is None else pc.and_(keep, visible)
                if role_mask_any is not None:
                    selected = pc.not_equal(pc.bit_wise_and(effective_roles, int(role_mask_any)), 0)
                    keep = selected if keep is None else pc.and_(keep, selected)
                if include_ro5:
                    data["ro5_violations"] = ro5_violations_column(data)
                if "pains_any" in data:
                    data["pains_any"] = pc.coalesce(data["pains_any"], pains_any_column(data["pains_matches_json"]))
                table = pa.Table.from_arrays([data[field.name] for field in fields], schema=fields)
                yield table if keep is None else table.filter(keep)

    def iter_molecules(
        self,
        *,
        role_mask_any: int | None = None,
        molecule_types: Sequence[str] | None = None,
        include_excluded: bool = False,
        columns: Sequence[str] | None = None,
    ) -> Iterator[dict[str, Any]]:
        for batch in self._molecule_batches(role_mask_any=role_mask_any, molecule_types=molecule_types,
                                            include_excluded=include_excluded, columns=columns):
            yield from batch.to_pylist()

    def iter_records(
        self,
        *,
        role_mask_any: int | None = None,
        molecule_types: Sequence[str] | None = None,
        include_excluded: bool = True,
    ) -> Iterator[MoleculeRecord]:
        for row in self.iter_molecules(
            role_mask_any=role_mask_any,
            molecule_types=molecule_types,
            include_excluded=include_excluded,
        ):
            yield _molecule_record_from_dict(row)

    def get(self, mol_id: int) -> MoleculeRecord | None:
        return self.get_many((mol_id,)).get(int(mol_id))

    def get_many(self, mol_ids: Sequence[int]) -> dict[int, MoleculeRecord]:
        wanted = {int(i) for i in mol_ids if i is not None}
        if not wanted:
            return {}
        out: dict[int, MoleculeRecord] = {}
        for table in self._molecule_batches(include_excluded=True, ids=wanted):
            for row in table.to_pylist():
                record = _molecule_record_from_dict(row)
                for key in (row["id"], row["entity_id"]):
                    if key in wanted:
                        out[key] = record
            if len(out) == len(wanted):
                break
        return out

    def properties(self, mol_id: int) -> dict[str, str]:
        """The molecule's properties as imported (SD tags, a table's extra columns); {} if none."""
        for table in self._molecule_batches(include_excluded=True, ids={int(mol_id)},
                                            columns=("properties_json",), derive_ro5=False):
            for value in table.column("properties_json").to_pylist():
                return dict(_json_load(value, {}) or {})
        return {}

    def find_by_batch_source(
        self,
        pairs: Iterable[tuple[int | None, int]],
        *,
        role_mask_any: int | None = ROLE_LIGAND,
    ) -> dict[tuple[int | None, int], int]:
        wanted = {(None if b is None else int(b), int(idx)) for b, idx in pairs}
        if not wanted:
            return {}
        found: dict[tuple[int | None, int], int] = {}
        for row in self.iter_molecules(
            role_mask_any=role_mask_any,
            include_excluded=True,
            columns=("id", "import_batch_id", "source_index"),
        ):
            key = (_opt_int(row.get("import_batch_id")), int(row.get("source_index") or 0))
            if key in wanted:
                found[key] = int(row["id"])
        return found

    def get_record(self, entity_id: int) -> MoleculeRecord | None:
        return self.get(int(entity_id))

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> MoleculeRecord:
        return _molecule_record_from_dict(row)

    def table(
        self,
        *,
        role_mask_any: int | None = None,
        molecule_types: Sequence[str] | None = None,
        include_excluded: bool = True,
        columns: Sequence[str] | None = None,
        ids: IdSet | set[int] | None = None,
    ) -> pa.Table:
        """Read live molecules into Arrow without converting every cell to Python. ``columns``:
        only these (plus the id and role columns); None: all. ``ids``: only these (None: all)."""
        batches = [] if ids is not None and not len(ids) else list(self._molecule_batches(
            role_mask_any=role_mask_any, molecule_types=molecule_types, include_excluded=include_excluded,
            columns=columns, ids=ids, derive_ro5=columns is None or "ro5_violations" in columns))
        if batches:
            return pa.concat_tables(batches)
        if columns is None:
            return MOLECULE_TABLE_SCHEMA.empty_table()
        names = dict.fromkeys((*columns, "id", "entity_id", "role_mask", "is_ligand", "is_receptor",
                               "is_reference", "ro5_violations"))
        return pa.schema([MOLECULE_TABLE_SCHEMA.field(n) for n in names]).empty_table()

    def reader(self, *, columns: Sequence[str] | None = None) -> pa.RecordBatchReader:
        """`table` (every molecule, excluded too) as a one-pass stream: one batch in memory at a time."""
        batches = (batch for table in self._molecule_batches(
            include_excluded=True, columns=columns, derive_ro5=columns is None or "ro5_violations" in columns,
        ) for batch in table.to_batches())
        first = next(batches, None)
        if first is None:
            return self.table(columns=columns).to_reader()
        return pa.RecordBatchReader.from_batches(first.schema, chain([first], batches))

    def count(
        self,
        *,
        role_mask_any: int | None = None,
        molecule_types: Sequence[str] | None = None,
        include_excluded: bool = False,
    ) -> int:
        return sum(batch.num_rows for batch in self._molecule_batches(
            role_mask_any=role_mask_any, molecule_types=molecule_types,
            include_excluded=include_excluded, columns=(),
        ))


# ---------------------------------------------------------------------------
# MoleculeModelStore & MoleculeRepresentationStore
# ---------------------------------------------------------------------------

class RowStore:
    """A store of plain rows: one `Table` (ms_flow) of one group. A subclass names its table, columns
    and natural key (`upsert` finds the id of a row that brings none by it) and normalises a row."""

    NAME: str
    FOLDER: str
    SCHEMA: pa.Schema
    KEY: tuple[str, ...] = ()

    def __init__(self, project_db):
        self.db = resolve_project_store(project_db)
        self.rows = Table(self.db, self.NAME, {"rows": [f for f in self.SCHEMA if f.name != "id"]},
                          key=self.KEY, folder=self.FOLDER)

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        raise NotImplementedError

    def upsert(self, rows: Sequence[Mapping[str, Any]], *, segment: str = "") -> list[int]:
        """Write whole rows; their ids, in order."""
        if not rows:
            return []
        return self.rows.upsert(pa.Table.from_pylist([self._row(r) for r in rows], schema=self.SCHEMA),
                                segment=segment).tolist()

    def delete(self, ids: Iterable[int]) -> int:
        return self.rows.delete([int(i) for i in ids])

    def table(self, columns: Iterable[str] | None = None, *, where=None, ids: IdSet | None = None) -> pa.Table:
        """The rows in id order, ``columns`` (all by default) of the schema."""
        names = self.SCHEMA.names if columns is None else [n for n in self.SCHEMA.names if n in set(columns)]
        return self.rows.read(names, where=where, ids=ids).select(names)

    def _where(self, **filters) -> Expr | None:
        """Equal to each value, in it when a list; None is not filtered."""
        terms = [col(k).isin(v) if isinstance(v, (list, tuple, set)) else col(k) == v
                 for k, v in filters.items() if v is not None]
        return all_of(terms) if terms else None

    def _find(self, **filters) -> list[dict[str, Any]]:
        return self.table(where=self._where(**filters)).to_pylist()

    def get(self, row_id: int):
        rows = self.table(ids=IdSet.from_ids([int(row_id)])).to_pylist()
        return self.to_record(rows[0]) if rows else None

    def list_records(self, **kwargs) -> list:
        return [self.to_record(r) for r in self.list(**kwargs)]


class MoleculeModelStore(RowStore):
    """A molecule's models (imported, predicted, built conformers): the rows, and their bytes
    in their own grouped table keyed by model id (the rows are read whole). A model that is
    the molecule's own structure holds no bytes: ``slot`` names it (``stored`` never changes;
    ``current`` only for a Build, which the next Build replaces)."""

    NAME, FOLDER, SCHEMA = "molecule_models", "molecules/models", MOLECULE_MODEL_SCHEMA

    def __init__(self, project_db):
        super().__init__(project_db)
        # `data`: what came with the model (an ESMFold run: its metrics and PAE, JSON).
        self.bytes = Table.grouped(self.db, "model_bytes", {
            "structure": [pa.field("structure", pa.large_binary())],
            "data": [pa.field("data", pa.large_binary())],
        }, folder="molecules/models", span=1024)

    def upsert(self, rows: Sequence[Mapping[str, Any]]) -> list[int]:
        """Rows: ``molecule_id``, ``source``, ``build``, and either ``slot`` or ``structure``
        (Payload | PayloadPart | (bytes, kind)), plus an optional ``data`` (Payload | bytes | str)."""
        return self.write_table(molecule_model_table(rows)).tolist() if rows else []

    def write_table(self, table: pa.Table) -> np.ndarray:
        """`upsert` of a `molecule_model_table`; the rows' ids, in order."""
        with self.db.publish():
            ids = self.rows.upsert(table.select(self.SCHEMA.names))
            for group in self.bytes.groups:
                if table[group].null_count < table.num_rows:
                    has = pc.is_valid(table[group])
                    self.bytes.write(group, {"id": pa.array(ids).filter(has.combine_chunks()), group: table[group].filter(has)})
        return ids

    def prune_superseded(self) -> int:
        """Delete the Build rows a later Build replaced; returns how many. A molecule keeps its
        original (imported, predicted, NMR) rows and the rows of its latest Build (an ETKDG ensemble
        is one Build: its rows share a `build` token). Run when idle: one read of the collection,
        not one per Build."""
        rows = self.table(("id", "molecule_id", "source", "build"))
        rows = rows.filter(pc.is_in(rows["source"], pa.array(sorted(ModelSource.BUILT)))).to_pylist()
        latest: dict[int, int] = {}
        for r in rows:
            build = r["build"] if r["build"] is not None else r["id"]
            latest[r["molecule_id"]] = max(build, latest.get(r["molecule_id"], build))
        stale = [r["id"] for r in rows if (r["build"] if r["build"] is not None else r["id"]) < latest[r["molecule_id"]]]
        if not stale:
            return 0
        with self.db.publish():
            return self.delete(stale)

    def delete(self, ids: Iterable[int]) -> int:
        ids = {int(i) for i in ids}
        self.drop_bytes(ids)
        return super().delete(ids)

    def drop_bytes(self, ids: Iterable[int]) -> None:
        """The bytes of models whose rows are gone (`delete`, or a cascade)."""
        arr = np.array(sorted({int(i) for i in ids}), dtype=np.int64)
        held = sorted({int(i) for g in ("structure", "data") for i in arr[self.bytes.presence(g).contains(arr)]})
        if held:
            self.bytes.delete(held)

    def list(
        self,
        *,
        molecule_id: int | None = None,
        molecule_ids: Sequence[int] | None = None,
        sources: Sequence[str] | None = None,
    ) -> list[dict[str, Any]]:
        return self._find(molecule_id=_one_or_many(molecule_id, molecule_ids),
                          source=None if sources is None else list(sources))

    def _bytes(self, group: str, model_id: int) -> bytes | None:
        t = self.bytes.read([group], ids=IdSet.from_ids([int(model_id)]))
        return t[group][0].as_py() if t.num_rows else None

    def structure(self, model_id: int) -> tuple[bytes | None, str]:
        """The model's bytes and format, the molecule's when the model is its structure."""
        rows = self.table(ids=IdSet.from_ids([int(model_id)])).to_pylist()
        if not rows:
            return None, ""
        row = rows[0]
        if row["slot"]:
            return StructureStore(self.db).read([row["molecule_id"]], row["slot"]).get(int(row["molecule_id"]), (None, ""))
        return self._bytes("structure", model_id), row["kind"] or ""

    def data(self, model_id: int) -> bytes | None:
        return self._bytes("data", model_id)

    def has_data(self, model_ids: Iterable[int]) -> set[int]:
        arr = np.array(sorted({int(i) for i in model_ids}), dtype=np.int64)
        return {int(i) for i in arr[self.bytes.presence("data").contains(arr)]}

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> MoleculeModel:
        return MoleculeModel(
            id=_opt_int(row.get("id")),
            molecule_id=int(row["molecule_id"]),
            source=str(row.get("source") or ModelSource.IMPORTED),
            build=_opt_int(row.get("build")),
            slot=row.get("slot"),
            kind=row.get("kind"),
        )


REPR_TYPES = tuple(sorted(CODES["repr_type"]))


class MoleculeRepresentationStore:
    """1-D representations (SMILES, InChIKey, sequences...) keyed by molecule id, a group (one
    string column) per type, so a type is written, cleared and read on its own. Rows keep the
    ``{molecule_id, repr_type, value}`` shape for the readers."""

    def __init__(self, project_db):
        self.db = resolve_project_store(project_db)
        self.groups = Table.grouped(
            self.db, "representations", {t: [pa.field(t, pa.large_string())] for t in REPR_TYPES},
            folder="molecules/representations",
        )

    @staticmethod
    def _type(repr_type: Any) -> str:
        if str(repr_type) not in REPR_TYPES:
            raise ValueError(f"unknown representation type {repr_type!r}")
        return str(repr_type)

    def upsert(self, rows: Sequence[Mapping[str, Any]]) -> int:
        by_type: dict[str, dict[int, str]] = defaultdict(dict)
        for r in rows:
            by_type[self._type(r["repr_type"])][int(r["molecule_id"])] = str(r.get("value") or "")
        for t, values in by_type.items():
            ids = sorted(values)
            self.groups.write(t, {"id": ids, t: [values[i] for i in ids]})
        return len(rows)

    def _held(self, molecule_ids: Iterable[int], repr_type: str) -> list[int]:
        ids = np.array(sorted({int(m) for m in molecule_ids}), dtype=np.int64)
        return ids[self.groups.presence(repr_type).contains(ids)].tolist() if len(ids) else []

    def clear(self, molecule_ids: Iterable[int]) -> None:
        """The structure changed: every representation of these molecules is unknown again."""
        molecule_ids = list(molecule_ids)
        for t in REPR_TYPES:
            if ids := self._held(molecule_ids, t):
                self.groups.write(t, {"id": ids, t: [None] * len(ids)})

    def delete(self, molecule_ids: Iterable[int]) -> None:
        """The molecules are gone (their ids never come back)."""
        molecule_ids = list(molecule_ids)
        if held := sorted({i for t in REPR_TYPES for i in self._held(molecule_ids, t)}):
            self.groups.delete(held)

    def table(self, *, molecule_ids: Sequence[int] | None = None,
              repr_types: Sequence[str] | None = None) -> pa.Table:
        """``(molecule_id, repr_type, value)``: a row per molecule and type it has."""
        ids = None if molecule_ids is None else IdSet.from_ids(sorted({int(m) for m in molecule_ids}))
        parts = []
        for t in (REPR_TYPES if repr_types is None else [self._type(r) for r in repr_types]):
            got = self.groups.read([t], ids=ids)
            got = got.filter(pc.is_valid(got[t]))
            parts.append(pa.table({"molecule_id": got["id"], "repr_type": pa.repeat(t, got.num_rows),
                                   "value": got[t].cast(pa.string())}, schema=MOLECULE_REPR_SCHEMA))
        return pa.concat_tables(parts) if parts else MOLECULE_REPR_SCHEMA.empty_table()

    def list(
        self,
        *,
        molecule_id: int | None = None,
        molecule_ids: Sequence[int] | None = None,
        repr_type: str | None = None,
        repr_types: Sequence[str] | None = None,
    ) -> list[dict[str, Any]]:
        if molecule_id is not None:
            molecule_ids = [molecule_id]
        if molecule_ids is not None and not len(molecule_ids):
            return []
        return self.table(molecule_ids=molecule_ids,
                          repr_types=[repr_type] if repr_type is not None else repr_types).to_pylist()

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> MoleculeRepresentation:
        return MoleculeRepresentation(molecule_id=int(row["molecule_id"]), repr_type=str(row["repr_type"]),
                                      value=str(row.get("value") or ""))


# ---------------------------------------------------------------------------
# BindingSiteStore, ComplexStore, ActivityStore
# ---------------------------------------------------------------------------

class BindingSiteStore(RowStore):
    """Strata-backed binding site store (scales to 200k+ pockets across 50k+ receptors)."""

    NAME, FOLDER, SCHEMA = "binding_sites", "annotations/binding_sites", BINDING_SITE_SCHEMA
    KEY = ("molecule_id", "site_id")

    @staticmethod
    def _row(s: Mapping[str, Any]) -> dict[str, Any]:
        extra = s.get("extra_data") if "extra_data" in s else s.get("metadata")
        if extra is not None:
            extra_json = _json_dump(extra, "null")
        else:
            extra_json = next((str(s[k]) for k in ("extra_data_json", "metadata_json") if s.get(k) is not None), None)
        flex = s.get("flex_residues") if "flex_residues" in s else s.get("flex_residues_json", [])
        return {
            "id": _opt_int(s.get("id")),
            "molecule_id": int(s["molecule_id"] if "molecule_id" in s else s["receptor_entity_id"]),
            "site_id": str(s.get("site_id") or "") or None,  # null: a site no one named is always a new row
            "is_active": bool(s.get("is_active", False)),
            "name": str(s.get("name") or ""),
            "source": str(s.get("source") or BindingSiteSource.MANUAL),
            "source_ref": str(s.get("source_ref") or ""),
            "center_x": _opt_float(s.get("center_x")),
            "center_y": _opt_float(s.get("center_y")),
            "center_z": _opt_float(s.get("center_z")),
            "size_x": _opt_float(s.get("size_x")),
            "size_y": _opt_float(s.get("size_y")),
            "size_z": _opt_float(s.get("size_z")),
            "score": _opt_float(s.get("score")),
            "flex_residues_json": _json_dump(flex, "[]"),
            "extra_data_json": extra_json,
        }

    def list(
        self,
        *,
        molecule_id: int | None = None,
        molecule_ids: Sequence[int] | None = None,
        receptor_entity_id: int | None = None,
        source: str | None = None,
        is_active: bool | None = None,
    ) -> list[dict[str, Any]]:
        mid = molecule_id if molecule_id is not None else receptor_entity_id
        rows = self._find(molecule_id=_one_or_many(mid, molecule_ids), source=source, is_active=is_active)
        rows.sort(key=lambda r: (int(r["molecule_id"]), int(r["id"])))
        return rows

    def set_active(self, molecule_id: int, site_id: int | None) -> None:
        """One active site of the molecule (none when ``site_id`` is None)."""
        ids = self.table(["id"], where=col("molecule_id") == int(molecule_id))["id"]
        self.rows.upsert(pa.table({"id": ids, "is_active": pc.equal(ids, -1 if site_id is None else int(site_id))}))

    def set_site_active(self, site_id: int, active: bool) -> None:
        if self.get(site_id) is not None:
            self.rows.upsert(pa.table({"id": [int(site_id)], "is_active": [bool(active)]}))

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> BindingSite:
        extra = _json_load(row.get("extra_data_json"), None)
        return BindingSite(
            id=_opt_int(row.get("id")),
            molecule_id=int(row["molecule_id"]),
            is_active=bool(row.get("is_active", False)),
            name=str(row.get("name") or ""),
            source=str(row.get("source") or BindingSiteSource.MANUAL),
            source_ref=str(row.get("source_ref") or ""),
            center_x=_opt_float(row.get("center_x")),
            center_y=_opt_float(row.get("center_y")),
            center_z=_opt_float(row.get("center_z")),
            size_x=_opt_float(row.get("size_x")),
            size_y=_opt_float(row.get("size_y")),
            size_z=_opt_float(row.get("size_z")),
            flex_residues=_json_load(row.get("flex_residues_json"), []),
            extra_data=extra,
        )


class ComplexStore(RowStore):
    """Strata-backed receptor-ligand complex store."""

    NAME, FOLDER, SCHEMA = "complexes", "annotations/complexes", COMPLEX_SCHEMA
    KEY = ("receptor_molecule_id", "ligand_molecule_id", "purpose")

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        meta = r.get("metadata") if "metadata" in r else r.get("metadata_json", "{}")
        return {
            "id": _opt_int(r.get("id")),
            "name": str(r.get("name") or ""),
            "receptor_molecule_id": int(r["receptor_molecule_id"] if "receptor_molecule_id" in r else r["receptor_entity_id"]),
            "ligand_molecule_id": int(r["ligand_molecule_id"] if "ligand_molecule_id" in r else r["ligand_entity_id"]),
            "reference_receptor_payload_id": _opt_int(r.get("reference_receptor_payload_id")),
            "reference_ligand_payload_id": _opt_int(r.get("reference_ligand_payload_id")),
            "binding_site_id": _opt_int(r.get("binding_site_id")),
            "activity_id": _opt_int(r.get("activity_id")),
            "purpose": str(r.get("purpose") or ComplexPurpose.REDOCKING),
            "metadata_json": _json_dump(meta, "{}"),
        }

    def stream(
        self,
        *,
        receptor_molecule_id: int | None = None,
        receptor_entity_id: int | None = None,
        ligand_molecule_id: int | None = None,
        purposes: Sequence[str] | None = None,
        ids: Sequence[int] | None = None,
    ) -> Iterator[dict[str, Any]]:
        rid = receptor_molecule_id if receptor_molecule_id is not None else receptor_entity_id
        where = self._where(receptor_molecule_id=_one_or_many(rid, None),
                            ligand_molecule_id=_one_or_many(ligand_molecule_id, None),
                            purpose=None if purposes is None else list(purposes))
        selected = None if ids is None else IdSet.from_ids([int(i) for i in ids])
        for batch in self.rows.scan(where=where, ids=selected):
            yield from batch.to_pylist()

    def list(self, **filters) -> list[dict[str, Any]]:
        return list(self.stream(**filters))

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> ComplexRecord:
        return ComplexRecord(
            id=_opt_int(row.get("id")),
            name=str(row.get("name") or ""),
            receptor_molecule_id=int(row["receptor_molecule_id"]),
            ligand_molecule_id=int(row["ligand_molecule_id"]),
            reference_receptor_payload_id=_opt_int(row.get("reference_receptor_payload_id")),
            reference_ligand_payload_id=_opt_int(row.get("reference_ligand_payload_id")),
            binding_site_id=_opt_int(row.get("binding_site_id")),
            activity_id=_opt_int(row.get("activity_id")),
            purpose=str(row.get("purpose") or ComplexPurpose.REDOCKING),
            metadata_json=str(row.get("metadata_json") or "{}"),
        )


class ActivityStore(RowStore):
    """Strata-backed ligand experimental activity store."""

    NAME, FOLDER, SCHEMA = "ligand_activities", "annotations/activities", ACTIVITY_SCHEMA
    KEY = ("molecule_id", "activity_type")

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        return {
            "id": _opt_int(r.get("id")),
            "molecule_id": int(r["molecule_id"] if "molecule_id" in r else r["molecule_entity_id"]),
            "value": float(r["value"]),
            "unit": str(r.get("unit") if "unit" in r else (r.get("units") or "")),
            "activity_type": str(r.get("activity_type") if "activity_type" in r else (r.get("endpoint") or "")),
            "kind": str(r.get("kind") or "continuous"),
            "description": str(r.get("description") or ""),
            "source": str(r.get("source") or ""),
        }

    def insert(self, rows: Sequence[Mapping[str, Any]]) -> list[int]:
        """Add rows, however many their molecule and endpoint have already (``id`` given: that row);
        `upsert` rewrites the one there is."""
        first = allocate(self.db, len(rows)) if rows else 0
        return self.upsert([r if r.get("id") is not None else {**r, "id": first + i} for i, r in enumerate(rows)])

    def delete(self, ids: Iterable[int]) -> int:
        ids = [int(i) for i in ids]
        with self.db.publish():
            if ids:  # complexes that named them lose the pointer (RELATIONS)
                cascade_delete(self.db, "ligand_activities", {"id": ids})
            return super().delete(ids)

    def delete_for_molecules(self, molecule_ids: Sequence[int], *, activity_type: str | None = None) -> int:
        where = self._where(molecule_id=[int(m) for m in molecule_ids], activity_type=activity_type)
        return self.delete(self.rows.ids(where).ids().tolist())

    def list(
        self,
        *,
        activity_type: str | None = None,
        endpoint: str | None = None,
        molecule_id: int | None = None,
        molecule_ids: Sequence[int] | None = None,
        molecule_entity_id: int | None = None,
    ) -> list[dict[str, Any]]:
        mid = molecule_id if molecule_id is not None else molecule_entity_id
        rows = self._find(activity_type=activity_type if activity_type is not None else endpoint,
                          molecule_id=_one_or_many(mid, molecule_ids))
        return [{**r, "molecule_entity_id": r["molecule_id"], "endpoint": r["activity_type"]} for r in rows]

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> LigandActivity:
        return LigandActivity(
            id=_opt_int(row.get("id")),
            molecule_id=int(row["molecule_id"]),
            value=float(row["value"]),
            unit=str(row.get("unit") or ""),
            activity_type=str(row.get("activity_type") or ""),
            kind=str(row.get("kind") or "continuous"),
            description=str(row.get("description") or ""),
            source=str(row.get("source") or ""),
        )


# ---------------------------------------------------------------------------
# FingerprintStore & DescriptorBlockStore
# ---------------------------------------------------------------------------

class FingerprintStore:
    """Fingerprints keyed by molecule id, one container per kind (type, bits, radius): a kind is
    computed, cleared and dropped on its own. Containers are found through the catalog."""

    PREFIX = "fingerprints."

    def __init__(self, project_db):
        self.db = resolve_project_store(project_db)

    def _table(self, fp_type: str, nbits: int, radius_key: int):
        return Table.grouped(
            self.db, f"{self.PREFIX}{fp_type}.{int(nbits)}.{int(radius_key)}",
            {"bits": [pa.field("fp_binary", pa.large_binary())]},
            folder=f"properties/fingerprints/{fp_type}_{int(nbits)}_r{int(radius_key)}",
        )

    def kinds(self) -> list[tuple[str, int, int]]:
        """``(fp_type, nbits, radius_key)`` of every fingerprint kind the project holds."""
        found = set()
        for name in Table.names(self.db):
            if name.startswith(self.PREFIX):
                fp_type, nbits, radius_key = name[len(self.PREFIX):].rsplit(".", 2)
                found.add((fp_type, int(nbits), int(radius_key)))
        return sorted(found)

    def upsert(self, rows: Sequence[Mapping[str, Any]]) -> int:
        from amdockvs.chemistry.fingerprints import packed_fingerprint

        by_kind: dict[tuple, dict[int, bytes]] = defaultdict(dict)
        for r in rows:
            rad = _opt_int(r.get("radius"))
            kind = (str(r["fp_type"]), int(r.get("nbits") or 2048), -1 if rad is None else rad)
            data = bytes(r.get("fp_binary") or b"")
            packed = packed_fingerprint(data, kind[1])
            by_kind[kind][int(r["molecule_id"])] = data if packed is None else packed
        for kind, bits in by_kind.items():
            ids = sorted(bits)
            self._table(*kind).write("bits", {"id": ids, "fp_binary": [bits[i] for i in ids]})
        return len(rows)

    def write_table(self, table: pa.Table) -> int:
        """`upsert` of rows that come as a table, their bits packed."""
        kinds = table.group_by(["fp_type", "nbits", "radius"]).aggregate([]).to_pylist()
        for kind in kinds:
            rows = table if len(kinds) == 1 else table.filter(pc.and_(pc.and_(
                pc.equal(table["fp_type"], kind["fp_type"]), pc.equal(table["nbits"], kind["nbits"])),
                pc.equal(table["radius"], kind["radius"])))
            self._table(kind["fp_type"], kind["nbits"], kind["radius"]).write(
                "bits", pa.table({"id": rows["molecule_id"], "fp_binary": rows["fp_binary"]}))
        return table.num_rows

    def _each_held(self, molecule_ids: Iterable[int]):
        ids = np.array(sorted({int(m) for m in molecule_ids}), dtype=np.int64)
        for kind in self.kinds() if len(ids) else ():
            groups = self._table(*kind)
            if held := ids[groups.presence("bits").contains(ids)].tolist():
                yield groups, held

    def clear(self, molecule_ids: Iterable[int]) -> None:
        """The structure changed: the fingerprints stop counting until computed again."""
        for groups, held in self._each_held(molecule_ids):
            groups.write("bits", {"id": held, "fp_binary": [None] * len(held)})

    def delete(self, molecule_ids: Iterable[int]) -> None:
        """The molecules are gone (their ids never come back)."""
        for groups, held in self._each_held(molecule_ids):
            groups.delete(held)

    def table(self, *, molecule_ids: Sequence[int] | None = None, fp_type: str | None = None,
              nbits: int | None = None, radius: int | None = None, filter_radius: bool = False) -> pa.Table:
        ids = None if molecule_ids is None else IdSet.from_ids(sorted({int(m) for m in molecule_ids}))
        parts = []
        for t, n, rk in self.kinds():
            if (fp_type is not None and t != fp_type) or (nbits is not None and n != int(nbits)) or (
                    (filter_radius or radius is not None) and rk != (-1 if radius is None else int(radius))):
                continue
            got = self._table(t, n, rk).read(["fp_binary"], ids=ids)
            got = got.filter(pc.is_valid(got["fp_binary"]))
            k = got.num_rows
            parts.append(pa.table({
                "molecule_id": got["id"], "fp_type": pa.repeat(t, k), "nbits": pa.repeat(pa.scalar(n, pa.int32()), k),
                "radius": pa.nulls(k, pa.int32()) if rk < 0 else pa.repeat(pa.scalar(rk, pa.int32()), k),
                "radius_key": pa.repeat(pa.scalar(rk, pa.int32()), k),
                "fp_binary": got["fp_binary"].cast(pa.binary())}, schema=FINGERPRINT_SCHEMA))
        return pa.concat_tables(parts) if parts else FINGERPRINT_SCHEMA.empty_table()

    def list(self, *, molecule_ids: Sequence[int] | None = None, **kind: Any) -> list[dict[str, Any]]:
        if molecule_ids is not None and not len(molecule_ids):
            return []
        return self.table(molecule_ids=molecule_ids, **kind).to_pylist()

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> FingerprintRecord:
        return FingerprintRecord(
            molecule_id=int(row["molecule_id"]),
            fp_type=str(row["fp_type"]),
            nbits=int(row["nbits"]),
            radius=_opt_int(row.get("radius")),
            fp_binary=bytes(row.get("fp_binary") or b""),
        )


class DescriptorBlockStore:
    """The RDKit 2D block: one float column per descriptor in a grouped table keyed by molecule id.
    ``rdkit`` is the version that computed the row; a cleared row (`clear`) has it null. The rows
    keep the old ``{molecule_id, block, values_json}`` shape for the readers."""

    def __init__(self, project_db):
        from amdockvs.chemistry.descriptors import rdkit2d_descriptor_names

        self.db = resolve_project_store(project_db)
        self.names = tuple(rdkit2d_descriptor_names())
        # A descriptor a newer RDKit adds reads as null in the rows written before it.
        self.groups = Table.grouped(self.db, "descriptors", {RDKIT2D: [
            pa.field("rdkit", pa.string()), *(pa.field(name, pa.float64()) for name in self.names)]},
            folder="properties/descriptors")

    def upsert(self, rows: Sequence[Mapping[str, Any]]) -> int:
        rows = [r for r in rows if str(r.get("block") or RDKIT2D) == RDKIT2D]
        if not rows:
            return 0
        import rdkit

        changed = self.groups.set_protocol(RDKIT2D, {"rdkit": rdkit.__version__})
        if (old := changed.get("rdkit", (None,))[0]) is not None:
            logger.warning("RDKit 2D descriptors: RDKit %s now, %s before; the stored rows were not "
                           "recomputed (Descriptors with 'only missing' off does)", rdkit.__version__, old,
                           extra={"notify": "RDKit version changed"})
        values = [_json_load(r.get("values_json"), {}) for r in rows]
        self.groups.write(RDKIT2D, {
            "id": [int(r["molecule_id"]) for r in rows], "rdkit": [rdkit.__version__] * len(rows),
            **{name: [v.get(name) for v in values] for name in self.names}})
        return len(rows)

    def list(self, *, molecule_ids: Sequence[int] | None = None, block: str | None = None) -> list[dict[str, Any]]:
        if block not in (None, RDKIT2D) or (molecule_ids is not None and not molecule_ids):
            return []
        ids = None if molecule_ids is None else IdSet.from_ids(sorted({int(m) for m in molecule_ids}))
        out = []
        for row in self.groups.read(["rdkit", *self.names], ids=ids).to_pylist():
            mid, version = row.pop("id"), row.pop("rdkit")
            if version is not None:
                out.append({"molecule_id": mid, "block": RDKIT2D, "payload_id": None,
                            "values_json": {k: v for k, v in row.items() if v is not None}})
        return out

    def table(self) -> pa.Table:
        """``(molecule_id, block)`` of the stored blocks: what "only missing" subtracts."""
        held = self.groups.read(["rdkit"])
        held = held.filter(pc.is_valid(held["rdkit"]))
        return pa.table({"molecule_id": held["id"], "block": pa.repeat(RDKIT2D, held.num_rows)})

    def _held(self, molecule_ids: Iterable[int]) -> list[int]:
        ids = np.array(sorted({int(m) for m in molecule_ids}), dtype=np.int64)
        return ids[self.groups.presence(RDKIT2D).contains(ids)].tolist() if len(ids) else []

    def clear(self, molecule_ids: Iterable[int]) -> None:
        """The structure changed: the rows stop counting until computed again."""
        if ids := self._held(molecule_ids):
            self.groups.write(RDKIT2D, {"id": ids, "rdkit": [None] * len(ids)})

    def delete(self, molecule_ids: Iterable[int]) -> None:
        """The molecules are gone (their ids never come back)."""
        if ids := self._held(molecule_ids):
            self.groups.delete(ids)

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> DescriptorBlockRecord:
        return DescriptorBlockRecord(
            molecule_id=int(row["molecule_id"]),
            block=str(row["block"]),
            values_json=_json_load(row.get("values_json"), {}),
            payload_id=_opt_int(row.get("payload_id")),
        )


# ---------------------------------------------------------------------------
# LigandPrepStore, ReceptorPrepStore, ScreeningTargetStore
# ---------------------------------------------------------------------------

BLOB_FOLDERS = {  # a series' own container (its rows' lifetime and size differ)
    "prepared": "preparation/structures",
    "poses": "docking/poses",
    "references": "molecules/structures/references",
    "p2rank_points": "annotations/p2rank/points",
    "properties": "properties/imported",
    "default": "assets",
}


class BlobStore:
    """Bytes a row holds by id (a receptor's engine input, a pose, a complex reference, an import's
    SDF tags): one grouped table per series, `data` + `kind` columns, ids from one counter so an id
    names its container. What ms_payloads was, with no catalog row per value. A blob goes when no
    row holds it any more (`release`, `collect`)."""

    def __init__(self, project):
        self.db = resolve_project_store(project)
        self.tables = {series: Table.grouped(self.db, f"blobs.{series}", {"data": [
            pa.field("data", pa.large_binary()), pa.field("kind", pa.string())]}, folder=folder)
            for series, folder in BLOB_FOLDERS.items()}

    def put(self, items: Sequence[tuple[bytes, str, str]], *, pose_segment: str = "") -> list[int]:
        """Store ``(data, kind, series)`` items; their ids, in order."""
        if not items:
            return []
        first = self.db.allocate_sequence("blobs", len(items))
        by: dict[str, list] = {}
        for at, (data, kind, series) in enumerate(items):
            by.setdefault(series if series in self.tables else "default", []).append((first + at, bytes(data), kind or ""))
        for series, rows in by.items():
            ids, data, kinds = zip(*rows)
            self.tables[series].write("data", {"id": list(ids), "data": list(data), "kind": list(kinds)},
                                      segment=pose_segment if series == "poses" else "")
        return list(range(first, first + len(items)))

    def ids(self) -> IdSet:
        out = IdSet()
        for table in self.tables.values():
            out = out | table.ids()
        return out

    def _where(self, ids: Iterable[int]) -> Iterator[tuple[Any, IdSet]]:
        wanted = IdSet.from_ids(np.array(sorted({int(i) for i in ids}), dtype=np.int64))
        for table in self.tables.values():
            if wanted and (here := wanted & table.ids()):
                wanted = wanted - here
                yield table, here

    def _read(self, ids: Iterable[int], columns: list[str]) -> dict[int, tuple]:
        out = {}
        for table, here in self._where(ids):
            t = table.read(columns, ids=here)
            out.update(zip(t["id"].to_pylist(), zip(*(t[c].to_pylist() for c in columns))))
        return out

    def get_many(self, ids: Iterable[int]) -> dict[int, bytes]:
        """Bytes by id; unknown ids raise KeyError."""
        wanted = {int(i) for i in ids}
        found = {i: v[0] for i, v in self._read(wanted, ["data"]).items()}
        if missing := wanted - found.keys():
            raise KeyError(f"unknown payload ids: {sorted(missing)[:10]}")
        return found

    def get(self, blob_id: int) -> bytes:
        return self.get_many([blob_id])[int(blob_id)]

    def kinds(self, ids: Iterable[int]) -> dict[int, str]:
        """The format each blob was stored with; unknown ids are left out."""
        return {i: v[0] or "" for i, v in self._read(ids, ["kind"]).items()}

    def iter_bytes(self, ids: Iterable[int], window: int = 512):
        from itertools import batched

        for batch in batched(ids, window):
            yield from self.get_many(batch).items()

    def references(self, ids: Iterable[int]) -> dict[int, tuple]:
        """Where each blob is, ``(container, shard, row, "data")``: read with no project
        (`core.payloads.read_placed`)."""
        out = {}
        for table, here in self._where(ids):
            out.update({i: (*place, "data") for i, place in table.places("data", here).items()})
        return out

    def materialize(self, blob_id: int, directory, suffix: str | None = None):
        """The blob as the file ``<directory>/<id><suffix>`` (the kind without `suffix`), written
        once: ids are never reused, so it is never stale."""
        from ms_flow.payloads import materialize_file

        if suffix is None:
            kind = self.kinds([blob_id]).get(int(blob_id))
            suffix = f".{kind}" if kind else ""
        return materialize_file(Path(directory) / f"{int(blob_id)}{suffix}", lambda: self.get(blob_id))

    def release(self, ids: Iterable[int]) -> int:
        """Delete the blobs of `ids` no row holds any more (after the rows went); how many."""
        ids = {int(i) for i in ids}
        if not ids:
            return 0
        ids -= referenced_strata_payload_ids(self.db)
        n = 0
        for table, here in self._where(ids):
            n += table.delete(here)
        return n

    def unreferenced(self) -> IdSet:
        """The blobs no row holds (a replaced engine input, what a failed write left)."""
        live = self.ids()
        if not live:
            return live
        held = referenced_strata_payload_ids(self.db)
        return live - IdSet.from_ids(np.array(sorted(held), dtype=np.int64))

    def collect(self) -> int:
        """Delete every blob no row holds; how many. Only when no job runs: a blob a job just wrote
        has no row yet."""
        dead = self.unreferenced()
        n = 0
        for table in self.tables.values():
            if here := dead & table.ids():
                n += table.delete(here)
        return n


STRUCTURE_SLOTS = ("current", "stored")  # what a molecule is now, else what was imported


class StructureStore:
    """Molecule structures keyed by molecule id, outside the molecule containers: ``stored`` (what
    was imported, when it is not the library's inline ``record``) and ``current`` (what a Build or
    an edit made of it), each its bytes and format. The latest write wins; the molecule rows say
    which a molecule has (``has_stored``, ``has_current``)."""

    def __init__(self, project_db):
        self.db = resolve_project_store(project_db)
        self.groups = Table.grouped(
            self.db, "molecule_structures",
            {slot: structure_fields(slot) for slot in STRUCTURE_SLOTS},
            folder="molecules/structures", span=BYTES_SPAN)

    def write(self, slot: str, structures: Mapping[int, Any]) -> None:
        """``{molecule id: Payload | (bytes, kind) | None}`` as the ``slot`` structure; None clears it."""
        if structures:
            self.groups.write_encoded(encoded_structures(structures, slot))

    def read(self, molecule_ids: Iterable[int], slot: str | None = None) -> dict[int, tuple[bytes, str]]:
        """``{id: (bytes, kind)}``: the ``slot`` structure, or (no slot) the current one, else the stored one."""
        want = sorted({int(m) for m in molecule_ids})
        out: dict[int, tuple[bytes, str]] = {}
        for name in ((slot,) if slot else STRUCTURE_SLOTS):
            rest = [i for i in want if i not in out]
            if not rest:
                break
            ids = IdSet.from_ids(rest)
            t = self.groups.read([name, f"{name}_kind"], ids=ids)
            for i, data, kind in zip(t["id"].to_pylist(), t[name].to_pylist(), t[f"{name}_kind"].to_pylist()):
                if data is not None:
                    out[i] = (data, kind or "")
            linked = linked_places(self.db, name, ids - self.groups.presence(name))
            out.update({i: (data, linked[i][2]) for i, data in read_input_places(linked).items()})
        return out

    def places(self, molecule_ids: Iterable[int], slot: str | None = None) -> dict[int, tuple[tuple, str, str]]:
        """``{id: (place, column, kind)}`` of what `read` would return, for a worker that reads the
        container itself (`Table.grouped(...).places`, `core.payloads.placed_column`)."""
        want = sorted({int(m) for m in molecule_ids})
        out: dict[int, tuple[tuple, str, str]] = {}
        for name in ((slot,) if slot else STRUCTURE_SLOTS):
            rest = [i for i in want if i not in out]
            if not rest:
                break
            ids = IdSet.from_ids(rest)
            kinds = self.groups.read([f"{name}_kind"], ids=ids)
            kinds = dict(zip(kinds["id"].to_pylist(), kinds[f"{name}_kind"].to_pylist()))
            for i, place in self.groups.places(name, ids).items():
                if kinds.get(i) is not None:
                    out[i] = (place, name, kinds[i])
            out.update(linked_places(self.db, name, ids - self.groups.presence(name)))
        return out

    def versions(self, molecule_ids: Iterable[int]) -> dict[int, int]:
        """``{id: number}`` naming where the structure `read` returns was written: a later write
        (or a repack) changes it, so a value calculated from the structure can say which it saw."""
        import hashlib

        return {i: int.from_bytes(hashlib.blake2b(repr(place).encode(), digest_size=8).digest(), "big", signed=True)
                for i, (place, _, _) in self.places(molecule_ids).items()}

    def delete(self, molecule_ids: Iterable[int]) -> None:
        ids = np.array(sorted({int(m) for m in molecule_ids}), dtype=np.int64)
        held = sorted({int(i) for slot in STRUCTURE_SLOTS for i in ids[self.groups.presence(slot).contains(ids)]})
        if held:
            self.groups.delete(held)
        for slot in STRUCTURE_SLOTS:
            links = input_links(self.db, slot)
            if linked := IdSet.from_ids(ids) & links.presence(slot):
                links.delete(linked.ids())


class LigandPrepStore:
    """Ligand preparations keyed by molecule id: per family, a status group (`<family>_ok`,
    `<family>_error`) and the prepared PDBQT in a group of its own (`<family>_pdbqt`), so a
    status read never touches the bytes. The bytes live in the containers, not as payloads."""

    def __init__(self, project_db):
        self.db = resolve_project_store(project_db)
        groups: dict[str, list] = {}
        for family in LIGAND_FAMILIES:
            groups.update(ligand_prep_fields(family))
        self.groups = Table.grouped(self.db, "ligand_preps", groups, folder="preparation/ligands", span=BYTES_SPAN)

    @staticmethod
    def _family(family: Any) -> str:
        family = str(family or "ad4")
        if family not in LIGAND_FAMILIES:
            raise ValueError(f"unknown ligand preparation family {family!r}")
        return family

    def upsert(self, rows: Sequence[Mapping[str, Any]]) -> int:
        """Rows ``{molecule_id, family, pdbqt (bytes/str, None when it failed), error}``; a
        failure also clears the family's bytes."""
        self.groups.write_encoded(encoded_ligand_preps(rows))
        return len(rows)

    def _held(self, molecule_ids: Iterable[int], family: str) -> list[int]:
        ids = np.array(sorted({int(m) for m in molecule_ids}), dtype=np.int64)
        return ids[self.groups.presence(family).contains(ids)].tolist() if len(ids) else []

    def clear(self, molecule_ids: Iterable[int], *, family: str | None = None) -> int:
        """Forget the preparations (status and bytes) of these molecules. How many had one."""
        molecule_ids = list(molecule_ids)
        n = 0
        for fam in (LIGAND_FAMILIES if family is None else (self._family(family),)):
            if ids := [row["molecule_id"] for row in self.list(molecule_ids=molecule_ids, family=fam)]:
                self.groups.write(fam, {"id": ids, f"{fam}_ok": [None] * len(ids), f"{fam}_error": [None] * len(ids)})
                self.groups.write(f"{fam}_pdbqt", {"id": ids, f"{fam}_pdbqt": [None] * len(ids)})
                n += len(ids)
        return n

    def delete(self, molecule_ids: Iterable[int]) -> None:
        """The molecules are gone (their ids never come back)."""
        ids = list(molecule_ids)
        if held := sorted({i for family in LIGAND_FAMILIES for i in self._held(ids, family)}):
            self.groups.delete(held)
        for family in LIGAND_FAMILIES:
            group = f"{family}_pdbqt"
            links = input_links(self.db, group)
            if linked := IdSet.from_ids(ids) & links.presence(group):
                links.delete(linked.ids())

    def table(self, *, molecule_ids: Sequence[int] | None = None,
              families: Sequence[str] | None = None) -> pa.Table:
        """``(molecule_id, family, prepared, error)``: a row per molecule and family it was prepared
        (or failed) for."""
        ids = None if molecule_ids is None else IdSet.from_ids(sorted({int(m) for m in molecule_ids}))
        parts = []
        for family in (LIGAND_FAMILIES if families is None else [self._family(f) for f in families]):
            t = self.groups.read([f"{family}_ok", f"{family}_error"], ids=ids)
            t = t.filter(pc.is_valid(t[f"{family}_ok"]))
            parts.append(pa.table({"molecule_id": t["id"], "family": pa.repeat(family, t.num_rows),
                                   "prepared": t[f"{family}_ok"], "error": t[f"{family}_error"]},
                                  schema=LIGAND_PREP_SCHEMA))
        return pa.concat_tables(parts) if parts else LIGAND_PREP_SCHEMA.empty_table()

    def list(
        self,
        *,
        molecule_id: int | None = None,
        molecule_ids: Sequence[int] | None = None,
        family: str | None = None,
        families: Sequence[str] | None = None,
    ) -> list[dict[str, Any]]:
        if molecule_id is not None:
            molecule_ids = [molecule_id]
        if molecule_ids is not None and not len(molecule_ids):
            return []
        return self.table(molecule_ids=molecule_ids,
                          families=[family] if family is not None else families).to_pylist()

    def pdbqt(self, molecule_ids: Iterable[int], family: str = "ad4") -> dict[int, bytes]:
        """The prepared PDBQT of each prepared molecule of ``molecule_ids``."""
        family = self._family(family)
        ids = IdSet.from_ids(sorted({int(m) for m in molecule_ids}))
        group = f"{family}_pdbqt"
        t = self.groups.read([group], ids=ids)
        found = {i: b for i, b in zip(t["id"].to_pylist(), t[group].to_pylist()) if b is not None}
        found.update(read_input_places(linked_places(self.db, group, ids - self.groups.presence(group))))
        return found

    def inputs(self, molecule_ids: Iterable[int], family: str = "ad4") -> dict:
        """Locations and column names for prepared inputs, local or linked."""
        family = self._family(family)
        ids = IdSet.from_ids(sorted({int(m) for m in molecule_ids}))
        group = f"{family}_pdbqt"
        found = {mid: (place, group, "pdbqt") for mid, place in self.groups.places(group, ids).items()}
        found.update(linked_places(self.db, group, ids - self.groups.presence(group)))
        return found

    def places(self, molecule_ids: Iterable[int], family: str = "ad4") -> dict[int, tuple]:
        """Where each molecule's PDBQT is stored, for callers that already know the column."""
        return {mid: place for mid, (place, _column, _kind) in self.inputs(molecule_ids, family).items()}

    def link_preparations(self, family: str, states, entries, retained) -> None:
        """Keep source preparation status next to the local IDs and link its bytes."""
        from amdockvs.project.input_links import write_links

        family = self._family(family)
        if states:
            self.groups.write(family, {"id": list(states),
                                       f"{family}_ok": [s["prepared"] for s in states.values()],
                                       f"{family}_error": [s["error"] for s in states.values()]})
        write_links(self.db, f"{family}_pdbqt", entries, retained)

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> LigandPrep:
        return LigandPrep(molecule_id=int(row["molecule_id"]), family=str(row["family"]),
                          prepared=bool(row.get("prepared")), error=row.get("error"))


class ReceptorPrepStore(RowStore):
    NAME, FOLDER, SCHEMA = "receptor_preps", "preparation/receptors", RECEPTOR_PREP_SCHEMA
    KEY = ("receptor_molecule_id", "family", "binding_site_id")

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        return {
            "id": _opt_int(r.get("id")),
            "receptor_molecule_id": int(r["receptor_molecule_id"]),
            "family": str(r.get("family") or "ad4"),
            "binding_site_id": int(r.get("binding_site_id") or 0),
            "rigid_payload_id": _opt_int(r.get("rigid_payload_id")),
            "flex_payload_id": _opt_int(r.get("flex_payload_id")),
            "error": None if r.get("error") is None else str(r["error"]),
            "warnings": None if r.get("warnings") is None else str(r["warnings"]),
        }

    def list(
        self,
        *,
        receptor_molecule_id: int | None = None,
        receptor_molecule_ids: Sequence[int] | None = None,
        family: str | None = None,
        families: Sequence[str] | None = None,
        binding_site_id: int | None = None,
    ) -> list[dict[str, Any]]:
        return self._find(receptor_molecule_id=_one_or_many(receptor_molecule_id, receptor_molecule_ids),
                          family=family if family is not None or families is None else list(families),
                          binding_site_id=_one_or_many(binding_site_id, None))

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> ReceptorPrep:
        return ReceptorPrep(
            id=_opt_int(row.get("id")),
            receptor_molecule_id=int(row["receptor_molecule_id"]),
            family=str(row["family"]),
            binding_site_id=int(row.get("binding_site_id") or 0),
            rigid_payload_id=_opt_int(row.get("rigid_payload_id")),
            flex_payload_id=_opt_int(row.get("flex_payload_id")),
            error=row.get("error"),
            warnings=row.get("warnings"),
        )


class ScreeningTargetStore(RowStore):
    """Strata-backed screening target progress store (scales to 50k+ receptors / reverse screening)."""

    NAME, FOLDER, SCHEMA = "screening_targets", "docking/targets", SCREENING_TARGET_SCHEMA
    KEY = ("docking_run_id", "receptor_entity_id")

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        return {
            "docking_run_id": int(r["docking_run_id"]),
            "receptor_entity_id": int(
                r["receptor_entity_id"] if "receptor_entity_id" in r else r["receptor_molecule_id"]
            ),
            "receptor_name": str(r.get("receptor_name") or ""),
            "engine": str(r.get("engine") or ""),
            "state": str(r.get("state") or TargetState.SCHEDULED),
            "ligands_total": int(r.get("ligands_total") or 0),
            "ligands_done": int(r.get("ligands_done") or 0),
            "hits": int(r.get("hits") or 0),
            "imported": int(r.get("imported") or 0),
            "state_keys": str(r.get("state_keys") or ""),
        }

    def delete_for_runs(self, docking_run_ids: Sequence[int]) -> int:
        return self.rows.delete(col("docking_run_id").isin([int(r) for r in docking_run_ids]))

    def list(
        self,
        *,
        docking_run_id: int | None = None,
        docking_run_ids: Sequence[int] | None = None,
        receptor_entity_id: int | None = None,
        states: Sequence[str] | None = None,
    ) -> list[dict[str, Any]]:
        rows = self._find(docking_run_id=_one_or_many(docking_run_id, docking_run_ids),
                          receptor_entity_id=_one_or_many(receptor_entity_id, None),
                          state=None if states is None else list(states))
        return [{**r, "receptor_molecule_id": r["receptor_entity_id"]} for r in rows]


# ---------------------------------------------------------------------------
# DockingResultStore & InteractionStore
# ---------------------------------------------------------------------------

class DockingResultStore(RowStore):
    NAME, FOLDER, SCHEMA = "docking_results", "docking/results", DOCKING_RESULT_SCHEMA

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        extra_val = r["extra"] if "extra" in r else r.get("extra_json")
        return {
            "id": _opt_int(r.get("id")),
            "docking_run_id": int(r["docking_run_id"]),
            "receptor_molecule_id": int(r["receptor_molecule_id"]),
            "ligand_molecule_id": int(r["ligand_molecule_id"]),
            "binding_site_id": _opt_int(r.get("binding_site_id")),
            "complex_id": _opt_int(r.get("complex_id")),
            "pose_rank": int(r.get("pose_rank") or 1),
            "score": _opt_float(r.get("score")),
            "score_type": str(r.get("score_type") or ""),
            "rmsd_vs_reference": _opt_float(r.get("rmsd_vs_reference")),
            "ligand_efficiency": _opt_float(r.get("ligand_efficiency")),
            "predicted_pki": _opt_float(r.get("predicted_pki")),
            "lle": _opt_float(r.get("lle")),
            "fit_quality": _opt_float(r.get("fit_quality")),
            "bei": _opt_float(r.get("bei")),
            "sei": _opt_float(r.get("sei")),
            "pose_payload_id": _opt_int(r.get("pose_payload_id")),
            "receptor_payload_id": _opt_int(r.get("receptor_payload_id")),
            "input_key": str(r.get("input_key") or ""),
            "error": None if r.get("error") is None else str(r["error"]),
            "extra_json": None if extra_val is None else _json_dump(extra_val, "null"),
        }

    def attach_poses(self, rows: Sequence[Mapping[str, Any]]) -> list[int]:
        """The pose of a row that was stored without one (a campaign that brought home only the
        poses of its best ligands, `docking.tasks.fetch_poses`): `pose_payload_id` set on the row
        of the same run, pair and rank, and nothing else touched."""
        wanted = {(int(r["docking_run_id"]), int(r["receptor_molecule_id"]), int(r["ligand_molecule_id"]),
                   int(r.get("pose_rank") or 1)): int(r["pose_payload_id"])
                  for r in rows if r.get("pose_payload_id") is not None}
        if not wanted:
            return []
        key = ("docking_run_id", "receptor_molecule_id", "ligand_molecule_id", "pose_rank")
        found = self.table(("id", *key), where=self._where(docking_run_id={k[0] for k in wanted},
                                                           ligand_molecule_id={k[2] for k in wanted}))
        mine = {i: wanted[k] for i, k in zip(found["id"].to_pylist(),
                                             zip(*(found[n].to_pylist() for n in key))) if k in wanted}
        if mine:
            self.rows.upsert(pa.table({"id": pa.array(list(mine), pa.int64()),
                                       "pose_payload_id": pa.array(list(mine.values()), pa.int64())}))
        return list(mine)

    def list(
        self,
        *,
        docking_run_id: int | None = None,
        docking_run_ids: Sequence[int] | None = None,
        receptor_molecule_id: int | None = None,
        ligand_molecule_id: int | None = None,
        pose_rank: int | None = None,
    ) -> list[dict[str, Any]]:
        return self._find(docking_run_id=_one_or_many(docking_run_id, docking_run_ids),
                          receptor_molecule_id=_one_or_many(receptor_molecule_id, None),
                          ligand_molecule_id=_one_or_many(ligand_molecule_id, None),
                          pose_rank=_one_or_many(pose_rank, None))

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> DockingResult:
        return DockingResult(
            id=_opt_int(row.get("id")),
            docking_run_id=int(row["docking_run_id"]),
            receptor_molecule_id=int(row["receptor_molecule_id"]),
            ligand_molecule_id=int(row["ligand_molecule_id"]),
            binding_site_id=_opt_int(row.get("binding_site_id")),
            complex_id=_opt_int(row.get("complex_id")),
            pose_rank=int(row.get("pose_rank") or 1),
            score=_opt_float(row.get("score")),
            score_type=str(row.get("score_type") or ""),
            rmsd_vs_reference=_opt_float(row.get("rmsd_vs_reference")),
            ligand_efficiency=_opt_float(row.get("ligand_efficiency")),
            predicted_pki=_opt_float(row.get("predicted_pki")),
            lle=_opt_float(row.get("lle")),
            fit_quality=_opt_float(row.get("fit_quality")),
            bei=_opt_float(row.get("bei")),
            sei=_opt_float(row.get("sei")),
            pose_payload_id=_opt_int(row.get("pose_payload_id")),
            receptor_payload_id=_opt_int(row.get("receptor_payload_id")),
            input_key=str(row.get("input_key") or ""),
            error=row.get("error"),
            extra=_json_load(row.get("extra_json"), None),
        )


class InteractionStore(RowStore):
    NAME, FOLDER, SCHEMA = "interaction_results", "docking/interactions", INTERACTION_SCHEMA

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        geom = r["geometry"] if "geometry" in r else r.get("geometry_json", {})
        return {
            "id": _opt_int(r.get("id")),
            "receptor_payload_id": int(r["receptor_payload_id"]),
            "pose_payload_id": int(r["pose_payload_id"]),
            "interaction_type": str(r["interaction_type"]),
            "residue": str(r["residue"]),
            "residue_index": int(r.get("residue_index") or 0),
            "distance": _opt_float(r.get("distance")),
            "geometry_json": _json_dump(geom, "{}"),
        }

    def delete_by_pose_payloads(self, pose_payload_ids: Sequence[int]) -> int:
        return self.rows.delete(col("pose_payload_id").isin([int(p) for p in pose_payload_ids if p is not None]))

    def list(
        self,
        *,
        pose_payload_id: int | None = None,
        pose_payload_ids: Sequence[int] | None = None,
        receptor_payload_id: int | None = None,
    ) -> list[dict[str, Any]]:
        return self._find(pose_payload_id=_one_or_many(pose_payload_id, pose_payload_ids),
                          receptor_payload_id=_one_or_many(receptor_payload_id, None))

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> InteractionsResult:
        return InteractionsResult(
            id=_opt_int(row.get("id")),
            receptor_payload_id=int(row["receptor_payload_id"]),
            pose_payload_id=int(row["pose_payload_id"]),
            interaction_type=str(row["interaction_type"]),
            residue=str(row["residue"]),
            residue_index=int(row.get("residue_index") or 0),
            distance=_opt_float(row.get("distance")),
            geometry=_json_load(row.get("geometry_json"), {}),
        )


# ---------------------------------------------------------------------------
# QSARModelMemberStore & QSARPredictionStore
# ---------------------------------------------------------------------------

class QSARModelMemberStore(RowStore):
    NAME, FOLDER, SCHEMA = "qsar_model_members", "qsar/members", QSAR_MODEL_MEMBER_SCHEMA
    KEY = ("model_id", "molecule_id")

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        return {
            "model_id": int(r["model_id"]),
            "molecule_id": int(r["molecule_id"]),
            "role": str(r.get("role") or "train"),
            "fold": _opt_int(r.get("fold")),
            "observed": float(r["observed"]),
            "predicted": float(r["predicted"]),
            "probability": _opt_float(r.get("probability")),
            "oof_predicted": _opt_float(r.get("oof_predicted")),
            "oof_probability": _opt_float(r.get("oof_probability")),
        }

    def delete_for_models(self, model_ids: Sequence[int]) -> int:
        return self.rows.delete(col("model_id").isin([int(m) for m in model_ids]))

    def list(
        self,
        *,
        model_id: int | None = None,
        model_ids: Sequence[int] | None = None,
        molecule_ids: Sequence[int] | None = None,
        role: str | None = None,
    ) -> list[dict[str, Any]]:
        rows = self._find(model_id=_one_or_many(model_id, model_ids),
                          molecule_id=_one_or_many(None, molecule_ids), role=role)
        rows.sort(key=lambda r: (int(r["model_id"]), int(r["molecule_id"])))
        return rows

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> QSARModelMember:
        return QSARModelMember(
            model_id=int(row["model_id"]),
            molecule_id=int(row["molecule_id"]),
            role=str(row.get("role") or "train"),
            fold=_opt_int(row.get("fold")),
            observed=float(row["observed"]),
            predicted=float(row["predicted"]),
            probability=_opt_float(row.get("probability")),
            oof_predicted=_opt_float(row.get("oof_predicted")),
            oof_probability=_opt_float(row.get("oof_probability")),
        )


class QSARPredictionStore(RowStore):
    NAME, FOLDER, SCHEMA = "qsar_predictions", "qsar/predictions", QSAR_PREDICTION_SCHEMA
    KEY = ("model_id", "molecule_id")

    @staticmethod
    def _row(r: Mapping[str, Any]) -> dict[str, Any]:
        return {
            "id": _opt_int(r.get("id")),
            "molecule_id": int(r["molecule_id"]),
            "model_id": int(r["model_id"]),
            "value": float(r["value"]),
            "confidence": _opt_float(r.get("confidence")),
            "positive_probability": _opt_float(r.get("positive_probability")),
            "ad_similarity": _opt_float(r.get("ad_similarity")),
        }

    def delete_for_models(self, model_ids: Sequence[int]) -> int:
        return self.rows.delete(col("model_id").isin([int(m) for m in model_ids]))

    def list(
        self,
        *,
        model_id: int | None = None,
        model_ids: Sequence[int] | None = None,
        molecule_ids: Sequence[int] | None = None,
    ) -> list[dict[str, Any]]:
        return self._find(model_id=_one_or_many(model_id, model_ids), molecule_id=_one_or_many(None, molecule_ids))

    @staticmethod
    def to_record(row: Mapping[str, Any]) -> QSARPrediction:
        return QSARPrediction(
            id=_opt_int(row.get("id")),
            molecule_id=int(row["molecule_id"]),
            model_id=int(row["model_id"]),
            value=float(row["value"]),
            confidence=_opt_float(row.get("confidence")),
            positive_probability=_opt_float(row.get("positive_probability")),
            ad_similarity=_opt_float(row.get("ad_similarity")),
        )


# ---------------------------------------------------------------------------
# MoleculeSetStore (1 row in amd_molecule_sets + sorted uint64 Arrow sidecars)
# ---------------------------------------------------------------------------

class MoleculeSetStore:
    """Named molecule sets: 1 metadata row in ``amd_molecule_sets``, members in Strata Arrow sidecars."""

    def __init__(self, project_db):
        self.db = resolve_project_store(project_db)

    @staticmethod
    def _set_key(set_id: int) -> str:
        return f"set:{int(set_id)}"

    def _ids(self, entity_ids: Iterable[int]) -> list[int]:
        # Members are sequential molecule ids: physical ids move on a repack.
        return StrataMoleculeStore(self.db).logical_ids(entity_ids)

    def create(
        self,
        name: str,
        entity_ids: Iterable[int] = (),
        *,
        purpose: str = SetPurpose.CUSTOM,
        description: str = "",
    ) -> int:
        members = self._ids(entity_ids)
        with self.db.publish():
            set_id = self._create_header(name, purpose, description)
            write_entity_set(self.db, self._set_key(set_id), members)
        return set_id

    def _create_header(self, name, purpose, description="") -> int:
        from amdockvs.models import MoleculeSet

        row = MoleculeSet(name=str(name), purpose=str(purpose or SetPurpose.CUSTOM), description=str(description or ""))
        return int(self.db.insert(row).id)

    def create_filter_set(self, name: str, members) -> int:
        """Publish a new filter set whose members are the ``IdSet`` ``members``."""
        with self.db.publish():
            set_id = self._create_header(name, "filter")
            write_entity_set(self.db, self._set_key(set_id), members)
        return set_id

    def replace(self, set_id: int, entity_ids: Iterable[int]) -> int:
        return write_entity_set(self.db, self._set_key(set_id), self._ids(entity_ids))

    def member_ids(self, set_id: int) -> np.ndarray:
        return read_entity_set(self.db, self._set_key(set_id))

    def members(self, set_id: int) -> list[int]:
        return self.member_ids(set_id).tolist()

    def all_member_ids(self) -> set[int]:
        out: set[int] = set()
        for sid in self._set_ids():
            out.update(int(x) for x in read_entity_set(self.db, self._set_key(sid)).tolist())
        return out

    def members_among(self, entity_ids: Iterable[int]) -> set[int]:
        """Which of `entity_ids` some set holds: each sidecar searched, none turned into Python ints."""
        wanted = np.asarray(sorted({int(x) for x in entity_ids}), dtype=np.uint64)
        found = np.zeros(len(wanted), dtype=bool)
        for sid in self._set_ids():
            if found.all():
                break
            found |= np.isin(wanted, read_entity_set(self.db, self._set_key(sid)), assume_unique=True)
        return {int(x) for x in wanted[found]}

    def _set_ids(self) -> list[int]:
        from amdockvs.models import MoleculeSet

        return [int(row["id"]) for row in self.db.select_rows(MoleculeSet, fields=("id",))]

    def add(self, set_id: int, entity_ids: Iterable[int]) -> int:
        return add_to_entity_set(self.db, self._set_key(set_id), self._ids(entity_ids))

    def remove(self, set_id: int, entity_ids: Iterable[int]) -> int:
        return remove_from_entity_set(self.db, self._set_key(set_id), self._ids(entity_ids))

    def remove_from_all(self, entity_ids: Iterable[int]) -> None:
        targets = [int(x) for x in entity_ids]
        if not targets:
            return
        for sid in self._set_ids():
            remove_from_entity_set(self.db, self._set_key(sid), targets)

    def delete(self, set_id: int) -> None:
        from amdockvs.models import MoleculeSet

        with self.db.publish():
            delete_entity_set(self.db, self._set_key(set_id))
            self.db.delete(MoleculeSet, filters={"id": int(set_id)})

    def list_sets(self) -> list[dict[str, Any]]:
        from sqlalchemy import inspect

        from amdockvs.models import MoleculeSet

        if not inspect(self.db._sqlite.engine).has_table(MoleculeSet.__tablename__):
            return []  # a library nothing was exported to, opened read only
        rows = self.db.select(MoleculeSet, order=("id",))
        return [
            {
                "id": int(r.id),
                "name": r.name,
                "purpose": r.purpose,
                "description": r.description,
                "n_members": int(read_entity_set(self.db, self._set_key(int(r.id))).size),
            }
            for r in rows
        ]


# ---------------------------------------------------------------------------
# Payload reference provider for ms_flow.PayloadStore.check / release / compact
# ---------------------------------------------------------------------------

# The tables of plain rows (`RowStore`).
ROW_TABLES = tuple(store.NAME for store in RowStore.__subclasses__())

MOLECULES = "molecules"  # the parent AMDockVS deletes itself (molecule_state tombstones)

# What deleting a row of a parent does to the stores that refer to it (declared at project open).
RELATIONS = (
    *(Relation(child, column, MOLECULES) for child, column in (
        ("molecule_models", "molecule_id"),
        ("receptor_preps", "receptor_molecule_id"),
        ("qsar_predictions", "molecule_id"),
        ("docking_results", "receptor_molecule_id"),
        ("docking_results", "ligand_molecule_id"),
        ("ligand_activities", "molecule_id"),
        ("qsar_model_members", "molecule_id"),
        ("complexes", "receptor_molecule_id"),
        ("complexes", "ligand_molecule_id"),
        ("binding_sites", "molecule_id"),
    )),
    Relation("interaction_results", "pose_payload_id", "docking_results", "pose_payload_id"),
    Relation("receptor_preps", "binding_site_id", "binding_sites"),
    Relation("complexes", "binding_site_id", "binding_sites", "id", SET_NULL),
    # A pose docked in a site, or for a complex, goes with it (`delete_complexes` also drops the
    # pair's other results); a complex keeps its pair when its measured activity goes.
    Relation("docking_results", "binding_site_id", "binding_sites"),
    Relation("docking_results", "complex_id", "complexes"),
    Relation("complexes", "activity_id", "ligand_activities", "id", SET_NULL),
)
# Kept out of the relations, being no collections: molecule set members (sidecars, cleared by
# `MoleculeSetStore.remove_from_all`), P2Rank folders (files, `deletion._drop_unreferenced_predictions`)
# and the grouped tables keyed by molecule id (structures, representations, fingerprints, descriptors,
# ligand preps: `deletion` clears or deletes them).

# Computed from a molecule's structure: what `clear_derived` drops.
DERIVED_COLLECTIONS = frozenset((
    "molecule_models", "receptor_preps", "qsar_predictions", "docking_results", "interaction_results",
))

# The payloads a store's rows own: released once the rows are gone.
PAYLOAD_COLUMNS = {
    "receptor_preps": ("rigid_payload_id", "flex_payload_id"),
    "docking_results": ("pose_payload_id",),
    "complexes": ("reference_receptor_payload_id", "reference_ligand_payload_id"),
}


def binding_site_payload_ids(rows: pa.Table | None) -> set[int]:
    if rows is None:
        return set()
    return {int(blob) for value in rows["extra_data_json"].drop_null().to_pylist()
            if (blob := (_json_load(value, {}) or {}).get("points_payload_id"))}


def referenced_strata_payload_ids(project) -> set[int]:
    """Every blob id (`BlobStore`) a live row holds."""
    store = resolve_project_store(getattr(project, "project", project))
    refs: set[int] = set()
    columns = ("properties_payload_id",)
    for table in StrataMoleculeStore(store)._molecule_batches(include_excluded=True, columns=columns,
                                                              derive_ro5=False):
        # Arrow, not a dict per row: most rows share one payload per shard.
        for k in columns:
            refs.update(pc.unique(table[k].drop_null()).to_pylist())
    for rows, names in ((ComplexStore, ("reference_receptor_payload_id", "reference_ligand_payload_id")),
                        (ReceptorPrepStore, ("rigid_payload_id", "flex_payload_id")),
                        (DockingResultStore, ("pose_payload_id", "receptor_payload_id")),
                        (InteractionStore, ("pose_payload_id", "receptor_payload_id"))):
        table = rows(store).table(names)
        for k in names:
            refs.update(pc.unique(table[k].drop_null()).to_pylist())
    refs.update(binding_site_payload_ids(BindingSiteStore(store).table(
        ["extra_data_json"], where=col("source") == "p2rank",
    )))
    return refs


__all__ = [
    "DERIVED_COLLECTIONS",
    "MOLECULES",
    "PAYLOAD_COLUMNS",
    "BlobStore",
    "RELATIONS",
    "ROW_TABLES",
    "ACTIVITY_SCHEMA",
    "ActivityStore",
    "BINDING_SITE_SCHEMA",
    "BindingSiteStore",
    "COMPLEX_SCHEMA",
    "ComplexStore",
    "DESCRIPTOR_COLUMNS",
    "DOCKING_RESULT_SCHEMA",
    "DescriptorBlockStore",
    "DockingResultStore",
    "FINGERPRINT_SCHEMA",
    "FingerprintStore",
    "INTERACTION_SCHEMA",
    "InteractionStore",
    "LIGAND_PREP_SCHEMA",
    "LigandPrepStore",
    "MOLECULE_COLLECTIONS",
    "MOLECULE_MODEL_SCHEMA",
    "MOLECULE_REPR_SCHEMA",
    "MOLECULE_SCHEMA",
    "MOLECULE_SHARD_SIZES",
    "MOLECULE_STATE_SCHEMA",
    "STATE_GROUPS",
    "STATE_GROUP_OF",
    "state_batches",
    "state_overlay",
    "MOLECULE_TABLE_SCHEMA",
    "MoleculeModelStore",
    "MoleculeRepresentationStore",
    "MoleculeSetStore",
    "QSAR_MODEL_MEMBER_SCHEMA",
    "QSAR_PREDICTION_SCHEMA",
    "QSARModelMemberStore",
    "QSARPredictionStore",
    "RECEPTOR_PREP_SCHEMA",
    "ROLE_BOTH",
    "ROLE_LIGAND",
    "ROLE_NONE",
    "ROLE_RECEPTOR",
    "ROLE_REFERENCE",
    "ReceptorPrepStore",
    "SCREENING_TARGET_SCHEMA",
    "ScreeningTargetStore",
    "StrataMoleculeStore",
    "is_entity_id",
    "referenced_strata_payload_ids",
]
