"""Rows as a table takes them, built as plain dicts by the task that produces them.

A row heading to a sink is written as it comes: SQLModel does not run there, so nothing the model
would default is filled in. A `*_payload_id` field takes an id or an
`ms_flow.payloads.Payload`: the sink stores the bytes and writes the id in the same transaction.
No SQL in this module: a worker loads it, and the models hand these out as their `build_row`.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Mapping, Sequence

from ms_flow.payloads import Payload

from amdockvs.core.payloads import structure_pair
from amdockvs.core.record_fields import EMPTY_DESCRIPTORS
from amdockvs.core.vocab import (
    BindingSiteSource, ClusteringMethod, ModelSource, MoleculeType, MoleculeUsageClass,
)


def prep_row(*, role_type: str, molecule_id: int, family: str, prepared: Any = None,
             flex_payload_id: Any = None, binding_site_id: int = 0, error: str | None = None,
             warnings: str | None = None) -> dict[str, Any]:
    """A `receptor_preps` or `ligand_preps` row. `prepared` is the prepared file: a payload for a
    receptor, the PDBQT bytes for a ligand (`LigandPrepStore`). None = it failed, `error` says why.
    `warnings` (receptors only) is what a successful preparation could not put in the file.
    `binding_site_id` (receptors) is 0 for the plain rigid receptor, the site's id for a
    preparation that carved that site's flexible side chains out of it."""
    if role_type == "receptor":
        return {"receptor_molecule_id": molecule_id, "family": family, "rigid_payload_id": prepared,
                "flex_payload_id": flex_payload_id, "binding_site_id": int(binding_site_id or 0),
                "error": error, "warnings": warnings}
    return {"molecule_id": molecule_id, "family": family, "pdbqt": prepared, "error": error}


# What a worker sends as its container holds it (`ms_flow.table.encode_table`): the same fields and
# ids per shard here and in the stores (`StructureStore`, `LigandPrepStore`).
BYTES_SPAN = 1024  # of tables with one molecule's bytes per row: a shard stays a few MB


def structure_fields(slot: str) -> list:
    import pyarrow as pa

    return [pa.field(slot, pa.large_binary()), pa.field(f"{slot}_kind", pa.string())]


def ligand_prep_fields(family: str) -> dict[str, list]:
    """The groups of one family: its status, and apart the bytes, so a status read never touches them."""
    import pyarrow as pa

    return {family: [pa.field(f"{family}_ok", pa.bool_()), pa.field(f"{family}_error", pa.string())],
            f"{family}_pdbqt": [pa.field(f"{family}_pdbqt", pa.large_binary())]}


def _encoded(group: str, fields: Sequence, ids: Sequence[int], *columns: Sequence):
    import pyarrow as pa
    from ms_flow.table import encode_table

    schema = pa.schema([pa.field("id", pa.int64()), *fields])
    return encode_table(pa.Table.from_arrays([pa.array(values, field.type) for values, field in
                                              zip((ids, *columns), schema)], schema=schema),
                        group=group, span=BYTES_SPAN)


def encoded_structures(structures: Mapping[int, Any], slot: str = "current"):
    """``{molecule id: structure (`structure_pair`)}`` as the `StructureStore` holds it."""
    pairs = [structure_pair(value) for value in structures.values()]
    return _encoded(slot, structure_fields(slot), [int(i) for i in structures],
                    [data for data, _ in pairs], [kind for _, kind in pairs])


def encoded_ligand_preps(rows: Sequence[Mapping[str, Any]]) -> list:
    """`ligand_preps` rows (`prep_row`) as the `LigandPrepStore` holds them. No bytes: it failed."""
    by_family: dict[str, list] = {}
    for row in rows:
        by_family.setdefault(str(row.get("family") or "ad4"), []).append(row)
    out = []
    for family, these in by_family.items():
        ids = [int(row["molecule_id"]) for row in these]
        pdbqt = [p.encode() if isinstance(p := row.get("pdbqt"), str) else p for row in these]
        status, data = ligand_prep_fields(family).items()
        out.append(_encoded(*status, ids, [p is not None for p in pdbqt],
                            [None if row.get("error") is None else str(row["error"]) for row in these]))
        out.append(_encoded(*data, ids, pdbqt))
    return out


def molecule_tables(rows: Sequence[Mapping[str, Any]]) -> list:
    """Updates of a molecule's state (columns of `StrataMoleculeStore`) as Arrow tables, one per set
    of columns the rows name: a column a row does not name keeps its value."""
    import pyarrow as pa

    types = {**dict.fromkeys(("has_3d", "has_hs", "is_minimized", "has_current", "has_stored"), pa.bool_()),
             "extra_data_json": pa.string()}
    by_columns: dict[tuple, list] = {}
    for row in rows:
        by_columns.setdefault(tuple(row), []).append(row)
    return [pa.table({name: pa.array([row[name] for row in these], types.get(name)) for name in names})
            for names, these in by_columns.items()]


def molecule_model_table(rows: Sequence[Mapping[str, Any]]):
    """`molecule_model_row` rows as the table `MoleculeModelStore.write_table` takes."""
    import pyarrow as pa

    pairs = [structure_pair(row.get("structure")) for row in rows]
    extra = [row.get("data") for row in rows]
    return pa.table({
        "id": pa.array([None if row.get("id") is None else int(row["id"]) for row in rows], pa.int64()),
        "molecule_id": pa.array([int(row["molecule_id"]) for row in rows], pa.int64()),
        "source": pa.array([str(row.get("source") or ModelSource.IMPORTED) for row in rows], pa.string()),
        "build": pa.array([row.get("build") for row in rows], pa.int64()),
        "slot": pa.array([None if data is not None else row.get("slot") or None
                          for row, (data, _) in zip(rows, pairs)], pa.string()),
        "kind": pa.array([kind for _, kind in pairs], pa.string()),
        "structure": pa.array([data for data, _ in pairs], pa.large_binary()),
        "data": pa.array([d.raw() if isinstance(d, Payload) else d.encode() if isinstance(d, str) else d
                          for d in extra], pa.large_binary()),
    })


def interaction_rows(receptor_payload_id: Any, pose_payload_id: Any, interactions: list[dict]) -> list[dict[str, Any]]:
    """The rows of one pose in its receptor. No interactions is one "none" row: the pose was looked at."""
    interactions = interactions or [{"interaction_type": "none", "residue": "", "geometry": {"method": "ms_contactmap"}}]
    return [
        {
            "receptor_payload_id": receptor_payload_id,
            "pose_payload_id": pose_payload_id,
            "interaction_type": i["interaction_type"],
            "residue": i["residue"],
            "residue_index": i.get("residue_index", 0),
            "distance": i.get("distance"),
            "geometry": i.get("geometry", {}),
        }
        for i in interactions
    ]


_RESERVED_EXTRA_DATA_KEYS = {"state", "project_root", "filtering", "chemistry"}


def sanitize_molecule_extra_data(value: Any) -> dict[str, Any]:
    if isinstance(value, dict):
        raw_mapping = dict(value)
    else:
        text_value = str(value or "").strip()
        if not text_value:
            return {}
        try:
            parsed = json.loads(text_value)
        except json.JSONDecodeError:
            return {}
        raw_mapping = parsed if isinstance(parsed, dict) else {}
    return {
        str(key): item
        for key, item in raw_mapping.items()
        if str(key) not in _RESERVED_EXTRA_DATA_KEYS
    }


def molecule_row(
        *,
        source_file: Path,
        source_index: int,
        name: str,
        molecule_type: str,
        n_atoms: int,
        import_batch_id: int | None = None,
        current_structure: Any = None,
        stored_structure: Any = None,
        extra_data: dict | None = None,
        usage_class: str = MoleculeUsageClass.GENERAL,
) -> dict[str, Any]:
    raw_meta = dict(extra_data or {}) if isinstance(extra_data, dict) else {}
    state = raw_meta.get("state", {}) if isinstance(raw_meta.get("state"), dict) else {}
    meta = sanitize_molecule_extra_data(extra_data)
    return {
        "name": str(name or f"{source_file.stem}_{source_index}"),
        "molecule_type": str(molecule_type or MoleculeType.UNKNOWN),
        "import_batch_id": import_batch_id,
        "source_index": max(0, source_index),
        # A sequence-only protein has no structure yet: both stay None until a model is predicted.
        # stored only when the input differs from the current form (D11).
        "stored_structure": stored_structure,
        "current_structure": current_structure,
        "n_atoms": max(0, n_atoms),
        "inchikey": None,
        "canonical_smiles": None,
        **EMPTY_DESCRIPTORS,
        "mw": meta.get("mw"),
        "pains_matches": [],
        "conformer_count": max(0, int(state.get("conformer_count", 0) or 0)),
        "has_3d": bool(state.get("has_3d", False)),
        "has_hs": bool(state.get("has_hs", False)),
        "is_minimized": bool(state.get("is_minimized", False)),
        "excluded": False,
        "exclusion_reason": "",
        "in_set": False,
        "usage_class": str(usage_class or MoleculeUsageClass.GENERAL),
        "extra_data": meta,
    }


def molecule_model_row(
        *,
        molecule_id: int,
        structure: Any = None,
        slot: str | None = None,
        source: str = ModelSource.IMPORTED,
        data: Any = None,
        build: int | None = None,
) -> dict[str, Any]:
    """A model with its own ``structure`` bytes, or the molecule structure ``slot`` it is
    ("stored", or "current" for a Build). ``build``: a token the rows of one Build share
    (`MoleculeModelStore.prune_superseded`)."""
    return {
        "molecule_id": molecule_id,
        "structure": structure,
        "slot": slot,
        "source": source,
        "data": data,
        "build": build,
    }


def binding_site_row(
        *,
        molecule_id: int,
        name: str = "",
        source: str = BindingSiteSource.MANUAL,
        source_ref: str = "",
        center: tuple[float, float, float] | None = None,
        size: tuple[float, float, float] | None = None,
        extra_data: dict | None = None,
        is_active: bool = False,
) -> dict[str, Any]:
    cx, cy, cz = center or (None, None, None)
    sx, sy, sz = size or (None, None, None)
    return {
        "molecule_id": molecule_id,
        "name": name,
        "source": source,
        "source_ref": source_ref,
        "center_x": cx, "center_y": cy, "center_z": cz,
        "size_x": sx, "size_y": sy, "size_z": sz,
        "extra_data": extra_data,
        "is_active": bool(is_active),
    }


def clustering_rows(
    cluster_run_id: str,
    assignments: list[dict],  # [{"molecule_id": int, "cluster_id": int, "is_centroid": bool}]
    method: str = ClusteringMethod.BUTINA,
    fp_type: str = "",
) -> list[dict[str, Any]]:
    return [
        {
            "molecule_id": a["molecule_id"],
            "cluster_run_id": cluster_run_id,
            "cluster_id": a["cluster_id"],
            "is_centroid": a.get("is_centroid", False),
            "method": method,
            "fp_type": fp_type,
        }
        for a in assignments
    ]
