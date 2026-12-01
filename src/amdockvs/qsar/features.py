"""Reading the stored features of molecules: the RDKit 2D block and the Morgan fingerprints.

Only reads: the descriptor job computes and stores them. Shared by the API (diagnostics, the
correlation heatmap) and the train job's feed, which runs without the runtime.
"""
from __future__ import annotations

from itertools import batched
import json

import numpy as np
from ms_flow.core.database import resolve_project_store

from amdockvs.models.descriptors import FingerprintType
from amdockvs.project.strata_store import DescriptorBlockStore, FingerprintStore


def _with_features(rows, project_db):
    for group in batched(rows, 256):
        ids = [row.payload_id for row in group if row.payload_id is not None]
        payloads = project_db.payloads.get_many(ids) if ids else {}
        yield from ((row, payloads.get(row.payload_id)) for row in group)


def _resolve_db(session_or_db, project_db):
    return resolve_project_store(project_db if project_db is not None else session_or_db)


def fingerprint_matrix(session, ids, *, radius: int, nbits: int, project_db=None) -> dict[int, np.ndarray]:
    """molecule_id -> 0/1 vector unpacked from the stored Morgan bitstring bytes (no RDKit)."""
    db = _resolve_db(session, project_db)
    fp_type = FingerprintType.ECFP6 if int(radius) >= 3 else FingerprintType.ECFP4
    id_list = None if ids is None else [int(i) for i in ids]
    if id_list is not None and not id_list:
        return {}
    raw_rows = FingerprintStore(db).list(
        molecule_ids=id_list,
        fp_type=fp_type,
        nbits=int(nbits),
        radius=int(radius),
    )
    records = [FingerprintStore.to_record(r) for r in raw_rows]
    return {
        int(rec.molecule_id): np.frombuffer(raw if raw is not None else rec.fp_binary, dtype=np.uint8) - ord("0")
        for rec, raw in _with_features(records, db)
    }


def rdkit2d_blocks(session, ids, *, project_db=None) -> dict[int, dict[str, float]]:
    """{molecule_id: {descriptor: value}} for the molecules whose RDKit 2D block is stored."""
    db = _resolve_db(session, project_db)
    id_list = [int(i) for i in ids]
    if not id_list:
        return {}
    raw_rows = DescriptorBlockStore(db).list(molecule_ids=id_list, block="rdkit2d")
    records = [DescriptorBlockStore.to_record(r) for r in raw_rows]
    return {
        int(r.molecule_id): json.loads(raw) if raw is not None else dict(r.values_json)
        for r, raw in _with_features(records, db)
        if raw is not None or r.values_json
    }


def design_matrix(session, ids, *, kind: str, names, fp_radius: int, fp_nbits: int, project_db=None):
    """(the ids that have the features, their rows, the feature names), in the order of ``ids``.
    rdkit2d gaps become NaN for the pipeline's imputer."""
    if kind == "rdkit2d":
        block = rdkit2d_blocks(session, ids, project_db=project_db)
        names = tuple(names)
        vectors = {mid: [float(values.get(n, np.nan)) for n in names] for mid, values in block.items()}
    else:
        names = tuple(f"bit_{i}" for i in range(int(fp_nbits)))
        vectors = fingerprint_matrix(session, ids, radius=fp_radius, nbits=fp_nbits, project_db=project_db)
    kept = [int(i) for i in ids if int(i) in vectors]
    return kept, [vectors[i] for i in kept], names
