"""Reading the stored features of molecules: the RDKit 2D block and the Morgan fingerprints.

Only reads: the descriptor job computes and stores them. Shared by the API (diagnostics, the
correlation heatmap) and the train job's feed, which runs without the runtime.
"""
from __future__ import annotations


import numpy as np

from amdockvs.chemistry.fingerprints import packed_fingerprint, unpack_fingerprints
from amdockvs.models.descriptors import FingerprintType
from amdockvs.project.strata_store import DescriptorBlockStore, FingerprintStore


def fingerprint_bytes(db, ids, *, radius: int, nbits: int) -> dict[int, bytes]:
    """Read packed Morgan fingerprints by molecule ID, including legacy rows."""
    fp_type = FingerprintType.ECFP6 if int(radius) >= 3 else FingerprintType.ECFP4
    id_list = None if ids is None else [int(i) for i in ids]
    if id_list is not None and not id_list:
        return {}
    t = FingerprintStore(db).table(molecule_ids=id_list, fp_type=fp_type, nbits=int(nbits), radius=int(radius))
    return {int(mid): fp for mid, data in zip(t["molecule_id"].to_pylist(), t["fp_binary"].to_pylist())
            if (fp := packed_fingerprint(data, nbits)) is not None}


def fingerprint_matrix(db, ids, *, radius: int, nbits: int) -> dict[int, np.ndarray]:
    """molecule_id -> 0/1 vector decoded from the stored Morgan fingerprints."""
    packed = fingerprint_bytes(db, ids, radius=radius, nbits=nbits)
    return dict(zip(packed, unpack_fingerprints(packed.values(), nbits)))


def rdkit2d_blocks(db, ids) -> dict[int, dict[str, float]]:
    """{molecule_id: {descriptor: value}} for the molecules whose RDKit 2D block is stored."""
    id_list = [int(i) for i in ids]
    if not id_list:
        return {}
    return {r["molecule_id"]: r["values_json"] for r in DescriptorBlockStore(db).list(molecule_ids=id_list)}


def design_matrix(db, ids, *, kind: str, names, fp_radius: int, fp_nbits: int):
    """(the ids that have the features, their rows, the feature names), in the order of ``ids``.
    rdkit2d gaps become NaN for the pipeline's imputer."""
    if kind == "rdkit2d":
        block = rdkit2d_blocks(db, ids)
        names = tuple(names)
        vectors = {mid: [float(values.get(n, np.nan)) for n in names] for mid, values in block.items()}
    else:
        names = tuple(f"bit_{i}" for i in range(int(fp_nbits)))
        vectors = fingerprint_matrix(db, ids, radius=fp_radius, nbits=fp_nbits)
    kept = [int(i) for i in ids if int(i) in vectors]
    return kept, [vectors[i] for i in kept], names
