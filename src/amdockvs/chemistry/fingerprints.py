from __future__ import annotations

from typing import Literal

FingerprintKind = Literal["morgan", "rdkit"]


def morgan_fingerprint(
    mol,
    *,
    radius: int = 2,
    n_bits: int = 2048,
    use_chirality: bool = True,
):
    from rdkit.Chem import rdFingerprintGenerator

    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=int(radius),
        fpSize=int(n_bits),
        includeChirality=bool(use_chirality),
    )
    return generator.GetFingerprint(mol)


def rdkit_fingerprint(
    mol,
    *,
    fp_size: int = 2048,
    min_path: int = 1,
    max_path: int = 7,
):
    from rdkit import Chem

    return Chem.RDKFingerprint(
        mol,
        fpSize=int(fp_size),
        minPath=int(min_path),
        maxPath=int(max_path),
    )


def fingerprint_from_molecule(
    mol,
    *,
    kind: FingerprintKind = "morgan",
    **kwargs,
):
    if kind == "morgan":
        return morgan_fingerprint(mol, **kwargs)
    if kind == "rdkit":
        return rdkit_fingerprint(mol, **kwargs)
    raise ValueError(f"Unsupported fingerprint kind: {kind}")


def fingerprint_to_bitstring(fp) -> str:
    return fp.ToBitString()


def pack_fingerprint(fp) -> bytes:
    import numpy as np

    return np.packbits(np.frombuffer(fp.ToBitString().encode("ascii"), dtype=np.uint8) == ord("1")).tobytes()


def packed_fingerprint(data: bytes | None, nbits: int) -> bytes | None:
    """Read packed bits or convert the ASCII rows written by older projects."""
    if not data:
        return None
    if len(data) == nbits and not data.strip(b"01"):
        import numpy as np

        return np.packbits(np.frombuffer(data, dtype=np.uint8) == ord("1")).tobytes()
    if len(data) == (nbits + 7) // 8:
        return data
    return None


def unpack_fingerprints(rows, nbits: int):
    import numpy as np

    packed = np.frombuffer(b"".join(rows), dtype=np.uint8).reshape(-1, (nbits + 7) // 8)
    return np.unpackbits(packed, count=nbits, axis=1)


def tanimoto_similarity(fp_a, fp_b) -> float:
    from rdkit import DataStructs

    return float(DataStructs.TanimotoSimilarity(fp_a, fp_b))


__all__ = [
    "FingerprintKind",
    "fingerprint_from_molecule",
    "fingerprint_to_bitstring",
    "morgan_fingerprint",
    "rdkit_fingerprint",
    "tanimoto_similarity",
]
