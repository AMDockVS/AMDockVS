from __future__ import annotations

from math import ceil
from operator import index
from time import monotonic


DEFAULT_EMBED_TIMEOUT_S = 30


class EmbeddingError(ValueError):
    """The molecule could not be embedded with the requested settings."""


class EmbeddingTimeout(EmbeddingError):
    """The molecule used its embedding time budget."""


def normalize_embed_timeout(timeout_s: int) -> int:
    try:
        seconds = index(timeout_s)
    except TypeError:
        raise ValueError("3D time limit must be a whole number of seconds.") from None
    if not 0 <= seconds < 2**32:
        raise ValueError("3D time limit is out of range.")
    return seconds


class EmbeddingBudget:
    def __init__(self, timeout_s: int):
        self.seconds = normalize_embed_timeout(timeout_s)
        self.deadline = monotonic() + self.seconds if self.seconds else None

    def remaining_seconds(self) -> int:
        if self.deadline is None:
            return 0
        remaining = self.deadline - monotonic()
        if remaining <= 0:
            self._expired()
        # RDKit takes whole seconds, with zero disabling its timer.
        return ceil(remaining)

    def _expired(self) -> None:
        raise EmbeddingTimeout(f"3D embedding exceeded the {self.seconds} s time limit.")

    def embed(self, mol, params, *, num_conformers: int = 1) -> list[int]:
        from rdkit.Chem import AllChem

        params.timeout = self.remaining_seconds()
        ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=num_conformers, params=params))
        if any(cid < 0 for cid in ids):  # RDKit may return [-1] on timeout.
            self._expired()
        self.remaining_seconds()
        return ids


def generate_3d_molecule(
    mol,
    *,
    random_seed: int = 0xF00D,
    optimize: bool = True,
    timeout_s: int = DEFAULT_EMBED_TIMEOUT_S,
):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    work_mol = Chem.AddHs(Chem.Mol(mol))

    params = AllChem.ETKDGv3()
    params.randomSeed = int(random_seed)
    conf_ids = EmbeddingBudget(timeout_s).embed(work_mol, params)
    if not conf_ids:
        raise EmbeddingError("RDKit could not generate a 3D conformer.")
    if optimize:
        AllChem.UFFOptimizeMolecule(work_mol, confId=conf_ids[0])
    return work_mol


def generate_conformer_ensemble(
    mol,
    *,
    num_conformers: int = 20,
    random_seed: int = 0xF00D,
    prune_rms_thresh: float = 0.5,
    optimize: bool = True,
    timeout_s: int = DEFAULT_EMBED_TIMEOUT_S,
):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    work_mol = Chem.AddHs(Chem.Mol(mol))

    params = AllChem.ETKDGv3()
    params.randomSeed = int(random_seed)
    params.pruneRmsThresh = float(prune_rms_thresh)
    conf_ids = EmbeddingBudget(timeout_s).embed(work_mol, params, num_conformers=int(num_conformers))
    if not conf_ids:
        raise EmbeddingError("RDKit could not generate any conformers.")
    if optimize:
        for conf_id in conf_ids:
            AllChem.UFFOptimizeMolecule(work_mol, confId=int(conf_id))
    return work_mol, conf_ids


__all__ = ["generate_3d_molecule", "generate_conformer_ensemble"]
