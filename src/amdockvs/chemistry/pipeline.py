"""Compose the ligand chemistry cores into one batch -> batch pass.

Pure: no `Path`, no database, no `output_dir`. A list of molecules goes in, a list of the
same length comes out, and the same function serves both modes — `transform_ligand_rows`
runs it over rows of the project db, `transform_ligand_shard` over a shard file.

Two contracts make that possible:

**Batch, not molecule.** Steps take the whole batch, because protonation is genuinely a
batch operation: Dimorphite and OpenBabel run once over a set (`protonation.py:152`). A
per-molecule pipeline would have to break protonation apart to fit.

**Position is identity.** The output list is the same length and order as the input, so the
caller can zip it back against whatever it loaded the molecules from. A molecule that fails
does not vanish — its slot holds the exception, and later steps pass it through untouched.
Raising instead would throw away 999 good molecules for one bad one.
"""

from __future__ import annotations

import inspect
from typing import Any, Callable, Iterable, Sequence

from amdockvs.core import rdkit_log
from amdockvs.chemistry.conformers import DEFAULT_EMBED_TIMEOUT_S, generate_conformer_ensemble
from amdockvs.chemistry.protonation import protonate_molecule_batch
from amdockvs.chemistry.tools import (
    generate_ligand_3d,
    minimize_ligand_molecule,
    standardize_ligand_molecule,
)

# A slot is a molecule or the exception that replaced it.
Slot = Any
Step = Callable[..., list[Slot]]
# How far a run is, from 0 to 1.
Progress = Callable[[float], None]


def kwargs_for(func: Callable[..., Any], params) -> dict:
    """Keep only the keys `func` declares.

    Callers hand every step the same bag of parameters (`ph`, `run_id`, `num_conformers`, ...)
    and each core takes the ones it understands. An undeclared key was already ignored before,
    when the service picked keys by hand — this just stops doing it in five places.
    """
    signature = inspect.signature(func)
    if any(p.kind is p.VAR_KEYWORD for p in signature.parameters.values()):
        return dict(params)
    return {key: value for key, value in dict(params).items() if key in signature.parameters}


def _lift(core: Callable[..., Any]) -> Step:
    """Turn a molecule -> molecule core into a batch step that keeps position and failures."""

    def step(mols: Sequence[Slot], progress: Progress | None = None, **params) -> list[Slot]:
        kwargs = kwargs_for(core, params)
        out: list[Slot] = []
        for mol in mols:
            if isinstance(mol, Exception) or mol is None:
                out.append(mol)
            else:
                rdkit_log.about(rdkit_log.label_of(mol))
                try:
                    out.append(core(mol, **kwargs))
                except Exception as exc:  # noqa: BLE001 — the slot carries it to the caller
                    out.append(exc)
            if progress is not None:
                progress(len(out) / len(mols))
        rdkit_log.about(None)
        return out

    return step


def _protonate(mols: Sequence[Slot], progress: Progress | None = None, **params) -> list[Slot]:
    """The one genuinely batched step: one call for the whole set, then scatter back.

    `protonate_molecule_batch` keys by a positive int id and may drop entries, so positions
    are used as ids (offset by one, since it discards id 0) and a missing result becomes an
    exception in its own slot rather than a shorter list. One call, so `progress` is not told
    how far it is: `run_pipeline` reports the step done when it returns.
    """
    method = str(params.get("method") or "dimorphite")
    entries = [
        (index + 1, mol)
        for index, mol in enumerate(mols)
        if not isinstance(mol, Exception) and mol is not None
    ]
    if not entries:
        return list(mols)
    try:
        results = protonate_molecule_batch(entries, method=method, params=params)
    except Exception as exc:  # noqa: BLE001 — one failed backend must not lose the batch
        return [mol if isinstance(mol, Exception) else exc for mol in mols]
    out: list[Slot] = []
    for index, mol in enumerate(mols):
        if isinstance(mol, Exception) or mol is None:
            out.append(mol)
            continue
        protonated = results.get(index + 1)
        out.append(
            protonated
            if protonated is not None
            else ValueError("The selected protonation method returned no structure.")
        )
    return out


def _conformers(mol, **params):
    ensemble, _conformer_ids = generate_conformer_ensemble(
        mol, **kwargs_for(generate_conformer_ensemble, params)
    )
    return ensemble


LIGAND_STEPS: dict[str, Step] = {
    "standardize": _lift(standardize_ligand_molecule),
    "protonate": _protonate,
    "generate_3d": _lift(generate_ligand_3d),
    "conformers": _lift(_conformers),
    "minimize": _lift(minimize_ligand_molecule),
}

#: The steps that change the molecule itself — its atoms, bonds or protonation state. The others
#: only move the atoms it already has (an embedding, a conformer, a minimisation), so a pose
#: docked before them is still a pose of this molecule. A structural step makes it another
#: molecule, and whatever was docked belongs to the one that is gone.
STRUCTURAL_LIGAND_STEPS = frozenset({"standardize", "protonate"})


def run_pipeline(mols: Iterable[Slot], steps: Sequence[tuple[str, dict]],
                 progress: Progress | None = None) -> list[Slot]:
    """Run `steps` in order over the whole batch. Returns one slot per input molecule.

    `progress` is told how far the run is, from 0 to 1: each step has an equal share, and a
    step that goes molecule by molecule reports each one. Without it, the job monitor showed
    every task stuck where its caller left it for the whole run (50% for ligand chemistry).
    ponytail: equal shares, though a 3D embedding costs far more than a protonation.
    """
    batch = list(mols)
    steps = list(steps)
    for at, (name, params) in enumerate(steps):
        step = LIGAND_STEPS.get(name)
        if step is None:
            raise ValueError(f"Unsupported ligand chemistry operation: {name}")
        told = None
        if progress is not None and batch:
            told = (lambda done, at=at: progress((at + done) / len(steps)))
        params = {key: value for key, value in dict(params or {}).items() if key != "progress"}
        batch = step(batch, progress=told, **params)
        for slot in batch:
            # The step a molecule failed at, for the reason it is excluded with.
            if isinstance(slot, Exception) and not hasattr(slot, "step"):
                slot.step = name
        if progress is not None:
            progress((at + 1) / len(steps))
    return batch


def normalize_steps(operations) -> list[tuple[str, dict]]:
    """Accept a bare operation name, or (name, params) pairs, as a step list.

    Single-operation callers (`protonate_ligands()` and friends) stay one-liners.
    """
    if isinstance(operations, str):
        return [(operations.strip().lower(), {})]
    steps: list[tuple[str, dict]] = []
    for item in operations or ():
        if isinstance(item, str):
            steps.append((item.strip().lower(), {}))
            continue
        name, params = item
        steps.append((str(name).strip().lower(), dict(params or {})))
    return steps


def describe_step(name: str, params) -> str:
    """One line on what a step runs, with the settings it was given (or its defaults)."""
    p = dict(params or {})
    if name == "standardize":
        return "standardize: standardize_ligand_molecule (RDKit MolStandardize)"
    if name == "protonate":
        return f"protonate: protonate_molecule_batch ({p.get('method') or 'dimorphite'}, pH {p.get('ph', 7.4)})"
    if name == "generate_3d":
        attempts = int(p.get("attempts") or 1)
        kept = f"best of {attempts} by MMFF energy (UFF if MMFF lacks parameters)" if attempts > 1 else "one embedding, not optimized"
        timeout = p.get("timeout_s", DEFAULT_EMBED_TIMEOUT_S)
        limit = f"{timeout} s embedding limit per ligand" if timeout else "unlimited embedding time"
        return f"generate_3d: generate_ligand_3d (RDKit {str(p.get('method') or 'etkdgv3').upper()}, {kept}, {limit})"
    if name == "conformers":
        return f"conformers: generate_conformer_ensemble ({p.get('num_conformers', 20)} conformers)"
    if name == "minimize":
        return f"minimize: minimize_ligand_molecule ({str(p.get('forcefield') or 'mmff').upper()})"
    return name


def describe_chemistry(params) -> list[str]:
    """The lines a chemistry job's chunk goes through, for the job monitor: `params` is the
    job's (a dict or its model), with `operation` and the shared `params` every step gets."""
    given = params.model_dump() if hasattr(params, "model_dump") else dict(params or {})
    shared = dict(given.get("params") or {})
    return [describe_step(name, {**shared, **step}) for name, step in normalize_steps(given.get("operation"))]


__all__ = ["LIGAND_STEPS", "STRUCTURAL_LIGAND_STEPS", "describe_chemistry", "describe_step", "kwargs_for", "normalize_steps",
           "run_pipeline"]
