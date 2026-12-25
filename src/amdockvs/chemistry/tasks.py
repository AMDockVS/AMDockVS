"""What a worker runs to change the chemistry of molecules: of rows or of a predicted structure.

No SQL and no job declaration here: a worker loads this module and nothing of `jobs`, `api` or `models`.
"""
from __future__ import annotations

import json
from typing import Any

from ms_flow.payloads import scratch_file
from ms_flow.table import pack_table

from amdockvs.chemistry.service import transform_ligand_rows, transform_receptor_rows
from amdockvs.chemistry.tools.esmfold import predict_structure, sequence_from_structure
from amdockvs.core.constants import AMDOCKVS_OFFLOADABLE_EXECUTORS, SERIES_RECEPTORS
from amdockvs.core.jobs import task
from amdockvs.core.payloads import read_placed, structure_payload
from amdockvs.core.rows import encoded_structures, molecule_model_row, molecule_model_table, molecule_tables
from amdockvs.core.vocab import ModelSource


def _chemistry_graph_payload(
    updates: list[dict[str, Any]], failures: list[dict[str, Any]] = (), *, extra_data: bool = True
) -> dict[str, list]:
    """Map chemistry updates into what the sink writes: the molecules' state and their models as
    packed tables, their structures as their container holds them (`encoded_structures`).
    ``extra_data`` False leaves the molecules' own as it is.

    A molecule that failed is marked excluded with the step and error as the reason: later
    steps skip it, and Filter's "Excluded" scope lists it and brings it back.
    """
    molecules: list[dict[str, Any]] = []
    molecule_models: list[dict[str, Any]] = []
    structures: dict[int, Any] = {}
    for update in updates:
        entity_id = int(update.get("entity_id") or 0)
        if entity_id <= 0:
            continue
        mol_row: dict[str, Any] = {"id": entity_id}
        if extra_data:
            mol_row["extra_data_json"] = json.dumps(dict(update.get("extra_data") or {}), ensure_ascii=False)
        state = dict(update.get("state") or {})
        for key in ("has_3d", "has_hs", "is_minimized", "conformer_count"):
            if key in state:
                mol_row[key] = state[key]
        mol_row.update(update.get("descriptors") or {})
        if "current_structure" in update:
            structures[entity_id] = update["current_structure"]
            mol_row["has_current"] = update["current_structure"] is not None
        molecules.append(mol_row)
        molecule_models.extend(update.get("model_rows") or ())
    failed = [
        # One cut per failing step, not per message: the messages are in the job's failure samples.
        {"id": int(f["entity_id"]), "excluded": True,
         "exclusion_reason": f.get("exclusion_reason") or f"Failed: {str(f.get('error') or 'error').split(': ', 1)[0]}"}
        for f in failures
        if int(f.get("entity_id") or 0) > 0
    ]
    return {
        "molecules": [pack_table(table) for table in molecule_tables(molecules)],
        "molecule_structures": [encoded_structures(structures)] if structures else [],
        "molecule_models": [pack_table(molecule_model_table(molecule_models))] if molecule_models else [],
        "molecule_failures": failed,
    }


@task(
    name="amdock_ligand_chemistry_batch",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def ligand_chemistry_task(payload: dict, progress_cb=None):
    """Apply a reusable ligand chemistry operation and persist metadata updates."""
    result = transform_ligand_rows(
        operations=payload.get("operation") or "",
        rows=read_placed(payload.get("rows") or (), "structure"),
        params=dict(payload.get("params") or {}),
        progress_cb=progress_cb,
    )
    updates = list(result.get("updates") or [])
    failures = list(result.get("failures") or [])
    failure_count = int(result.get("failure_count") or 0)
    processed_count = int(result.get("processed_count") or len(updates) + failure_count)
    # An all-failed chunk still delivers molecule-specific embedding exclusions to Strata.
    if processed_count > 0 and not updates and failures and not any(f.get("exclusion_reason") for f in failures):
        sample = list(result.get("failure_samples") or [])
        raise RuntimeError(
            "Ligand chemistry batch failed for every molecule. "
            f"processed={processed_count} failed={failure_count} samples={sample[:3]}"
        )
    return _chemistry_graph_payload(updates, failures)


@task(
    name="amdock_receptor_chemistry_batch",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def receptor_chemistry_task(payload: dict, progress_cb=None):
    """Apply a reusable receptor chemistry operation and persist metadata updates."""
    rows = read_placed(payload.get("rows") or (), "structure")
    updates = transform_receptor_rows(
        operation=str(payload.get("operation") or ""),
        rows=rows,
        params=dict(payload.get("params") or {}),
        progress_cb=progress_cb,
    )
    if list(payload.get("rows") or []) and not updates:
        raise RuntimeError("Receptor chemistry batch produced no updates.")
    return _chemistry_graph_payload(list(updates or []))


@task(
    name="amdock_receptor_prediction",
    executor="thread",
    supported_executors=("thread",),
)
def receptor_prediction_task(payload: dict, progress_cb=None):
    """One protein per chunk: a failed call fails that protein only, not credits spent on others."""
    row = dict(payload["row"])
    receptor_id = int(row["id"])
    sequence = str(payload.get("sequence") or "")
    if not sequence:
        if not payload.get("structure"):
            raise ValueError(f"Receptor {receptor_id} has neither a sequence nor a structure to read one from.")
        with scratch_file(payload["structure"], f".{payload.get('structure_kind') or 'cif'}") as path:
            sequence = sequence_from_structure(path)
    metrics, cif, pae = predict_structure(sequence, model=str(payload["model"]))
    if metrics.get("potential_sequence_of_concern"):
        print(f"ESMFold flagged receptor {receptor_id} as a potential sequence of concern.")
    if progress_cb is not None:
        progress_cb(100.0)

    current = structure_payload(cif, "cif", SERIES_RECEPTORS)
    return {
        "molecules": [{
            "id": receptor_id,
            # The first prediction is also the canonical structure of a protein that had none.
            **({"current_structure": current} if row.get("has_stored") else {"stored_structure": current}),
            "has_3d": True,
            "has_hs": False,
            "is_minimized": False,
            "conformer_count": 1,
        }],
        "molecule_models": [
            molecule_model_row(
                molecule_id=receptor_id,
                # The first prediction is the stored structure; a later one keeps its own bytes,
                # as the next edit or Build replaces the current one.
                **({"structure": current} if row.get("has_stored") else {"slot": "stored"}),
                source=ModelSource.ESMFOLD,
                data=json.dumps({**metrics, "pae": pae}),
            )
        ],
    }


