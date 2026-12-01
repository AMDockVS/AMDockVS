"""What a worker runs to calculate the descriptors of a batch of molecules.

No SQL and no job declaration here: a worker loads this module and nothing of `jobs`, `api` or `models`.
"""
from __future__ import annotations

import json
from functools import cache
from typing import Any

from amdockvs.chemistry.descriptors import calculate_alert_rows, calculate_descriptor_rows
from amdockvs.core.constants import AMDOCKVS_OFFLOADABLE_EXECUTORS
from amdockvs.core.jobs import task
from amdockvs.core.payloads import structure_payload
from amdockvs.core.record_fields import BASIC_DESCRIPTOR_FIELDS, PredictionValues
from amdockvs.io.rows import identity_representations


PREDICTION_COLUMNS = tuple(PredictionValues.model_fields)


@cache
def prediction_schema():
    import pyarrow as pa
    from ms_flow.collection_schema import arrow_schema, compile_columns

    values = arrow_schema(compile_columns(PredictionValues))
    # Existing prediction containers store all columns as nullable.
    return pa.schema([pa.field("key", pa.int64()), *(field.with_nullable(True) for field in values)])


@task(
    name="amdock_calculate_descriptor_batch",
    description="Calculate RDKit descriptors for one ligand batch.",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def calculate_descriptor_batch(payload: dict):
    # The worker gets each molecule's bytes in its item and COMPUTES; it returns rows for the
    # engine-side sink to persist. It does not open a DB connection.
    rows = calculate_descriptor_rows(list(payload.get("items") or []), fingerprint=payload.get("fp"),
                                     rdkit2d=bool(payload.get("rdkit2d")))
    return _descriptor_graph_payload(rows)


_ALERT_COLUMNS = ("pains_matches",)


@task(
    name="amdock_calculate_alerts_batch",
    description="Calculate PAINS alerts and identity keys for one ligand batch.",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def calculate_alerts_batch(payload: dict):
    rows = calculate_alert_rows(list(payload.get("items") or []))
    return {
        "molecules": [{"id": row["id"], "pains_matches": row["pains_matches"]} for row in rows],
        "molecule_representations": [r for row in rows for r in identity_representations(row, molecule_id=row["id"])],
    }


def _bits(mol, radius: int, nbits: int):
    import numpy as np

    from amdockvs.chemistry.fingerprints import morgan_fingerprint

    bits = morgan_fingerprint(mol, radius=int(radius), n_bits=int(nbits))
    return np.frombuffer(bits.ToBitString().encode("ascii"), dtype=np.uint8) - ord("0")


def _feature_vector(mol, fitted) -> list[float] | None:
    """What the model was trained on, computed from the molecule: the row path reads the same
    values off the stored fingerprint or the rdkit2d block."""
    import numpy as np

    from amdockvs.chemistry.descriptors import calculate_rdkit2d_descriptors

    if fitted.feature_kind == "ecfp4":
        return list(_bits(mol, fitted.fp_radius or 2, fitted.fp_nbits or 2048))
    values = calculate_rdkit2d_descriptors(mol)
    return [float(values.get(name, np.nan)) for name in fitted.feature_names] if values else None


def _domain(mols, fitted):
    """Each molecule's applicability-domain similarity to the model's training set, or Nones
    for a model that stored no training fingerprints."""
    from amdockvs.qsar.modeling import domain_similarity

    train = fitted.training_bits()
    if train is None or not mols:
        return [None] * len(mols)
    query = [_bits(mol, fitted.ad_fp_radius, fitted.ad_fp_nbits) for mol in mols]
    return [float(v) for v in domain_similarity(train, query)]


def _predict(items, model_path, parse=None):
    import numpy as np

    from amdockvs.qsar.modeling import load_model

    fitted = load_model(model_path)
    ids, rows, mols = [], [], []
    for identifier, item in items:
        try:
            mol = item if parse is None else parse(item)
            vector = None if mol is None else _feature_vector(mol, fitted)
        except Exception:  # One malformed structure does not fail its batch.
            continue
        if vector is not None:
            ids.append(identifier)
            rows.append(vector)
            mols.append(mol)
    if not rows:
        return ids, dict.fromkeys(PREDICTION_COLUMNS, ())
    matrix = np.asarray(rows, dtype=float)
    return ids, {
        "value": fitted.predict(matrix),
        "confidence": fitted.predict_confidence(matrix),
        "positive_probability": fitted.predict_positive_probability(matrix),
        "ad_similarity": _domain(mols, fitted),
    }


@task(
    name="amdock_qsar_predict_shard",
    description="Score one library shard with a QSAR model.",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def predict_shard_task(payload: dict) -> dict:
    """One shard's predictions as an IPC part (key, value, confidence), keyed by
    `io.shards.shard_key`: the library is scored without a row of it in the database. A record
    that does not parse, or whose features cannot be computed, is left unscored."""
    from pathlib import Path

    import pyarrow as pa
    from ms_flow.core.data.catalog import file_row
    from ms_flow.core.data.shard import write_table

    from amdockvs.chemistry.shards import read_shard
    from amdockvs.io.shards import shard_key

    ids, mols = read_shard(payload["shard_path"], payload.get("shard"), payload.get("record_ids"))
    keys, columns = _predict(
        ((shard_key(payload.get("import_batch_id"), identifier), mol) for identifier, mol in zip(ids, mols)),
        payload["model_path"],
    )
    shard_id = int(payload["shard_id"])
    out = Path(str(payload["output_dir"])) / f"{shard_id}.arrows"
    part = payload["part"]
    schema = prediction_schema()
    table = pa.table([pa.array(keys, type=pa.int64()), *(
        pa.nulls(len(keys), type=field.type) if (values := columns[field.name]) is None
        else pa.array(values, type=field.type) for field in list(schema)[1:]
    )], schema=schema)
    write_table(out, table, origin=shard_id, part=part)
    return file_row(out, role=payload["role"], generation_id=payload["generation_id"], part=part)


@task(
    name="amdock_qsar_train_model",
    description="Fit, validate and save one QSAR model.",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def train_model_task(payload: dict) -> dict:
    """Fit one model from the design matrix of the job and return its serialized state."""
    import numpy as np

    from amdockvs.qsar.modeling import model_bytes
    from amdockvs.qsar.training import train_on_arrays

    data = np.load(str(payload["data_path"]), allow_pickle=False)
    spec = dict(payload["spec"])
    groups = data["groups"].tolist() if data["groups"].size else None
    names = data["names"].tolist() if data["names"].size else [f"bit_{i}" for i in range(data["x"].shape[1])]
    fitted, record, members = train_on_arrays(
        x=data["x"].astype(float), y=data["y"], ids=data["ids"].tolist(), is_test=data["is_test"],
        folds=data["folds"], groups=groups, names=names, spec=spec,
    )
    if "ad_fp" in data and data["ad_fp"].size:
        fitted.ad_fingerprints = data["ad_fp"]
        fitted.ad_fp_radius, fitted.ad_fp_nbits = int(data["ad_radius"]), int(data["ad_nbits"])
    ref = f"model::{spec['identity']}"
    return {
        "qsar_models": [{**record, "model_payload_id": structure_payload(model_bytes(fitted), "joblib", "qsar_models"),
                         "$ref": ref}],
        "qsar_model_members": [{**member, "model_ref": ref} for member in members],
    }


@task(
    name="amdock_qsar_predict_rows",
    description="Score one batch of molecules with a QSAR model.",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def predict_rows_task(payload: dict) -> dict:
    """Features computed from each molecule's structure, the same way the shards are scored; a
    molecule that does not parse, or whose features cannot be computed, is left unscored."""
    from amdockvs.chemistry.structures import mol_from_bytes

    ids, columns = _predict(
        ((int(item["molecule_id"]), item) for item in payload.get("items") or ()),
        payload["model_path"], lambda item: mol_from_bytes(item["structure"], item.get("structure_kind")),
    )
    model_id = int(payload["model_id"])
    return {"qsar_predictions": [
        {"molecule_id": mid, "model_id": model_id,
         **{key: None if values is None or values[i] is None else float(values[i])
            for key, values in columns.items()}}
        for i, mid in enumerate(ids)
    ]}


def _descriptor_graph_payload(rows: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    """Shape descriptor rows for DESCRIPTOR_GRAPH_OUTPUT: descriptor values upserted onto
    MoleculeRecord columns, optional Morgan fingerprints upserted into FingerprintRecord."""
    molecules: list[dict[str, Any]] = []
    fingerprints: list[dict[str, Any]] = []
    blocks: list[dict[str, Any]] = []
    for row in rows:
        if str(row.get("status") or "") != "completed":
            continue
        molecule_id = int(row.get("molecule_id") or 0)
        molecules.append({"id": molecule_id, **{col: row.get(col) for col in BASIC_DESCRIPTOR_FIELDS}})
        if row.get("fp_binary"):
            fingerprints.append({
                "molecule_id": molecule_id,
                "fp_type": row["fp_type"],
                "nbits": int(row["fp_nbits"]),
                "radius": int(row["fp_radius"]),
                "fp_binary": b"",
                "payload_id": structure_payload(row["fp_binary"], "bits", "fingerprints"),
            })
        if row.get("rdkit2d"):
            blocks.append({"molecule_id": molecule_id, "block": "rdkit2d", "values_json": {},
                           "payload_id": structure_payload(json.dumps(row["rdkit2d"], separators=(",", ":")),
                                                           "json", "descriptors")})
    return {"molecules": molecules, "fingerprints": fingerprints, "descriptor_blocks": blocks}
