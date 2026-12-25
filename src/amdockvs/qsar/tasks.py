"""What a worker runs to calculate the descriptors of a batch of molecules.

No SQL and no job declaration here: a worker loads this module and nothing of `jobs`, `api` or `models`.
"""
from __future__ import annotations

from functools import cache
from typing import Any

from ms_flow.table import pack_table

from amdockvs.chemistry.descriptors import calculate_alert_rows, calculate_descriptor_rows
from amdockvs.core.constants import AMDOCKVS_OFFLOADABLE_EXECUTORS
from amdockvs.core.jobs import task
from amdockvs.core.payloads import read_placed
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
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def calculate_descriptor_batch(payload: dict):
    """Calculate RDKit descriptors for one ligand batch."""
    # The worker gets each molecule's bytes in its item and COMPUTES; it returns rows for the
    # engine-side sink to persist. It does not open a DB connection.
    rows = calculate_descriptor_rows(read_placed(payload.get("items") or (), "structure"), fingerprint=payload.get("fp"),
                                     rdkit2d=bool(payload.get("rdkit2d")))
    return _descriptor_graph_payload(rows)


_ALERT_COLUMNS = ("pains_matches",)


@task(
    name="amdock_calculate_alerts_batch",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def calculate_alerts_batch(payload: dict):
    """Calculate PAINS alerts for one ligand batch."""
    rows = calculate_alert_rows(read_placed(payload.get("items") or (), "structure"))
    return {"molecules": [{"id": row["id"], "pains_matches": row["pains_matches"]} for row in rows]}


@task(
    name="amdock_calculate_identity_batch",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def calculate_identity_batch(payload: dict):
    """Calculate one identity key (InChIKey or canonical SMILES) for one ligand batch."""
    from amdockvs.chemistry.structures import mol_from_bytes
    from amdockvs.io.rows import identity_fields

    key = str(payload["identity"])
    rows = []
    for item in read_placed(payload.get("items") or (), "structure"):
        mol = mol_from_bytes(item.get("structure"), item.get("structure_kind")) if item.get("structure") else None
        if mol is not None:  # unreadable: left out, so it keeps saying "not computed"
            rows += identity_representations(identity_fields(mol, (key,)), molecule_id=int(item["molecule_id"]))
    return {"molecule_representations": rows}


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
    name="amdock_qsar_train_model",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def train_model_task(payload: dict) -> dict:
    """Fit one model from the design matrix of the job and return its serialized state."""
    from amdockvs.qsar.job_data import read_inputs
    from amdockvs.qsar.modeling import model_bytes
    from amdockvs.qsar.training import train_on_arrays

    data = read_inputs(payload["data_path"], sidecar=payload.get("data_index"))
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
        "qsar_models": [{**record, "artifact_bytes": model_bytes(fitted), "$ref": ref}],
        "qsar_model_members": [{**member, "model_ref": ref} for member in members],
    }


@task(
    name="amdock_qsar_predict_rows",
    executor="compute",
    supported_executors=AMDOCKVS_OFFLOADABLE_EXECUTORS,
)
def predict_rows_task(payload: dict) -> dict:
    """Features computed from each molecule's structure; a
    molecule that does not parse, or whose features cannot be computed, is left unscored."""
    from amdockvs.chemistry.structures import mol_from_bytes

    ids, columns = _predict(
        ((int(item["molecule_id"]), item) for item in read_placed(payload.get("items") or (), "structure")),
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
        molecules.append({"id": molecule_id, **{
            col: row[col] for col in ("n_atoms", *BASIC_DESCRIPTOR_FIELDS) if col in row
        }})
        if row.get("fp_binary"):
            fingerprints.append({
                "molecule_id": molecule_id,
                "fp_type": row["fp_type"],
                "nbits": int(row["fp_nbits"]),
                "radius": int(row["fp_radius"]),
                "fp_binary": row["fp_binary"],
            })
        if row.get("rdkit2d"):
            blocks.append({"molecule_id": molecule_id, "block": "rdkit2d", "values_json": row["rdkit2d"],
                           "payload_id": None})
    return {"molecules": _packed_descriptors(molecules), "fingerprints": _packed_bits(fingerprints),
            "descriptor_blocks": blocks}


def _packed_descriptors(rows: list[dict]):
    """Whole descriptor rows as a table: the sink writes it as it comes. Rows with only some of the
    columns (a filter's missing properties) stay rows, to be merged with what the project holds."""
    import pyarrow as pa

    from amdockvs.project.molecule_schema import DESCRIPTOR_COLUMNS

    names = {"id", *BASIC_DESCRIPTOR_FIELDS}
    if not rows or any(row.keys() != names for row in rows):
        return rows
    return pack_table(pa.Table.from_pylist(
        rows, schema=pa.schema([("id", pa.int64()), *DESCRIPTOR_COLUMNS])))


def _packed_bits(rows: list[dict]):
    import pyarrow as pa

    return rows and pack_table(pa.Table.from_pylist(rows, schema=pa.schema([
        ("molecule_id", pa.int64()), ("fp_type", pa.string()), ("nbits", pa.int32()), ("radius", pa.int32()),
        ("fp_binary", pa.large_binary())])))
