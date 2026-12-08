"""What a worker runs to prepare docking inputs: entities of the project.

No SQL and no job declaration here: a worker loads this module and nothing of `jobs`, `api` or `models`.
"""
from __future__ import annotations

from typing import Any

from ms_flow.engine import chain, report, task

from amdockvs.core.payloads import read_placed
from amdockvs.core.rows import prep_row
from amdockvs.docking.preparation.profiles import get_preparation_profile


def _prep_rows_from_summary(summary: dict, *, entity_kind: str) -> list[dict[str, Any]]:
    """Map a preparation summary into receptor_preps / ligand_preps upsert rows.

    Successful and failed attempts are both persisted so Docking Studio can show why a
    molecule is not ready instead of leaving the failure invisible.
    """
    role_type = str(entity_kind or "").strip().lower()
    rows_out: list[dict[str, Any]] = []
    for update in list(summary.get("updates") or []):
        molecule_id = int(update.get("entity_id") or 0)
        if molecule_id <= 0:
            continue
        rows_out.append(
            prep_row(
                role_type=role_type,
                molecule_id=molecule_id,
                family=str(update.get("engine") or "ad4"),
                payload_id=update["prepared"],
                flex_payload_id=update.get("flex"),
                binding_site_id=int(update.get("binding_site_id") or 0),
                # Stored on the row: it is the only place the Preparation table can show them.
                warnings="\n".join(update.get("warnings") or []) or None,
            )
        )
    for failure in list(summary.get("failures") or []):
        molecule_id = int(failure.get("entity_id") or 0)
        if molecule_id <= 0:
            continue
        rows_out.append(
            prep_row(
                role_type=role_type,
                molecule_id=molecule_id,
                family=str(failure.get("engine") or summary.get("engine") or "ad4"),
                binding_site_id=int(failure.get("binding_site_id") or 0),
                error=str(failure.get("error") or "Preparation failed."),
            )
        )
    return rows_out


def prepare_entities(payload: dict, progress_cb=None):
    entity_kind = str(payload.get("entity_kind") or "")
    profile = get_preparation_profile(str(payload.get("engine") or "ad4"))
    summary = profile.prepare_entities(
        entity_kind=entity_kind,
        engine=str(payload.get("engine") or "ad4"),
        rows=read_placed(payload.get("rows") or (), "structure"),
        keep_waters=bool(payload.get("keep_waters")),
        keep_cofactors=bool(payload.get("keep_cofactors")),
        ion_charges=bool(payload.get("ion_charges")),
        progress_cb=progress_cb,
    )
    preps = _prep_rows_from_summary(summary, entity_kind=entity_kind)
    # ponytail: every failure is excluded, even an environment one (missing tool); Filter's
    # "Excluded" scope brings them back. Skip whole-batch failures if that bites.
    failures = [
        {
            "id": row.get("molecule_id") or row.get("receptor_molecule_id"),
            "excluded": True,
            # One cut per family: each error stays on its prep row.
            "exclusion_reason": f"Docking preparation ({row['family']}) failed",
        }
        for row in preps
        if row["error"] is not None
    ]
    return {f"{entity_kind}_preps": preps, "molecule_failures": failures}




# What the 3D and the Hs steps run: Generate 3D's defaults (ETKDGv3 adds the Hs), and the Hs of a
# 3D ligand added where they go, its charges as they are (no pH model).
_BUILD_STEPS = {"3d": [["generate_3d", {"method": "etkdgv3", "random_seed": 0xF00D, "fragment_mode": "keep"}]],
                "hs": [["protonate", {"method": "explicit_hs"}]]}


@task()
def built_ligands(payload: dict):
    """The 3D a ligand lacks and the Hs a 3D ligand lacks, when the job asks for them
    (`payload["build"]`): written to the molecule as Build writes them, so it ends with
    has_3d/has_hs; one that fails is excluded and not prepared."""
    build = dict(payload.get("build") or {})
    groups: dict[str, list] = {}
    for row in payload.get("rows") or () if payload.get("entity_kind") == "ligand" else ():
        need = "3d" if not row.get("has_3d") else "hs" if not row.get("has_hs") else None
        if need and build.get(need):
            groups.setdefault(need, []).append(row)
    out: dict[str, list] = {"molecules": [], "molecule_models": [], "molecule_failures": []}
    if not groups:
        return out
    from amdockvs.chemistry.service import transform_ligand_rows
    from amdockvs.chemistry.tasks import _chemistry_graph_payload

    for need, rows in groups.items():
        result = transform_ligand_rows(operations=_BUILD_STEPS[need], rows=read_placed(rows, "structure"),
                                       progress_cb=lambda percent: report(float(percent) / 100.0))
        for node, values in _chemistry_graph_payload(result["updates"], result["failures"]).items():
            out[node].extend(values)
    return out


@task()
def prepared_entities(payload: dict, previous: dict):
    """`prepare_entities` on what `built_ligands` left: a built ligand from its new structure,
    one it could not build left out (it is excluded already)."""
    built = {int(row["id"]): row["current_payload_id"] for row in previous.get("molecules") or ()
             if row.get("current_payload_id") is not None}
    failed = {int(row["id"]) for row in previous.get("molecule_failures") or ()}
    if built or failed:
        payload = {**payload, "rows": [
            {**row, "structure": built[int(row["id"])].data, "structure_kind": "sdf"}
            if int(row["id"]) in built else row
            for row in payload.get("rows") or () if int(row["id"]) not in failed]}
    return prepare_entities(payload, lambda percent: report(float(percent) / 100.0))


# One ligand preparation: what the engine needs first, then the engine's input.
prepare_ligands_chain = chain(built_ligands, prepared_entities)
