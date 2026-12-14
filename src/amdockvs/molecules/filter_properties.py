"""Calculate and reuse the filter properties of one molecule batch."""
from __future__ import annotations

import json

import pyarrow as pa
import pyarrow.compute as pc

from amdockvs.chemistry.descriptors import calculate_filter_properties
from amdockvs.chemistry.filtering import SmallMoleculeFilterField as F, SmallMoleculeFilterValues, ro5_violations
from amdockvs.chemistry.structures import mol_from_bytes, with_structures
from amdockvs.core.payloads import has_structure
from amdockvs.molecules.filter_index import structure_versions
from amdockvs.io.formats import read_smiles_text


def calculate_missing(project, batch, results, fields, rules, check, *, deferred_pains=None):
    """``results``: the evaluation table (``id``, ``verdict``, ``known:<field>``); only its
    undecided rows are calculated."""
    from amdockvs.molecules.filtering import known_column

    undecided = results.filter(pc.equal(results["verdict"], -1)).select(["id", *map(known_column, fields)])
    missing = {
        row["id"]: {field for field in fields if not row[known_column(field)]}
        for row in undecided.to_pylist()
    }
    if not missing:
        return {}, {}
    columns = ["id", "record", "format", "has_current", "has_stored",
               *(field for field in fields if field != F.PAINS_MATCHES)]
    rows = batch.select(columns).filter(pc.is_in(batch["id"], value_set=pa.array(list(missing))))
    versions = structure_versions(project, rows)
    rows = rows.to_pylist()
    calculated = {}
    records = {}
    source = (row for row in rows if row["record"] or has_structure(row))
    for i, row in enumerate(with_structures(project, source)):
        if i % 128 == 0:
            check()
        raw, kind = row["structure"], row["structure_kind"]
        if not raw:
            continue
        try:
            if kind in {"smi", "smiles"}:
                mol = read_smiles_text(raw.decode(errors="replace"))
            else:
                mol = mol_from_bytes(raw, kind)
        except (ValueError, RuntimeError):
            continue
        if mol is None:
            continue
        mid = row["id"]
        row["version"] = versions.get(mid)
        values = _calculate_until_failure(mol, row, missing[mid], rules, deferred_pains)
        if "pains_matches" in values:
            values["pains_matches_json"] = json.dumps(values.pop("pains_matches"))
        if values:
            calculated[mid] = values
            records[mid] = (versions.get(mid), values)
    return calculated, records


def _calculate_until_failure(mol, row, missing, rules, deferred_pains=None):
    values = {}
    for rule, required in rules:
        unavailable = missing.intersection(required)
        if not unavailable:
            continue  # Rules with all inputs already present passed in the initial SQL evaluation.
        if deferred_pains is not None and rule.field == F.PAINS_MATCHES:
            deferred_pains[row["id"]] = (row.get("version"), mol.ToBinary())
            break  # PAINS is last by cost.
        if needed := unavailable.difference(values):
            try:
                new_values = calculate_filter_properties(mol, needed)
            except (ValueError, RuntimeError):
                continue
            values.update(new_values)
            row.update(new_values)
        if not unavailable.issubset(values) or (rule.field == F.N_ATOMS and values[F.N_ATOMS] <= 0):
            continue
        tested = SmallMoleculeFilterValues(
            pains_matches=tuple(values[F.PAINS_MATCHES]) if rule.field == F.PAINS_MATCHES else None,
            ro5_violations=ro5_violations(row) if rule.field == F.RO5_VIOLATIONS else None,
            descriptors=row,
            n_atoms=row.get(F.N_ATOMS) or 0,
        )
        if not tested.passes_rule(rule):
            break
    return values


def merge_values(batch, calculated):
    """Keep current properties and fill only missing values for a matching structure."""
    if not calculated:
        return batch, ()
    ids = batch["id"].to_pylist()
    changed = set()
    for name in {name for values in calculated.values() for name in values}:
        field = batch.schema.field(name)
        known = batch[name].to_pylist()
        fillers = []
        for mid, value in zip(ids, known):
            missing = value is None
            if name == "n_atoms":
                missing = value is None or value <= 0
            elif name == "pains_matches_json":
                missing = value is None or not value.lstrip().startswith("[")
            replacement = calculated.get(mid, {}).get(name) if missing else None
            if replacement is not None:
                changed.add(mid)
            fillers.append(replacement)
        updates = pa.array(fillers, type=field.type)
        batch = batch.set_column(batch.schema.get_field_index(name), field, pc.coalesce(updates, batch[name]))
    return (_refresh_derived(batch) if changed else batch), changed


def merge_cached_values(project, batch, outcomes):
    """Fill missing properties when the cached outcome still names the current structure."""
    at = pc.index_in(batch["id"], value_set=outcomes["id"])
    properties = pc.take(outcomes["properties"], at)
    changed = pa.repeat(pa.scalar(False), batch.num_rows)
    names = set()
    if properties.null_count == batch.num_rows:
        return batch, changed, names

    versions = pa.array(list(structure_versions(project, batch).values()), type=pa.int64())
    cached = pc.take(outcomes["payload"], at)
    same = pc.or_(pc.fill_null(pc.equal(versions, cached), False), pc.and_(pc.is_null(versions), pc.is_null(cached)))
    for field in properties.type:
        name = field.name
        known = batch[name]
        if name == "n_atoms":
            missing = pc.invert(pc.fill_null(pc.greater(known, 0), False))
        elif name == "pains_matches_json":
            missing = pc.invert(pc.fill_null(pc.starts_with(pc.utf8_ltrim_whitespace(known), "["), False))
        else:
            missing = pc.is_null(known)
        value = pc.struct_field(properties, name)
        fill = pc.and_(pc.and_(same, missing), pc.is_valid(value))
        if pc.any(fill).as_py():
            batch = batch.set_column(batch.schema.get_field_index(name), field, pc.if_else(fill, value, known))
            changed = pc.or_(changed, fill)
            names.add(name)
    return (_refresh_derived(batch) if names else batch), changed, names


def _refresh_derived(batch):
    if {"pains_any", "pains_matches_json"} <= set(batch.column_names):
        from amdockvs.project.strata_store import pains_any_column

        flag = pc.coalesce(batch["pains_any"], pains_any_column(batch["pains_matches_json"]))
        batch = batch.set_column(batch.schema.get_field_index("pains_any"), "pains_any", flag)
    if "ro5_violations" in batch.column_names:
        from amdockvs.project.strata_store import ro5_violations_column

        batch = batch.set_column(batch.schema.get_field_index("ro5_violations"),
                                 "ro5_violations", ro5_violations_column(batch))
    return batch
