"""The molecule collections' Arrow schema and layout, light enough for a worker to import.

A worker that writes molecules (the import) builds its parts with these; `strata_store` reads them.
"""
from __future__ import annotations

from collections import Counter

import pyarrow as pa

from amdockvs.core.vocab import MoleculeType

# ---------------------------------------------------------------------------
# Bitmask roles & physical shard sizing per molecular class
# ---------------------------------------------------------------------------

ROLE_NONE = 0
ROLE_LIGAND = 1 << 0
ROLE_RECEPTOR = 1 << 1
ROLE_REFERENCE = 1 << 2
ROLE_BOTH = ROLE_LIGAND | ROLE_RECEPTOR

MOLECULE_SHARD_SIZES: dict[str, int] = {
    MoleculeType.SMALL_MOLECULE: 256,
    MoleculeType.PEPTIDE: 64,
    MoleculeType.PROTEIN: 4,
    MoleculeType.NUCLEOTIDE: 4,
    MoleculeType.POLYMER: 16,
}
MOLECULE_COLLECTIONS: dict[str, tuple[str, str]] = {
    MoleculeType.SMALL_MOLECULE: ("molecules:small_molecule", "molecules/small"),
    MoleculeType.PEPTIDE: ("molecules:peptide", "molecules/peptides"),
    MoleculeType.PROTEIN: ("molecules:protein", "molecules/proteins"),
    MoleculeType.NUCLEOTIDE: ("molecules:nucleotide", "molecules/nucleic"),
    MoleculeType.POLYMER: ("molecules:polymer", "molecules/polymers"),
}


DESCRIPTOR_COLUMNS = (
    ("mw", pa.float64()),
    ("logp", pa.float64()),
    ("hbd", pa.int32()),
    ("hba", pa.int32()),
    ("tpsa", pa.float64()),
    ("rotatable_bonds", pa.int32()),
    ("fragment_count", pa.int32()),
    ("ring_count", pa.int32()),
    ("aromatic_ring_count", pa.int32()),
    ("hetero_atom_count", pa.int32()),
    ("heavy_atom_count", pa.int32()),
    ("formal_charge", pa.int32()),
    ("fraction_csp3", pa.float64()),
)
_DESCRIPTOR_NAMES = tuple(name for name, _ in DESCRIPTOR_COLUMNS)

MOLECULE_SCHEMA = pa.schema([
    pa.field("id", pa.int64()),
    pa.field("name", pa.string()),
    pa.field("molecule_type", pa.string()),
    pa.field("usage_class", pa.string()),
    pa.field("role_mask", pa.uint8()),
    pa.field("format", pa.string()),
    pa.field("record", pa.binary()),
    pa.field("stored_payload_id", pa.int64()),
    pa.field("current_payload_id", pa.int64()),
    pa.field("properties_payload_id", pa.int64()),
    pa.field("import_batch_id", pa.int64()),
    pa.field("source_index", pa.int64()),
    pa.field("n_atoms", pa.int32()),
    pa.field("has_3d", pa.bool_()),
    pa.field("has_hs", pa.bool_()),
    pa.field("is_minimized", pa.bool_()),
    pa.field("conformer_count", pa.int32()),
    *(pa.field(n, t) for n, t in DESCRIPTOR_COLUMNS),
    pa.field("pains_matches_json", pa.string()),
    pa.field("pains_any", pa.bool_()),  # null: PAINS not computed
    pa.field("extra_data_json", pa.string()),
    pa.field("smiles", pa.string()),
    pa.field("inchikey", pa.string()),
    # The record's own properties as imported (SD tags, a table's extra columns): JSON, or null.
    # Container-only like `record`: read on demand (`StrataMoleculeStore.properties`).
    pa.field("properties_json", pa.string()),
])


def molecule_facets(rows) -> list:
    # Excluded is always False here: cuts live in ms_flow bitsets and the pager subtracts them.
    counts = Counter((row["role_mask"], row["usage_class"], False) for row in rows)
    return [[*facet, count] for facet, count in counts.items()]


def write_part(path, rows: list[dict], *, molecule_type: str, shard_size: int, scope: int | None = None) -> list[int]:
    """Molecule rows (MOLECULE_SCHEMA keys; a missing one is null) -> one container part at
    ``path``, ``shard_size`` rows a shard; the rows of each shard. A shard names its id range and
    facets when the ids ascend, so a read by ids, or a count, need not open it."""
    import json

    from ms_flow.core.data import container

    table = pa.Table.from_pylist(rows, schema=MOLECULE_SCHEMA)
    ids = [int(row["id"]) for row in rows]
    ordered = bool(ids) and ids[0] > 0 and all(a < b for a, b in zip(ids, ids[1:]))
    appender = container.Appender.create(path, MOLECULE_SCHEMA, app={"immutable": True, "molecule_type": molecule_type},
                                         durable=False)
    entries, sizes = [], []
    for start in range(0, table.num_rows, shard_size):
        chunk = table.slice(start, shard_size)
        meta = json.dumps({
            "first_id": ids[start], "last_id": ids[start + chunk.num_rows - 1],
            "facets": molecule_facets(rows[start:start + chunk.num_rows]),
        }) if ordered else ""
        entries.append(container.encode(MOLECULE_SCHEMA, chunk.to_batches(), dict(
            base_id=start, slot_count=chunk.num_rows, n_records=chunk.num_rows, scope=scope, meta=meta)))
        sizes.append(chunk.num_rows)
    appender.commit(entries)
    return sizes
