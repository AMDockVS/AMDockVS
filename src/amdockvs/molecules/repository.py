"""Queries behind the Molecules tool: aggregates over the molecules table, in Arrow."""
from __future__ import annotations

from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
from ms_flow.query import filters_expr
from ms_flow.table import coalesce, col, lookup

from amdockvs.core.constants import (
    TABLE_BINDING_SITES,
    TABLE_CODES,
    TABLE_IMPORT_BATCHES,
    TABLE_MOLECULES,
    TABLE_RECEPTOR_PREPS,
)
from amdockvs.models.docking import defined_box_filters
from amdockvs.project.strata_query import arrow_table, plan_columns, plan_frame
from amdockvs.project.summaries import (
    LigandTableStatsSummary,
    NumericRangeSummary,
    ReceptorTableStatsSummary,
    SourceFileCountSummary,
    ValueCountSummary,
)

_COLUMNS = {"id", "excluded", "has_3d", "n_atoms", "import_batch_id", "source_index"}


def _molecules(project_db, role_column: str) -> pa.Table:
    return plan_frame(project_db, TABLE_MOLECULES, col(role_column) == True, need=_COLUMNS)[0]  # noqa: E712


def _ids(project_db, table: str, column: str, where) -> pa.Array:
    rows = arrow_table(project_db, table, {column, *where.columns})
    return rows.filter(where.mask(rows))[column] if rows.num_rows else pa.array([], pa.int64())


def _receptor_status(project_db, molecules: pa.Table) -> pa.Array:
    boxed = _ids(project_db, TABLE_BINDING_SITES, "molecule_id", filters_expr(defined_box_filters()))
    prepared = _ids(project_db, TABLE_RECEPTOR_PREPS, "receptor_molecule_id", col("rigid_payload_id").is_valid())
    ids = molecules["id"]
    return pc.case_when(
        pc.make_struct(pc.is_in(ids, value_set=pc.cast(boxed, ids.type)),
                       pc.is_in(ids, value_set=pc.cast(prepared, ids.type)),
                       pc.fill_null(molecules["has_3d"], False)),
        "grid_ready", "prepared", "imported", "unknown")


def _ligand_status(_project_db, molecules: pa.Table) -> pa.Array:
    return pc.if_else(pc.fill_null(molecules["excluded"], False), "excluded", "active")


def _value_counts(values: pa.Array, counts: pa.Array | None = None) -> list[ValueCountSummary]:
    table = pa.table({"value": values, "count": counts if counts is not None else pa.repeat(1, len(values))})
    grouped = table.group_by("value").aggregate([("count", "sum")]).sort_by(
        [("count_sum", "descending"), ("value", "ascending")])
    return [ValueCountSummary(value=str(v or ""), count=int(c or 0))
            for v, c in zip(grouped["value"].to_pylist(), grouped["count_sum"].to_pylist())]


def _per_batch(project_db, molecules: pa.Table) -> pa.Table:
    """Per import batch: how many molecules, their source index range, the file and its format."""
    grouped = molecules.group_by("import_batch_id").aggregate(
        [("id", "count"), ("source_index", "min"), ("source_index", "max")])
    batch = lambda name: lookup(col("import_batch_id"), TABLE_IMPORT_BATCHES, "id", name)  # noqa: E731
    return plan_columns(project_db, grouped, {
        "source_value": batch("source"),
        "format": coalesce(lookup(batch("format"), TABLE_CODES, "id", "name"), ""),
    })


def _table_stats(project_db, role_column: str, status):
    molecules = _molecules(project_db, role_column)
    total = molecules.num_rows
    if not total:
        return 0, [], [], [], NumericRangeSummary(min=0, avg=0.0, max=0)
    atoms = pc.min_max(molecules["n_atoms"])
    batches = _per_batch(project_db, molecules)
    files = batches.take(pc.sort_indices(batches, sort_keys=[("id_count", "descending"), ("source_value", "ascending")]))
    by_file = [
        SourceFileCountSummary(
            source_file=Path(str(row["source_value"] or "")).expanduser().resolve(),
            count=int(row["id_count"] or 0),
            min_source_index=int(row["source_index_min"] or 0),
            max_source_index=int(row["source_index_max"] or 0),
        )
        for row in files.to_pylist()
    ]
    return (total, _value_counts(status(project_db, molecules)),
            _value_counts(batches["format"], batches["id_count"]), by_file,
            NumericRangeSummary(min=int(atoms["min"].as_py() or 0), avg=float(pc.mean(molecules["n_atoms"]).as_py() or 0.0),
                                max=int(atoms["max"].as_py() or 0)))


def ligand_table_stats(project_db) -> LigandTableStatsSummary:
    total, by_status, by_format, by_file, atoms = _table_stats(project_db, "is_ligand", _ligand_status)
    return LigandTableStatsSummary(total_ligands=total, by_status=by_status, by_input_format=by_format,
                                   by_source_file=by_file, atoms=atoms)


def receptor_table_stats(project_db) -> ReceptorTableStatsSummary:
    total, by_status, by_format, by_file, atoms = _table_stats(project_db, "is_receptor", _receptor_status)
    return ReceptorTableStatsSummary(total_receptors=total, by_status=by_status, by_input_format=by_format,
                                     by_source_file=by_file, atoms=atoms)


__all__ = ["ligand_table_stats", "receptor_table_stats"]
