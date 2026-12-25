# Id sets and column groups (2026-12-04)

## Why

The Strata port left one library of 33.6M molecules described by several unrelated mechanisms:

| What | Where today | Format |
|---|---|---|
| Exclusions of molecules | `molecule_state` delta, columns `excluded` + `exclusion_reason` | one full state row per molecule |
| Set membership flag | `molecule_state.in_set` | one full state row per molecule |
| Set members | ms_flow `write_entity_set` | sorted uint64 ids, `.arrow` |
| Shard cuts | ms_flow `exclusions.exclude` | (scope, id) pairs, parquet/arrow |
| Role overrides | ms_flow `set_role_overrides` | (record_id, mask) pairs, loaded into a dict |
| Filter descriptors (13) | `molecule_state` columns | full state rows |
| QSAR descriptors (~200) | `descriptor_blocks` delta | one JSON string per molecule |

The costs we measured or found:
- Applying a filter cut of 25M out of 33.6M writes 25M full state rows (`filtering.apply_preview`). Undoing it writes another 25M.
- Every read of the state resolves "latest row per id" with an in-RAM map. This caused the 9–18 GB counts fixed earlier today.
- `compact_deltas` calls `read_latest()` on the whole collection, the same RAM bomb at idle.
- `amd_molecule_set_members` is built in Python, id by id.

Measured on t1 (33.6M): molecule ids are global and 99.8 % dense (1 … 33.70M). A dense bitset over that range takes 4.2 MB, whatever the number of members.

## Decisions (Mario, 2026-12-04)

- ms_flow owns the primitives and stays domain-free. The app gives them meaning.
- No per-value provenance:
  - A column group keeps the protocol it was computed with.
  - When a new protocol differs, the app compares the two and warns that other results may be recalculated or discarded. It never blocks.
- Jobs of the same type that touch the same files never run together. No multi-writer conflict handling.
- Excluding is not deleting:
  - Excluded rows stay in the files.
  - Deleted ids go to a tombstone set, and compaction purges them.

## Phases

### 1. `IdSet` in ms_flow — done
- [x] `ms_flow.core.data.idset.IdSet`: dense bitset over non-negative ids, all numpy:
  - Build: `from_ids`, `from_mask`.
  - Operations: `|`, `&`, `-`.
  - Counts: `len`, `count(lo, hi)`.
  - Queries: `contains(ids)` (vectorized), `ids(lo, hi)`, `any(lo, hi)`.
  - Storage: `write` / `read` as one zstd Arrow IPC file (`base`, `bits`). A sparse bitset compresses to almost nothing, so one format fits small and large sets.
  - `is_dense(ids)`: whether a bitset suits them.
- [x] Entity sets are stored as bitsets: `read_entity_set_bits`, and `write_entity_set` accepts an `IdSet`. Old sorted-id files are still read.
  - Ids too spread for a bitset (packed ids of several containers) are still written as sorted ids.
- [x] Exclusions (cuts):
  - Accept an `IdSet` per scope.
  - The active union is one `IdSet` per scope; `in_range` and `narrow` read from it.
  - Old (scope, id) files are still read.
  - `exclude(..., metadata=, refresh=False)`: the app's own metadata; skip recounting sharded datasets.
  - `ipc_sidecar` is gone: every new cut is one `.arrow` file.
- [x] Bench at 33.6M ids:

  | Step | Time |
  |---|---|
  | `exclude` a 25M cut | 0.29 s |
  | Read the active union | 0.03 s |
  | Count library − cut | 3 ms |
  | Write the kept set (8.6M) | 17 ms |
  | Read it back | 9 ms |

- [x] AMDockVS follows:
  - `MoleculeSetStore.create_from_sorted_ids` writes through `write_entity_set`; it no longer writes the file itself.
  - `molecule_scan.sidecar_batches` reads bitset set files.

### 2. AMDockVS exclusions, sets and counts on bitsets — done
`project/molecule_marks.py` holds it. `excluded`, `exclusion_reason` and `in_set` are no longer
stored (not in the container or state schemas): `_molecule_batches` derives them from the active
cuts and the sets. Old projects are not read (compat dropped, Mario 2026-12-04).
- [x] An exclusion is an ms_flow cut on scope 0 (global molecule ids), reason in its metadata.
  - Every writer goes through it: `StrataMoleculeStore._update` (sinks, chemistry/prep failures)
    and `_write_typed_batch` route `excluded` patches to cuts, one per reason; filter Apply,
    QSAR cut and `set_excluded_state` call `molecule_marks` directly.
  - A molecule shows the reason of its newest cut. `exclusions.restore` rewrites only the cuts
    holding the ids, drops emptied ones, and keeps each rewritten cut's place (`order`).
  - Undo of a reason = `include` of the ids showing it. `undo_molecule_cut_job` stays only so
    the views refresh when it finishes (one chunk; the work is done while planning it).
  - Failure reasons are coarse (one cut per step / engine), not one per error message.
- [x] Manual exclude/include (`set_excluded_state`) is one cut / one restore per action.
- [x] Sets: `in_set` = union of the `set:*` entity-set bitsets; the `in_set` sync is gone.
- [x] Counts:
  - [x] The page index (`MoleculePageIndex`) counts `excluded` per shard with `IdSet.counts`
    over the shard id ranges (vectorized); only shards with other changes are read.
  - [x] `molecules.count(scope)` and `stream_ids` (`molecules/scope_ids.py`): marks, sets, ids and
    relation subqueries are IdSets; role and usage come per shard from the page index (a dense
    shard whose rows all pass is a range, not read); other column filters stream only those
    columns, from the shards the IdSets touch. A JSON-path filter falls back to SQL.
    Relation subqueries (activities, boxes, preps) still read their one column through DuckDB.
  - [x] The filter preview / QSAR scan (`query_molecule_batches`) skips shards the scope's
    IdSets leave out and drops their rows before DuckDB.
- [x] Reads skip a shard a cut hides whole (`Marks.hides`, dense id ranges only).
- ms_flow `catalog._counts` reads a file's groups only when a cut names one of its scopes.

### 3. Column-group tables in ms_flow — done
`ms_flow.core.data.groups.GroupedTable(project_db, name, {group: schema}, span=65536)`, tests in `tests/test_groups.py`.
- [x] A keyed table made of declared column groups. Each write is one run of a group: an Arrow IPC file with the key and only the columns written, sorted by id, registered as an `ms_artifacts` row (`grouped_table`, `<name>:<group>`). A run that skips a column keeps its old values.
- [x] Shards are fixed id spans (shard k = ids `[k*span, (k+1)*span)`), one record batch per shard in every run, so all groups are aligned by construction and there is nothing to realign.
- [x] `batches(columns, ids=)` yields one table per shard: per column, the runs naming it are concatenated and the newest wins per id (stable argsort, not a heap merge). Groups are aligned by `searchsorted` over the live ids. Only the groups of the requested columns are opened. Missing values are nulls.
- [x] One presence `IdSet` sidecar per run; `presence(group)` is their union (cached by path). Deleted ids are tombstone `IdSet` artifacts that reads subtract; writing a tombstoned id is an error.
- [x] `repack()` folds each group into one run, a shard at a time, without the deleted ids, and drops the tombstones once every group is repacked. Old files go on commit. Regrouping is deferred.
- [x] `set_protocol(group, dict)` returns `compare(old, new)` (`{key: (old, new)}`); `protocol(group)` reads it back.
- 1M ids, 2 groups, 7 runs: write 0.7 s, read both groups 0.13 s, one group 0.05 s, repack 0.23 s.

### 4. AMDockVS state and descriptors on groups — done
- [x] `molecule_state` is a `GroupedTable` (`STATE_GROUPS`: core, descriptors, pains, extras). A patch rewrites only the groups it touches; `__has_<group>` flags say where a group's values replace the library's. Deletions are its tombstones; idle upkeep repacks a group past 8 runs.
- [x] The RDKit 2D block is the `descriptors:rdkit2d` group, one float64 column per descriptor plus `rdkit` (the version). No JSON payload per molecule. Not a declared relation: `clear_derived` nulls `rdkit` and `delete_molecules` tombstones the rows. A descriptor a newer RDKit adds reads as null in older rows.
- [x] Protocol warnings: a write with another RDKit version than the group's protocol logs a warning with `extra={"notify": ...}`; `JobFeedbackController` forwards such records (any thread) to the bell.

### 5. DuckDB for relations only
- [x] Joins (docking × molecules, QSAR) receive projected streams pre-filtered by bitsets. UI counts and scopes never go through DuckDB.
  - Relation subqueries of a scope (activities, boxes, preparations, docked ligands, nested docking-run
    subqueries) are read by `scope_ids.relation_values`: the child store's named columns, filtered in Arrow
    with SQL semantics; a control table (docking runs) is one compiled SQLite query. Only raw SQL (the
    Top-N GROUP BY) still falls back to DuckDB.
  - A query that only JOINs `amd_molecules` loads just the molecules the other tables' `*molecule_id`
    columns reference (`strata_query._joined_molecule_ids`), not the whole library.

## Not doing (now)
- Roaring/compressed in-memory bitsets. Ids are dense; revisit if `max_id / members` grows past ~100.
- Automatic regrouping of column groups by usage.
- Tracking which structure each value was computed from.
