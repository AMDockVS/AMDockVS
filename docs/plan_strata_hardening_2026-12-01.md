# Strata hardening: P0 integrity, P1 reads, P2 writes, P3 relations

Working file shared across sessions. Update the checkboxes and the **Log** at the end of
every session. Branch `feat/strata-v2` in both `ms_flow` and `AMDockVS`.

Decision (Mario, 2026-11-30): Strata is the **only** data model. SQLite is the catalog and
holds small control tables only (runs, sets, import batches, codes, QSAR model headers).
No SQLite domain tables. `ms_flow` stays domain-free: nothing chemical in it.

## How to work

- Env: `MSDD_312` (`/home/mario/programs/miniconda3/envs/MSDD_312`), editable installs of
  the MolSuite repos, so each repo's checked-out branch is what runs.
- Tests: fake `HOME`; parallel. Run the tests of the area you touch, the full suites only at
  the end of a phase.
  - ms_flow: `pytest -n 8 --dist loadgroup -m "not lab"`
  - AMDockVS: `QT_QPA_PLATFORM=offscreen pytest -n 8` (needs the env `bin` on `PATH`)
  - PyCharm Run configurations `suite -n 8` exist in both `.idea/runConfigurations/`
    (they show up after the project reloads).
- Every real docking in tests runs at exhaustiveness 1.
- Commits: English, no Claude attribution. Push the branch; no PR until Mario asks.

## Baseline (2026-12-01, before P0)

- ms_flow: 561 passed, 2 skipped (5:33, `-n 8 --dist loadgroup`).
- AMDockVS: 1627 passed, 23 skipped, 1 failed (2:57, `-n 8`). The failure is
  `test_manifest_uses_distribution_version`: stale editable-install metadata, fixed by
  reinstalling the editable package (`pip install -e . --no-deps`), not by code.

## Milestones

| Phase | Milestone | Done when |
|---|---|---|
| P0 | M0.1 Atomic multi-collection writes | a failure halfway through any cascade leaves the project unchanged (test) |
| P0 | M0.2 Logical IDs in stored references | no stored reference holds a physical `pack_entity_id`; a repack keeps overrides and sets valid (test) |
| P0 | M0.3 Explicit payload pointer columns | no code checks `codec = -1` / `codec >= 0` to tell Strata payloads apart |
| P1 | M1.1 Vectorized latest-wins | `read_latest` has no per-row Python loop |
| P1 | M1.2 Zone maps + pruning | a key lookup reads one shard, not the collection |
| P1 | M1.3 Incremental cache | a second query after no commit reads no file |
| P1 | M1.4 Narrow query loading | `StrataQueryBuilder` loads only the referenced columns and prunes by filter |
| P1 | Targets | 1M rows warm: `get` < 5 ms, filtered page < 50 ms (bench in `test/benchmarks/bench_strata_v2.py`) |
| P2 | M2.1 Append to the open container | N small upserts create 1 container, not N |
| P2 | M2.2 Tiered compaction on idle | container count stays bounded under a write loop; crash tests pass |
| P3 | M3 Declared relations | `deletion.py` cascades come from declarations; orphan check reports none |

## P0 · Integrity

### M0.1 Atomic multi-collection writes

`ProjectStore.publish()` is reentrant (`BEGIN IMMEDIATE`, rollback unlinks the files it
created). Every store call opens its own `publish()`, so a cascade of N calls is N
transactions today.

- [x] Wrap each multi-collection operation of `src/amdockvs/project/deletion.py` in one
      `with project_db.publish():` (`@transactional` from `project/transactions.py`) — `delete_results_by_ids`, `delete_binding_sites`,
      `clear_derived`, `clear_ligand_preparations`, `delete_molecules`, `delete_complexes`,
      `delete_docking_results`. Do the reads (the `list()` scans) **before** the block, so the
      writer lock is held only for the writes.
- [x] `release()` (payload release + cache file unlink) runs **after** the commit
      (`ProjectStore.after_commit` in ms_flow; jobs are dropped on rollback): deleting
      files of a transaction that may still roll back loses data.
- [x] Check that reads inside a publication see the writes of the same transaction where a
      later step depends on them (`DeltaCollection._next_seq` uses `db.engine.begin()`; two
      upserts of the same collection in one publish must get distinct `__seq`).
- [x] Other multi-store writers outside `deletion.py` (found: `ingest_hits`, `promote_records`,
      `MoleculesAPI.edit`, `select_fragment`, `MoleculeSetStore.create`): grep for functions that call two or more
      store mutations (`screening/campaign.py`, `docking/rerun.py`, `qsar/*`, `diversity/api.py`)
      and wrap them the same way.
- [x] ms_flow overlays: entity-set rewrite/delete and override compaction retire old files after
      the commit (a rollback used to leave an ACTIVE row pointing to a deleted file).
- [x] Test: inject a failure into the last store call of `delete_molecules`; every collection
      and the payload table must equal the state before the call; no new files left behind.

### M0.2 Logical IDs in stored references

Molecules have a logical sequential `id` (stable, from `ms_strata_ranges`) and a physical
`entity_id = pack_entity_id(container, shard, row)` that changes on repack/compaction (P2).

Findings (2026-12-01):
- `receptor_entity_id`, `ligand_entity_id`, `molecule_entity_id` columns are mostly fed with
  logical molecule ids (`r["receptor_molecule_id"]` aliases). The `_entity_id` names are
  misleading. Confirm the values are always logical, then rename or document.
- Role overrides (`ms_flow.core.data.overlays.set_role_overrides`) are keyed by **physical**
  `entity_id`. `StrataMoleculeStore.set_roles` resolves logical → physical with a full scan.
  The O(1) container pruning relies on the physical id.
- Molecule sets (`MoleculeSetStore`, `write_entity_set`) store whatever ids the caller gives;
  `deletion.py` removes logical ids from them.
- `StrataMoleculeStore.append` returns physical ids; `append_records` returns logical ones.
- `molecule_pages.py` and `molecules/shard_browser.py` accept physical ids as row identifiers
  (pages/browser are read paths; fine as transient handles, not as stored keys).

Tasks:
- [x] Role overrides keyed by logical id: the sidecar column is `record_id` (old sidecars with
      `entity_id` still read). `set_role_overrides(..., containers={record_id: cid})` ORs the
      container mask; the caller knows the container. P2 compaction must OR the masks of merged
      containers into the new one.
- [x] Sets store logical ids only; `create`/`replace`/`add`/`remove` convert physical ids
      (`StrataMoleculeStore.logical_ids`).
- [x] `append` returns logical ids (only tests used it).
- [ ] (optional, cosmetic) Decide the `*_entity_id` column names. Checked 2026-12-01: every
      writer feeds logical molecule ids; 70 uses in 16 files. Rename: rename to `*_molecule_id` while the schema is still
      dev, dropping the dual-name aliasing in `strata_store.py`, `strata_query.py`,
      `docking/results/tables.py`, `screening/campaign.py`, `docking/rerun.py`,
      `molecules/library_stats.py`.
- [x] Test (`test_roles_and_sets_survive_moved_physical_ids`; shifts every physical id the reader
      computes, as a repack would): set overrides and a set, repack/rewrite the molecule container, overrides and set
      members still resolve to the same molecules.

### M0.3 Explicit payload pointer columns (ms_flow)

Strata payloads reuse `ms_payloads` columns: `volume_id` = container id, `offset` = shard,
`length` = row, `codec = -1`, `crc32 = 1`. 22 sites tell the two kinds apart with
`codec >= 0` / `== _STRATA_CODEC`.

- [x] Decided (Mario, 2026-12-01): ms_flow is app-agnostic and keeps its three modes (plain
      SQLite, SQLite + volumes, Strata); "Strata only" applies to AMDockVS, not to ms_flow. So
      the volume path stays. Built: nullable `container_id`, `shard`, `row` in `ms_payloads`
      (same table: `release()`/`_unreferenced()` and app FKs keep one id space). A volume row
      sets `volume_id`/`offset`/`length`/`codec`/`crc32`; a Strata row sets only
      `container_id`/`shard`/`row` (the volume fields are NULL). Kind test = `container_id IS
      NOT NULL` / `volume_id IS NOT NULL`; `_STRATA_CODEC` and `_DIRECT_CRC` are gone.
- [x] `payloads.py` and `strata_payloads.py` updated; no migration (dev schema). The legacy v1
      Strata payload containers (`base_id` bisect, `crc32 == 0`) were dropped with their test:
      nothing writes them and the new columns cannot express them.
- [x] (already correct: encode before the lock, append under it) Fix the `strata_payloads.put()` docstring (it says the append runs outside the SQLite
      lock; it runs after `_lock_writes`). The module docstring said the same; fixed too.
- [x] Tests: `test_strata_payloads` asserts the explicit columns (volume row + Strata rows in one
      project); payload, compaction and Strata tests green (90).

### P0 · Retries

- [x] Confirm that a retried chunk cannot duplicate rows (both sinks' `write_batch` →
      `publish_results`; handlers without `write_batch` rely on domain idempotency): `publish_results` checks receipts and
      writes in the same transaction; check every sink that writes Strata goes through it
      (`strata_sinks.py`).

## P1 · Reads

- [x] M1.1 `DeltaCollection.read_latest`: latest-wins with `np.lexsort` over (key, `__seq`) +
      last-of-group mask, tombstones dropped vectorized, filters applied with Arrow compute.
      Measured on 1M rows: Python loop 0.46 s → lexsort 0.037 s.
      Built as: sort by `__seq` descending, `group_by(key).first(row)` (any key type, nulls
      included), take in stored order. AMDockVS `StrataMoleculeStore._state_map` had its own
      per-row loop: now `molecule_state.read_latest(tombstones=True)` in Arrow.
- [x] M1.2 Zone maps: the container index already has `stat_min`/`stat_max` (unused).
      Generalize to per-column min/max for columns the collection declares
      (`collection_schema`); the writer fills them per shard; readers skip shards whose range
      misses the filter. Key columns of DeltaCollections are always declared.
      Built (narrower): `stat_min`/`stat_max` = range of the **first key column** when it is a
      number (widened one ulp); a filter on it (scalar or set, bisect) skips shards. Per-column
      zones for other columns not built: every point read filters on the first key column.
- [x] M1.3 Cache: per-collection Arrow table cache keyed by a catalog commit counter
      (bumped in the same transaction as each publish). Invalidate per collection, not global.
      Built without a counter: the signature is the version's catalog rows `(id, path, n_rows,
      n_retired, created_at)`; a grown container is read from where the cache stopped, a new one
      whole, anything else reloads. LRU, `MSFLOW_DELTA_CACHE_MB` (512). Never read or filled
      inside a publication. Reads stop at the catalog's `n_rows` (an unpublished tail is unseen).
- [x] M1.4 `strata_query.py`: `open_strata_duckdb` loads only the columns a query references
      and pushes simple filters into the Strata read; reuse the cache instead of a new DuckDB
      materialization per page. Keep the `StrataQueryBuilder` signatures (30 call sites).
      Built: DeltaCollection tables come from the cache (DuckDB registers them zero-copy and
      pushes filters itself); `amd_molecules`, the one table read from disk per query, loads only
      the columns the SQL names (all on a `*`).
- [x] `DockingResultStore.get(id)` and similar point reads go through the pruned path
      (they call `read_latest(filters={"id": ...})`: warm = cache, cold = zone-pruned).
- [x] Bench before/after at 200k and 1M; record the numbers in the Log
      (`python test/benchmarks/bench_strata_v2.py delta 200000 1000000`).

## P2 · Writes

- [x] M2.1 `ContainerWriter.commit_parts` appends shards to the open container of the
      collection version (same pattern as `strata_payloads._open_container`); rotate at a size
      or shard limit; share the code with `strata_payloads`.
      Built as: opt-in `ContainerWriter(append_in_publication=True)` (DeltaCollection passes it):
      inside a publication `_open` reuses the last READY container; rotation is the existing
      `MAX_SHARDS`/`MAX_BYTES`. Not shared with `strata_payloads` (its appender is per-record,
      not per-part); left as is.
- [x] Recovery: `discard_unpublished` cuts index rows the catalog never published in an
      appended container (not just whole unpublished files). Crash test: kill between data sync
      and catalog commit.
      Built as: `_Publication.on_rollback` hooks (run newest first, before `rollback`, under the
      write lock) cut what a rolled-back publication appended; an open in this mode cuts the
      index back to the catalog's `n_rows` (a killed one). Readers never pass `n_rows` anyway.
- [x] M2.2 Tiered compaction: merge small containers of a version when idle (size tiers);
      DeltaCollections also drop superseded rows and tombstones. Needs M0.2 first (physical ids
      move).
      Built as: `compact_deltas(db)` (`ms_flow.strata`): a delta whose shards exceed
      2·ceil(live/rows_per_shard)+8, or whose dead rows exceed max(live, 256), is rewritten to a
      new version (`DeltaCollection.compact`). Size tiers for non-delta collections not built:
      appends already keep their containers few; `catalog.merge` stays the explicit button.
- [x] AMDockVS: trigger compaction from the existing idle hook (`compact_if_idle`): returns
      `deltas` (names compacted).
- [x] Test: 1000 single-row upserts → bounded container count; reads equal before/after.
      (`ms_flow/tests/test_delta_append.py`: 300 upserts → 1 container, rollback and kill
      tails, idle compaction; AMDockVS `test_project_storage.py` idle compaction.)

## P3 · Relations

- [x] Catalog table of declared relations (child collection, column → parent collection,
      `on_delete` cascade/restrict/set-null); domain-free in ms_flow.
      Built as: `ms_relations` (catalog table, key child+column+parent) and
      `declare_relations(db, [Relation(...)])` (idempotent, writes only new tuples). A parent is
      just a name: a delta collection or something the app deletes itself (AMDockVS
      `"molecules"`, the molecule_state tombstones).
- [x] Generic cascade in one publication; orphan check.
      Built as: `cascade_delete(db, parent, deleted_rows, only=None)` walks the relations
      transitively in one publication (`Restricted` rolls everything back) and returns the
      removed rows per child; `orphans(db, parents)` lists child values no live parent holds.
      `open_delta(db, name)` reopens a delta from its catalog row (also used by `compact_deltas`).
- [x] AMDockVS declares its relations in the stores; `deletion.py` shrinks to calls.
      Built as: `strata_store.RELATIONS` (declared in `configure_strata_storage`),
      `DERIVED_COLLECTIONS` (`clear_derived` = `only=`) and `PAYLOAD_COLUMNS` (what removed rows
      release). Kept outside the relations, as before: docking results by binding site or
      complex, `complexes.activity_id`, molecule sets (control table), P2Rank folders.
      Eight unused `delete_for_*` store methods removed. The orphan check is not wired into the
      UI storage check (test only: `test_deletion.py`).

## Open questions

- Control tables still in SQLite (`DockingRun`, `ImportBatch`, `QSARModel`, `MoleculeSet`,
  `ClusteringRun`, `CodeRecord`): accepted as catalog/control, or moved to Strata too?

## Log

- 2026-12-01: file created; P0 findings recorded above.
- 2026-12-01: M0.1 done; M0.2 done except the optional column rename; retries checked; M0.3
  waits on Mario's decision (explicit columns vs. dropping the volume payload path in ms_flow:
  ~25 SQL sites in `payloads.py` + `strata_payloads.py`). Suites after the changes: ms_flow
  562 passed / 2 skipped (5:39); AMDockVS 1629 passed / 23 skipped / 1 env failure (2:58).
  Not committed yet.
- 2026-12-01: M0.3 direction fixed: keep all three ms_flow modes, give Strata payloads explicit pointers.
- 2026-12-01: M0.3 done in ms_flow (`project_models.py`, `payloads.py`, `strata_payloads.py`,
  `tests/test_strata_payloads.py`; AMDockVS `test/test_storage_panel.py` checks the columns
  instead of `codec = -1`). Suites: ms_flow 560 passed / 32 skipped / 1 Ray flake under -n 8
  (`test_runner.py` alone 10/10); AMDockVS 1629 passed / 23 skipped / 1 env failure (stale
  dist version in `test_manifest_uses_distribution_version`). Not committed yet. P0 complete;
  next P1 (M1.1 vectorized latest-wins).
- 2026-12-01: M0.3 committed (ms_flow 9d56419, AMDockVS 2d6a459).
- 2026-12-01: P1 done. Bench `bench_delta_reads` (docking-result-like rows, 10k-row commits,
  1 % updated again; ms, best of 5):

  | rows | read | before | after |
  |---|---|---|---|
  | 200k | full, cold | 182 | 62 |
  | 200k | full, warm | 162 | 0.5 |
  | 200k | `get(id)`, warm | 161 | 0.7 |
  | 200k | filtered page, warm | 160 | 1.9 |
  | 200k | `get(id)`, cold | 157 | 4.2 |
  | 1M | full, cold | 937 | 310 |
  | 1M | full, warm | 865 | 0.7 |
  | 1M | `get(id)`, warm | 878 | 1.2 |
  | 1M | filtered page, warm | 876 | 8.4 |
  | 1M | `get(id)`, cold (101 containers) | 860 | 44 |

  Targets met (get < 5 ms, page < 50 ms warm). Cold get is bound by one index per container:
  P2's fewer containers lower it.
  Suites: ms_flow 562 passed / 2 skipped; AMDockVS 1630 passed / 23 skipped / 1 failed
  (`test_manifest_uses_distribution_version`, stale installed version metadata only).
- 2026-12-01: P2 done. `ensure_collection` now lets a series a layout registered as a plain
  `dataset` (empty policy) take its typed owner's domain and policy: AMDockVS's deltas were all
  `dataset`, so `compact_deltas` saw none. Warm full reads skip the tombstone filter when no key
  is deleted (it copied the whole table: 1M warm full 15 ms → 0.6 ms). Bench, 1M rows (P1 → P2):
  cold `get(id)` 44 → 3.4 ms (101 containers → 1), cold full 310 → 237 ms, warm unchanged.
  Suites: ms_flow 566 passed / 2 skipped; AMDockVS 1631 passed / 23 skipped / 1 env failure.
- 2026-12-01: P3 done. ms_flow: `ms_relations` + `relations.py` (`declare_relations`,
  `cascade_delete`, `orphans`), `open_delta`; test `tests/test_relations.py`. AMDockVS:
  `RELATIONS`/`DERIVED_COLLECTIONS`/`PAYLOAD_COLUMNS` in `strata_store.py`, `deletion.py` on
  `cascade_delete` (410 → 353 lines), unused `delete_for_*` removed; the catalog now has 16
  tables (`ms_relations`). Suites: ms_flow 567 passed / 2 skipped; AMDockVS 1631 passed /
  23 skipped / 1 env failure (`test_manifest_uses_distribution_version`).
