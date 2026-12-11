# Plan: ms_flow table protocol, Filter as first consumer (2026-12-09)

Branches: AMDockVS `feat/filter-table-protocol` (from refactor/one-granular-mode + origin/main),
ms_flow `feat/table-protocol` (from feat/workspace-request). Background: docs/revision_strata_2026-12-08.md.

## Today (Filter)

- `molecules/filtering.py`: rules and scope → SQL strings (`StrataScope`); projection found by regex over the
  SQL (`strata_query._molecule_columns`); per batch, DuckDB runs
  `SELECT id, verdict, availability... FROM amd_molecules WHERE scope` over the registered batch.
- Batches come from `StrataMoleculeStore._molecule_batches` (private): library containers + state overlay
  (GroupedTable / on-disk sorted overlay) + role overrides + marks + legacy entity ids + set members, with shard
  pruning by `first_id/last_id` and bitsets (`scope_ids.narrowing`).
- Verdict = 1 pass / 0 fail / -1 unknown: per rule `CASE WHEN known THEN pass END`, ANDed (false AND null = false).

## Target API (ms_flow, domain-free)

```python
from ms_flow.table import col, lit, scan

where = (col("mw") <= 500) & col("logp").is_valid()        # Expr tree
where.columns          # {"mw", "logp"}  -> projection, no SQL regex
where.to_arrow()       # pc.Expression   -> IPC backends (Kleene logic)
where.to_sql()         # (sql, params)   -> sqlite backends
verdict = all_of(rule.when(known) for ...)  # if_else(known, pass, null), and_kleene

for batch in scan(source, columns, where=None, ids: IdSet | None = None, batch_rows=...):
    ...  # RecordBatch, pruned by part id bounds / zone maps / ids before reading
```

`source` = a layered view, declared by the app: base parts (catalog files with id bounds) + keyed overlays
(GroupedTable) + flag columns from IdSets (marks, roles, set membership). ms_flow composes it; the app only
declares names and schemas.

## Phases

1. **ms_flow `table.py`**: Expr (col, lit, comparisons, &, |, ~, is_null/is_valid, isin, coalesce, if_else,
   `.columns`, `.to_arrow()`, `.to_sql()`) + `scan()` over a minimal Source protocol (`parts()` with id
   bounds, `read(part, columns)`). Tests: Expr ↔ Arrow ↔ SQLite give the same rows, incl. nulls.
2. **Filter evaluation without DuckDB**: rules/scope → Expr; `query_molecule_batches` evaluates with
   `batch.filter(expr)` / `pc` on each batch; `_molecule_columns` regex and `StrataScope` leave Filter.
   Gate: same counts as today on t3 + 1M library preview time and RSS not worse.
3. **One container per data kind** (Mario 2026-12-09, replaces "molecule view as one layered source"): each kind
   (prep per family, structures, representations, fingerprints per type, descriptors) keeps its own ms_flow
   GroupedTable, never merged, so it is handled on its own (forcing prep drops only prep data). Bulk bytes are IPC
   columns, not ms_payloads rows; workers read them by place (container, shard, row). Steps: 1 ms_flow
   `places`/`read_places`; 2 ligand prep (`ligand_preps` → `preparation/ligands`, PDBQT inside); 3 structures;
   4 representations, fingerprints, descriptors; 5 no ms_payloads in Strata mode + schema bump refusing old projects.
4. **Indexes + order**: declared per column — value → IdSet for low-cardinality (reason, role, set), zone maps /
   sorted permutation for numeric; `top(order, n)`. Then the other `strata_query` consumers migrate one by one
   (docking results tables, results repository, qsar, diversity…); end = delete strata_query.py + duckdb dep.
5. **SQLite backend** of the same protocol (`to_sql`) so `CollectionStore` modes share it.

## Decisions (Mario 2026-12-09)

- API approved.
- PAINS: two pieces — a bitset flag for "has PAINS" (plus "PAINS known"), fast as marks, and an annotation
  column with the matches. The predicate never parses JSON.
- Expr travels to jobs pickled (plain data), no Substrait.

## Engine choice, measured (1M rows, 5 numeric predicates, 1 thread)

| batch rows | Arrow eager `pc` | Polars | Arrow `pc.Expression`/Acero | DuckDB register+SQL |
|---|---|---|---|---|
| 8 192 | **24 ms** | 54 ms | 100 ms | 286 ms |
| 65 536 | **11 ms** | 15 ms | 48 ms | 95 ms |
| 1 000 000 | **15 ms** | 17 ms | 57 ms | 21 ms |

Top-1000 of 1M: Arrow `select_k_unstable` 18 ms, Polars 45 ms. DuckDB only pays off on whole tables
(joins, group-by, spilling sort), which the scan does not need. Script: /tmp/tpbench/b.py.

## Progress

- Phase 1 core: ms_flow `src/ms_flow/table.py` (Expr + scan) + `tests/test_table_expr.py` (17 pass, Arrow and
  SQLite agree row by row incl. nulls). Uncommitted on ms_flow feat/table-protocol.
- Phases 2/2b: Filter evaluates in Arrow, PAINS flag, grouped-table appends (AMDockVS 2e3d726..206a954).
- Phase 3 step 1: ms_flow `GroupedTable.places` + `read_places`, reads skip entries out of id range (f2bd5a9).
- Phase 3 step 2: `LigandPrepStore` = GroupedTable per family (`ad4` status group + `ad4_pdbqt` bytes group);
  no ms_payloads row per PDBQT; docking inputs read bytes locally or by place on workers.
- Phase 3 step 3: `StructureStore` = GroupedTable `molecule_structures` (`current` / `stored` slots, bytes +
  kind); molecule rows keep only `has_stored` / `has_current`. `stored_payload_id` / `current_payload_id` /
  `structure_payload_id` / the result's `ligand_payload_id` are gone; viewer refs are `("molecule", id,
  original, version)`; cofactor / Zn caches key by the content-named `structure_file`. Imported models still
  hold their bytes as payloads (step 5 makes them files). UI tests that poll with `QTest.qWait` starve worker
  threads (it keeps the GIL): poll with `time.sleep`.
- Phase 3 step 4: representations = GroupedTable `representations` (a string group per repr type; the protein
  sequence is the value, no longer a payload); fingerprints = one GroupedTable per kind
  `fingerprints.<type>.<nbits>.<radius>` (found through the catalog), bits as a column; descriptors were already
  a GroupedTable. Both left the declared relations: `deletion` clears them on a structure change and deletes
  them with the molecule. Payload series `sequences` / `fingerprints` / `descriptors` are gone.
- Phase 3 step 5a: QSAR models are files of the project (`models/<identity>.joblib`, `ProjectFile` written by
  the sink); `model_payload_id` is gone.
- Phase 3 step 5b: molecule models = delta `molecule_models` (metadata: source, build, `slot`, `kind`; the delta
  caches its live rows whole, so no bytes there) + GroupedTable `model_bytes` keyed by model id (`structure`,
  `data` = the ESMFold metrics/PAE JSON). A model that is the molecule's structure holds no bytes: `slot`
  "stored" (imports, a first prediction; never rewritten) or "current" (a Build, replaced by the next Build).
  Viewer ref `("model", id)`; `deletion` drops the bytes of cascaded model rows. Payload series `aux` is gone.
- Phase 3 step 5c: ms_payloads is gone in Strata mode. `BlobStore` = one GroupedTable per series
  (`blobs.prepared` / `poses` / `references` / `properties` / `default`, `data` + `kind`) with one shared id
  counter, so every `*_payload_id` column keeps its meaning. A blob lives while a row holds it
  (`referenced_strata_payload_ids`); `release` / `collect` delete the rest, idle upkeep only. Places for
  remote hosts are `(path, shard, row, "data")`. The storage panel counts Strata files and unreferenced blobs.
- Layout mark: `ms_project_meta['amdockvs.layout']` (`storage.LAYOUT`). A project with no data takes it on open;
  one with containers and no (or another) mark is refused with "re-import" — no migrations.

## What DuckDB really does today (suite capture, 2026-12-09)

Full suite with every DuckDB `execute` logged: 1959 executions, 154 distinct SQL; 1152 are `CREATE VIEW` that
only rename JSON columns. Each query first loads the whole referenced collections (`read_latest`). Kinds:

| kind | where | Arrow / ms_flow way | measured (1M mol, 2M results) |
|---|---|---|---|
| semi-join `id IN (SELECT…)`, `EXISTS` | docking jobs, scope_ids, table_reads, results repo | `ids(where)` → IdSet ops | bitsets 0.1 ms vs DuckDB 33 ms |
| lookup join (name, excluded, codes, runs) | qsar results/activities, results repo | dense-id `take` + marks bitset; codes/runs = small dicts | take 70 ms vs DuckDB 97 vs Arrow join 155 |
| GROUP BY aggregates | results summaries, import batches, docked pairs | precompute at write (results are append-only), or group-by over `scan()` | DuckDB 46 ms vs Arrow 254 |
| window (best pose per ligand) | list_ligand_result_summaries (2 calls) | best pose kept at write (summary shards already hold best score) | DuckDB 152 vs Arrow 459 |

Conclusion: no feature needs DuckDB; it stayed because the SQLite-era SQL was ported as text. DuckDB is
genuinely faster only for ad-hoc group-by / window over whole tables. If any remains after precomputing, it lives
in ms_flow fed by `scan()` streams, never in AMDockVS. Script: /tmp/tpbench/j.py.

- Phase 2 (2026-12-09): Filter evaluates `ms_flow.table` expressions (no DuckDB in molecules/filtering.py nor in
  the QSAR filter-properties job); PAINS has a stored `pains_any` flag (null = not computed) in the containers
  and the state "pains" group, derived from the JSON for rows written before it. Suite: same 2 pre-existing
  failures. Gate on 1M ChEMBL (in-process preview, no compute), identical counts:

  | criteria | old (DuckDB) | new (Arrow) |
  |---|---|---|
  | n_atoms<40, mw, hbd, PAINS (mostly unknown) | 1.27 s, 235 MB | 0.89 s, 214 MB |
  | n_atoms<30 (all decided) | 1.41 s, 349 MB | 0.93 s, 327 MB |

  Next in this phase: rows still leave as Python tuples (`_evaluate`); outcome tables could stay Arrow.
  The PAINS bitset index (true-set per flag) comes with the declared indexes of phase 4.
- Phase 2b (2026-12-09): evaluation results stay Arrow (`_evaluate` -> table of id + named outputs; counts with
  `pc`, outcome tables joined by id, apply takes ids by filter). Outcome tables byte-identical to 2a.
  Gate 1M: mixed 0.89 -> 0.68 s, n_atoms<30 0.93 -> 0.55 s (DuckDB was 1.27 / 1.41 s).
- Mario 2026-12-09 on PAINS: the bool column stays (fast enough); phase 4 normalizes flag indexes as bitsets
  for every such flag (a declared bool column keeps its true-set IdSet), not a PAINS special case.
- Phases 4/5 core (ms_flow 5a5a1a9..186e456): lookups, arithmetic and text in expressions, SQL order with
  `top`, value / sorted indexes and zone maps, `to_sql` so every storage mode scans and queries alike;
  QuerySpec filters compile to expressions, subqueries to bitsets.
- Phase 4 migration (2026-12-10, AMDockVS 0b9163a..): every `strata_query` consumer reads Arrow — QuerySpec
  reads, the table views (`StrataQueryBuilder`: columns, filters, scopes, order and keyset paging as
  expressions; no SQL fallback), docking results (hits, stats, pivots, off-target rows, interactions), QSAR
  activities / predictions, molecule stats, import batches, deletion, the off-target Top-N
  (`best_scores_table` through `derived_spec`). `StrataScope` is an expression plus its optional bitset form;
  `StrataExpr`, `scope_conditions`, `open_strata_duckdb` / `strata_query_rows|scalar|table` and raw-SQL
  QuerySpecs are gone. DuckDB is left only in `ipc_scan.sort_batches` (the scan's spilling ORDER BY, 128 MB);
  the dependency goes when that gets an external merge sort of its own.
