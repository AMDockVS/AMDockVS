# Plan: data requests go through ms_flow (2026-12-05)

## Target model

| Process | Lives | Does |
|---|---|---|
| P1 — AMDockVS UI | the app | Qt only: views, input, painting. Asks for data, never computes or waits on it. |
| P2 — ms_flow | always, with P1 (child, dies with it) | engine, writers, **and every data read**: counts, id sets, pages, previews. |
| P3 — workers | only while jobs run | the jobs. |

## Where we are (checked in code)

- **P2 does not exist by default.** `Workspace(engine_host=...)` defaults to `inline`
  (`ms_flow/main.py:89`); AMDockVS never passes it (`runtime.py:110`), and only the tests set
  `MSFLOW_ENGINE_HOST`. The 64-thread test therefore ran inline: engine threads share P1's GIL.
- **Even in `process` mode only the engine moves.** The 18 `@hosted` methods are engine and host
  operations (submit, resume, move, hosts, executors, remote ops). The `engine_host` docstring says
  it: "the application's process keeps the projects, the settings and what reads the data".
- **All data reads live in P1.** `StrataMoleculeStore(` ×52, `strata_count/query_*` ×76,
  `MoleculePageIndex` ×6, `scope_ids.` ×10, `container.read_table` ×11, `catalog.files(` ×7,
  `get_session()` ×49. They are spread over project 7, docking 7, qsar 6, molecules 5,
  diversity 2, chemistry 2, ui 2, and runtime, io, complexes, binding_sites (1 file each). The UI
  reaches them through `run_async` ×106. That is a `QThreadPool` in P1: off the GUI thread, but
  not off the GIL. Any Python loop in it (per-shard orchestration, SQLite overlays) still
  stutters the UI.
- **Measured:**
  - Dev PC, dock + import: worst GUI stall 141 ms inline vs 3.3 ms in process mode, with equal
    throughput.
  - DS open: 8.5 s → 0.5–0.65 s; scope total: 2–6 s → 0.34 s (bitsets, today's branch).
  - Still slow: `has_3d=False` count, 2.6 s. The raw column read is 0.45 s; the rest is
    orchestration over 15,188 shards plus `artifacts.find` state overlays.

## Why `process` alone is not the fix, and `inline` cannot be

There are two separate problems:

- **(a) The work is expensive.** Python loops per shard, overlays, DuckDB scans.
  - Phase 3 fixes it: bitsets and GIL-free kernels.
  - This helps in any mode.
- **(b) The work shares the GIL with Qt.**
  - In `inline`, the engine's bookkeeping, the writers and every read run in P1. With more
    workers (64 threads) there is more of that bookkeeping per second, and so more stutter.
  - No optimization removes this. It is how the GIL works.
  - `process` takes the engine and writers out of P1. Measured: 141 → 3.3 ms worst GUI stall.
    The reads stay in P1 until Phase 2.

So `process` and `inline` are not two alternatives to switch between:

- `process` is the app's only mode. `inline` stays for the test suite and Windows.
- `process` is necessary but not sufficient. Phase 2 needs a P2 to send reads to; an `inline`
  request is just a thread in P1 again.
- Phase 3 is needed as well: at 100M, even a request in P2 must not take seconds.

## Risks of `process` mode, and their mitigations

| Risk | Mitigation |
|---|---|
| Never run on the 64-thread PC, nor at 3.8M or 33M molecules. | Phase 0 measures it before it becomes the default. |
| POSIX only: on Windows, `process` raises. | Windows stays `inline` (Windows support is already optional). |
| macOS has no `PR_SET_PDEATHSIG`: if P1 is SIGKILLed, the child lives until it notices the pipe closed. | The reader thread already exits on EOF; add a test that kills P1 with `-9` and checks the child is gone within 5 s. |
| A busy child that does not answer for 60 s is killed (`EngineGone`); its jobs are marked interrupted. | Pings are answered by its reader thread. Heavy reads must use GIL-free kernels (Arrow/numpy/bitsets) so pings stay answered. A long Python loop in P2 is now a real risk (Phase 2 point 4). |
| Intermittent `test_results_pivot` live-hits failure in process mode (2 of 4 full runs). | Find the cause before the default flips (Phase 1). |
| Job functions must be importable; callbacks cross the pipe (`on_terminal`, `on_line`). | AMDockVS has complied since 0.13. New callbacks have to be added to `CALLBACKS`. |
| Two processes open the same SQLite and Strata files, with duplicated caches (`_PARSED`, page indexes). | Already the case for P3. Moving the reads into P2 (Phase 2) leaves one owner of the caches. |
| More RAM and imports: the child imports the job modules; spawn takes 0.42 s. | It is prewarmed on project open. Measure the child's RSS in Phase 0. |
| Debugging spans two processes. | Run py-spy on both PIDs; the monitor already shows engine errors with tracebacks. |
| **Process mode alone does not fix the freezes seen so far.** They come from reads, which stay in P1. | Phase 2. |

## Phases

### Phase 0 — measure (no code)

**Measured on the dev PC (2026-12-05)** with `/home/mario/tmp_probe/lag_probe.py`:

- Setup:
  - 16 threads, a copy of t2_2 (3.86M ligands), real UI offscreen.
  - The job is `compute_descriptors` (basic descriptors, 128 per chunk) on the `local` loky
    executor.
  - While it runs, the probe scrolls every 200 ms and reopens the DS every 5 s.
  - The window is 94 s; the stall timer ticks every 20 ms.

| Mode | Chunks done | Molecules/s | P1 CPU | UI p99 | Ticks ≥100 ms | Max stall |
|---|---|---|---|---|---|---|
| `inline` | 2,826 | ~3.8k | 120.6 s (> 1 core) | 162 ms | 60 | 311 ms |
| `process` | 4,060 (+44 %) | ~5.5k | 28.2 s | 17 ms | 1 (the submit) | 424 ms |

Reading:

- In `inline` mode, P1 spends 120 s of CPU in 94 s. With a fast job the GIL is close to
  saturated already at 16 threads.
- That costs throughput (−30 %) as well as UI latency. At 64 threads it can only get worse:
  throughput capped by P1's GIL, more and longer stalls.
- The import is not the worst case. A filter or simple descriptors finish far more items per
  second.
- `process` removes this half of the problem.
- Both modes stall 0.65–0.8 s at startup and on the first DS open. That is the other half
  (building views and reads in P1), which Phases 2 and 3 address.
- The earlier estimate (import only, 12–30 % GIL) was too optimistic and has been replaced by
  these numbers.

Tool already in the app: `AMDOCK_GUI_LAG=1` writes `logs/gui_lag.jsonl` with p50, p99 and max
per minute, plus every stall of 100 ms or more.

- On the 64-thread PC, with the same project, run each case twice: inline (as today) and with
  `MSFLOW_ENGINE_HOST=process`.
- Script: open the DS, open the catalog, prepare ligands with the monitor open, then dock.
- Record:
  - the worst GUI stall (the existing stall logger);
  - wall time;
  - RSS of P1 and P2;
  - py-spy dumps of both processes during any stall over 100 ms.
- Exit: a table in this doc. If process mode loses throughput there, stop and look at why
  before going further.

### Phase 1 — P2 always alive (AMDockVS, small)

- `runtime.py` passes `engine_host="process"` on POSIX and `"inline"` elsewhere.
  `MSFLOW_ENGINE_HOST` still overrides it, but only as a diagnostic escape hatch, not as a
  supported alternative. There is no settings UI for it.
- The test suite keeps `inline` (conftest) except the process tests. Fix `test_results_pivot`
  first.
- Minor bump.

### Phase 2 — a request channel in ms_flow (ms_flow + AMDockVS)

1. **ms_flow: `Workspace.request(fn, *args, **kwargs) -> Future`.**
   - One new `@hosted` method that runs an importable function in P2 with the open project:
     `fn(workspace, *args)`. The value comes back pickled.
   - This is the job contract (functions go by name, params by value), applied to reads.
   - ms_flow stays domain-free: it runs a name it is given and knows nothing of molecules.
   - Inline mode runs it on a thread (today's behavior).
   - Requests run on a P2 thread pool, so they never block engine dispatch.
   - On the app side the result is a `concurrent.futures.Future`. The UI's `run_async` gains an
     overload that takes a future, so no wait ever happens on the GUI thread.
2. **Big results stay in P2.**
   - An `IdSet` for 100M ids is 12.5 MB, and a selection is rebuilt on every keystroke, so it
     must not cross the pipe.
   - A request may keep a value in P2 under a key (an LRU of a few entries, dropped on a
     project-generation change) and return only `(key, total)`. Later requests (`page(key,
     offset)`, `count(key & other)`) use the key.
   - This is the `_native_snapshot` of the catalog table, moved into P2.
3. **AMDockVS moves its readers behind requests, hot spots first:**
   1. DS open and the preparation panel: `preparation_summary`, `unprepared_molecules_clause`,
      `count_entity_rows`.
   2. Catalog and results tables: the `_CatalogQuery` / `StrataQueryBuilder` count and pages,
      plus the 2D previews.
   3. Monitor detail panes, QSAR, diversity, details panels.
   4. The rest of the `run_async` sites, view by view.
   - The reading code itself (`scope_ids`, `MoleculePageIndex`, `strata_query`) does not change.
     Only where it runs changes. The functions take the workspace instead of reaching for
     `self.runtime`.
4. **GIL inside P2.**
   - A request that loops in Python now competes with engine dispatch and the ping thread, not
     with the UI. That is tolerable, but a request that runs for minutes could trip the 60 s
     hang detector.
   - Rule: a request does its bulk work in Arrow, numpy or bitset kernels (which release the
     GIL), with Python only at per-chunk level.
   - If Phase 0 or later measurements show engine latency suffering, the reads move to a second
     long-lived child (P2b) behind the same `request()`. Not before.

### Phase 3 — bitset indexes for bool state columns (ms_flow, generic)

- The 2.6 s `has_3d` count comes from reading a column and applying overlays per shard.
- Fix: for every bool column a collection declares as indexed, keep one `IdSet` per
  `(collection, column)` as a sidecar. The Strata writers and the state sinks maintain it on
  write, under the same generation as the data.
- A count is then `popcount(index & scope)`: milliseconds at 100M.
- ms_flow sees only "bool column X of collection Y". AMDockVS declares which columns
  (`is_ligand`, `is_receptor`, `has_3d`, prepared-per-engine, excluded).
- A missing or stale index (older projects) is rebuilt by a background request the first time
  it is needed. Until then the count is streamed (Phase 4).

### Phase 4 — streaming totals (ms_flow + ms_components + AMDockVS)

- `request` gains a progress variant: the function yields `(scanned, matched, total_to_scan)`
  about every 100 ms. The app gets the progress through a callback, the same way as `on_line`.
- The infinite table already takes `total_is_exact=False`. It shows `≥ matched` plus a usage
  indicator while scanning, and the exact number at the end. Paging works from the first chunk.
- **UI mockup first** (rule since the monitor revert); ms_components owns the widget.
- Counts nobody looks at (collapsed panels, hidden tabs) are not requested.

### Phase 5 — guard

- Test: in process mode, every reader entry point in P1 is patched to raise: `StrataMoleculeStore`
  reads, `strata_query`, `MoleculePageIndex`, `scope_ids`, `container.read_table`.
- Then every view is opened and the existing UI smoke paths are run. Any data read that still
  happens in P1 fails the test.
- Lightweight catalog reads (`get_session()` on the small SQLite tables) are allowed in P1 when
  measured under 16 ms on the 33M project. Each one gets a list entry in the test, not a blanket
  exemption.

## PR order

1. ms_flow: `Workspace.request` (+ keyed values in P2, + inline fallback) and tests → minor bump.
2. AMDockVS: Phase 1 (process by default on POSIX) together with the first readers moved (DS +
   prep panel + catalog table). Phase 0 numbers are in the PR body.
3. AMDockVS: the remaining readers, view by view (one PR per area if they are large).
4. ms_flow: bool-column bitset indexes + progress requests → minor bump; AMDockVS adopts both.
5. ms_components: streaming-total indicator (after the mockup is approved) → AMDockVS uses it.
6. AMDockVS: the guard test.

## Out of scope

- Writes from P1 (`create_set`, marks) stay where they are, on `run_async`. They move only if
  they show up in a stall.
- The `htp` / declarative-workflow work.
- Windows process mode.

## Status

2026-12-05:

- **Phase 1 (AMDockVS working tree):** `runtime.py` passes `engine_host="process"` on POSIX.
  `MSFLOW_ENGINE_HOST` still wins.
  - `test_results_pivot` live-hits does not use the engine (its runtime is a `SimpleNamespace`)
    and passes 6/6 on its own: its flakiness is suite load, not process mode.
- **Phase 2:**
  - **ms_flow** (branch `feat/workspace-request`, off `feat/strata-v2`):
    - `Workspace.request(fn, ...) -> Future`, a `@hosted` `_request`, plus an `engine_host`
      property;
    - tests: a request runs in the child, sees the project, and its error re-raises; inline, it
      runs on a thread here.
  - **AMDockVS:**
    - `runtime.read(fn, ...)` sends the request when the engine has its own process, and runs
      inline otherwise;
    - moved behind it: `molecules.count` (`count_spec`, `set_size`), `preparation_summary`
      (`preparation_counts`, one round trip) and the check in `unprepared_molecules_clause`
      (`all_select_some`);
    - test: `test_reads_go_to_the_engines_process`.
  - An `IdSet` up to id 1e8 pickles to 12.5 MB: only counts and pages cross the pipe.
  - **Next:** the catalog and results tables (`_CatalogQuery` / `StrataQueryBuilder`).
    - Their `TableConfig` carries paint callables, so the query description has to be split
      from the config before a builder can be rebuilt in P2.
    - The page index is kept there per key (module-level LRU in P2).

2026-12-06:

- Full suite in process mode: the only failures left were not caused by it.
  - `test_shard_import_preparation` ×2 patch module constants that the job reads; they now run
    with `inline_engine`.
  - `test_cancel_during_receptor_preview_does_not_abort_qt` also failed on a clean `HEAD`. Since
    5107c46 the default views open off the GUI thread, so the tutorial reached `load-receptor`
    before the receptor tab existed and stopped. `_bind_import_catalog` now opens the tab when
    it is missing.
- Lag probe, process mode with the moved reads (same setup as Phase 0, 100 s):

  | Phase | p99 | Ticks >= 100 ms | Max |
  |---|---|---|---|
  | job | 13 ms | 0 | 94 ms |

  - The 424 ms stall at submit is gone.
  - Still there: 656 ms at startup and 516 ms on the first DS open. Both are UI build plus the
    table reads, i.e. the next step above.

2026-12-06, tables:

- The tables read in P2 through `amdockvs/project/table_reads.py` (Qt-free):
  - The builders still build their SQL and hydrate rows in P1. Only the executions go through
    `table_reads.read(db, fn, ...)`: `sql_scalar`, `sql_rows`, `payload_locations`, and
    `native_total` / `native_page` for the molecule page index.
  - The page index stays in P2, in an LRU of 8 keyed by (filters, relation specs, refresh token).
    It no longer rebuilds the builder from `TableConfig` in P2, so the config split noted above
    is not needed.
  - The runtime registers its `read` for the project store on activation. Without a registered
    store the read runs in place.
  - The catalog's first page and count always load off the GUI thread; the 100k-state threshold
    is gone.
  - Test: `test_table_reads_go_to_the_engines_process`.
- Lag probe, process mode, 2 runs:

  | Phase | Max before | Max after | Ticks >= 100 ms after |
  |---|---|---|---|
  | startup | 629 ms | 81–92 ms | 0 |
  | first DS open | 530 ms | 194–218 ms | 1 |
  | job | 161 ms | 125–143 ms | 1 |

  - The rest of the DS-open stall is building the widgets: py-spy puts most of it in
    `ms_stepper.add_widget`, i.e. Qt polishing the studio's widget tree. No data is read there.

### 2026-12-07, Docking Studio open

The ~200 ms left on opening the Docking Studio was not the widget build but QStepper's stylesheet:
it sat on the stepper, so mounting each step re-polished every widget the step holds (120-150 ms
of `_mount`). ms_components `perf/stepper-chrome-qss` (c6e1f41) puts the rules on the chrome
widgets (navigation, header, separator); `set_qss` still styles the stepper. `open_tool("docking")`
185-251 → 60-100 ms; the stall tick of opening it (with its first paint) 103-147 ms.
The largest tick left in the probe is the submit + the Jobs window's first build (110-270 ms,
once, on the user's click; the same with or without the uncommitted ms_monitor work).

### 2026-12-07, table filters and the Molecule Filter's Apply

- State flags (`has_3d`, `has_hs`, `is_minimized`) are a cached bitset per value
  (`scope_ids.flag_ids`). One scan builds them; they rebuild when `state.version()` or the
  containers change. The tables filter the flags as `= 1` / `= 0`, so ints count as flags too.
  - Flag count: 11.5 s → 1.2 s first, ~13–55 ms after.
  - Prepare Ligands check: 3 s → 1.36 s first, 148 ms after.
- Any other plain column filter (QuerySpec syntax, `mw__lte`) is one scan of that column in P2,
  with progress (`table_reads.native_progress`).
  - The ligand table keeps its rows under a "Filtering… n / total rows" strip.
  - Results match SQL.

  | Filter | Before | After |
  |---|---|---|
  | `formal_charge >= 1` | 18 s, empty table | 2.9 s |
  | `mw <= 250` | — | 3.3 s |
  | `has_3d = 1` | minutes | 1.5 s |

- `has_3d = 1` used to read every empty shard. A page shorter than the page size never filled,
  so `page()` read every shard's columns and state. It now skips shards with no row
  (75 ms for 5 rows of 3.9M).
- The Molecule Filter's Apply writes `progress.json` as the preview does ("Applying n / total").
  - Its end now marks the open views stale, so the ligand table re-reads (3.79M → 923).
  - The preview still does not mark them stale.
- ms_components 902aeba: `refresh_preserving_view` reads its page off the GUI thread even with
  a cursor. The 10 s freeze in `freeze_stacks.log` was the table's Refresh button.
- ms_components 56eca42: a query that lands after its table closed no longer prints a
  `RuntimeError`.
- Left:
  - Reads still on the DS P1 thread: the cofactor notice, `method_misfit_receptor_ids`,
    `check_receptors`, `_flex_block_reason`, `has_receptors`/`has_ligands`.
  - PyMOL `show_catalog_molecule` → `structure`.
  - The Apply spends ~8 s at 0 % before its first batch.

## 2026-12-08: Preview & Run, checks during a job, cancel one step

- Results' receptor table (a few receptors among 3.8M ligands) loaded the whole molecule table
  into DuckDB: 16 s and 800 MB in P2. A molecule table whose role/usage/type equalities select
  at most 100k rows now loads only those ids (`table_reads._scoped_ids`): first page 0.39 s,
  307 MB. Entering Preview & Run: 17 s → 436 ms (left: `SmartTableView`'s first page is still
  synchronous in infinite mode).
- Flag bitsets (`has_3d`…) were rebuilt from a full scan after every chunk a job wrote (~2.5 s
  per check, growing). `scope_ids._patched` now patches in the ids of the runs written since:
  9–15 ms, equal to a rebuild (test).
- The prep bar counts ligands (`items_*`) when the job reports them, not batches.
- "0 prepared" while 3D runs is right: Prepare waits for the whole 3D job.
- Cancel one step: ms_flow `Engine.cancel(job_id, keep_dependents=True)` releases the jobs
  waiting for it, which then run on what it delivered. The Monitor's Cancel and the DS bar's
  Cancel show a menu when something waits ("Cancel only …"). The deferred Prepare ligands
  resolves `has_3d = True` ligands, sized for the whole scope.
- Prepare receptors no longer waits for ligand jobs (`runtime._job_side`).
- Left: name LIKE filters have no progress (`scope_ids.where` has no LIKE → SQL);
  filter-as-selection / a persistent "marked" set (answer pending).

## 2026-12-08 (later): one prep job, async first page, rows while filtering, marks

- Prepare ligands is one job, a chain: build (3D with ETKDGv3, or Hs alone) for the ligands
  that lack them, then the engine prep. A ligand that cannot be built is excluded and never
  prepared; the rest leave with `has_3d`/`has_hs` and their prep. Cancel stops only this job;
  no Generate 3D job runs first. The Preparation panel has two checkboxes, both checked by default:
  "Generate missing 3D" and "Add missing hydrogens". With 3D unchecked, the old check still
  refuses (`MissingLigand3DError`).
- `SmartTableView.refresh()` reads the first page off the GUI thread in infinite mode
  (ms_components), so Preview & Run opens without waiting for it.
- A column scan (the "Filtering…" strip) shows the rows found so far: each poll returns the
  first page of what passed, and the table shows it while the scan goes on. ponytail: one
  page; stream more if one page is not enough.
- Marks: in infinite mode, Ctrl/Shift keeps the rows marked out of the window (evicted rows
  keep their marks, up to 10k). `get_selected_objects` returns them after the loaded ones, so
  context actions ("Select" = id filter) act on all of them. A plain click resets the marks.
- Text and id search as bitsets (not built): ids are an `IdSet` straight away (`id__in` is
  already native). A name search is one scan of the name column per shard with
  `pc.match_substring(ignore_case=True)` / `pc.match_like`, with the same progress and partial
  rows as the other column scans. Map the search box and LIKE to it.

## 2026-12-08 (evening): prep total known, build methods, text search measured

- Prepare ligands counts the ligands still to prepare (`unprepared_filters`: the scope plus
  `prepared_<engine>: False`, in the query), sizes its chunks from that count and declares the
  total. The feed reads the same rows, so the Monitor shows "n / N". If a running job prepares
  some meanwhile, the engine corrects the total when the feed ends.
- Build steps per ligand (`build_operations`): protonate with the chosen method, then 3D for
  those without it (embedding only adds generic Hs). Dimorphite and pKasso go through SMILES and
  drop the coordinates, so a ligand that had 3D is embedded again. The Preparation step's
  Advanced section offers Compute's methods (protonation method, pH, 3D method).
- Text search, measured on a copy of t3 (3.87M ligands, one process per method, peak RSS added
  over the open project):

  | column / term       | Arrow scan (today) | Arrow ignore_case | DuckDB LIKE (fallback) | column kept in RAM            |
  |---------------------|--------------------|-------------------|------------------------|-------------------------------|
  | name / `4uwh`       | 1.21 s, +100 MB    | 1.55 s, +97 MB    | 1.14 s, +137 MB        | 1.3 s build, 0.28 s, +138 MB  |
  | name / `_A_`        | 1.28 s, +114 MB    | 1.49 s, +114 MB   | 1.08 s, +144 MB        | 1.4 s build, 0.28 s, +150 MB  |
  | smiles / `C(=O)N`   | 2.24 s, +60 MB     | 2.20 s, +60 MB    | 1.42 s, +109 MB        | 1.5 s build, 0.43 s, +251 MB  |

  Decision: keep the Arrow scan. It has the least memory, runs in P2, and shows progress and
  partial rows. DuckDB is up to 0.8 s faster but uses about 50 MB more and returns nothing
  until it ends. A column kept in RAM is 4-5x faster per query, but it holds 140-250 MB per
  column for each open project, which would not fit the 100M target. If the scan has to get
  faster, scan the shards on a few threads (Arrow compute releases the GIL). The search box is
  case-insensitive, so it uses `ignore_case=True` (about +0.3 s).
