# One granular mode over containers (2026-12-02)

Mario's decision (2026-12-02), replacing "library = shards path, rows only for explicit scopes":

- Every datum lives in containers. SQLite keeps catalog/control rows only (a set's header row stays:
  it is metadata pointing at the set's member index).
- One mode, the per-molecule one: selections, sets, scopes. Same behaviour for 10 or 33M molecules.
- A shard is internal file grouping (a folder), never a unit of work, an operation basis or a UI count.
- Chunk size is automatic from the scope's molecule count; ms_flow's autobatch groups chunks into tasks.

## Why there were two "catalogs"

One ms_flow catalog, two conventions inside the same `.arrows` format, from two histories:

| | library (HTP line, 2026-11-18..20) | molecules (Strata v2, 2026-11-30) |
|---|---|---|
| schema | ms_flow `shard` (id, record, reason, source_index) | `MOLECULE_SCHEMA` (30 columns) |
| catalog role | `SOURCE` + generations | `molecules:<type>` + versions |
| ids | local per import + `ms_strata_ranges` | project id in the `id` column |
| cuts / state | exclusion sidecars | `molecule_state` DeltaCollection |
| prepared / results | derived shards (same ids) | `ligand_prep`, docking result collections |

Target: only the right column.

## Step 1 — one store

1. Import writes `molecules:small_molecule` parts in the worker (MOLECULE_SCHEMA: raw `record`, `format`,
   `source_index`, `import_batch_id`, project `id`); the parent only commits receipts (keeps ~14 s/1M).
   Ids: exact record count at submit, one contiguous `allocate(count × F)` per batch → id = base + local.
2. Structures: a row with no payload id reads its `record` column (`with_structures`).
3. Reads prune containers by their id summary; `molecule_state` read filtered by ids.
4. Delete the library convention: `SOURCE` role use, `ShardStore`, `shard_browser`/`ShardMolecule*`,
   `library_records`/ranges reads, library exclusions (cuts → `molecule_state.excluded`), shard
   generations (`ShardGenerationWriter`), library repack, promotion/materialize (a record is a molecule).

## Step 2 — granular jobs, worker reads, auto chunk size

1. Feeds yield id ranges of the scope (all / filter / selection / set), never rows with bytes.
2. Workers read their molecules through the one reader.
3. Chunk size: `min(256, ceil(n / (cpus × 4)))`, no user knob; autobatch groups tasks.
4. Restore the granular capabilities dropped on 2026-12-02: docking by selection/set, Build conformer
   ensembles, Keep 1 pose, `compute_interactions`, off-target funnel by molecules, per-program tasks line,
   missing-3D prompt.
5. Delete shard jobs: prepare_ligand_shards, run_shards/DockShards/TopN/ShardHitWriter, shard chemistry,
   diversity/QSAR over library ranges.

## Step 3 — UI counts molecules

Prepare Ligands, Prepare Receptors and the import Preview count molecules; the Shards tab goes.

## Progress

- [x] 1.1 import → molecules containers (worker writes `molecules:small_molecule` parts with raw
      `record`; the parent reserves id ranges per span and only commits receipts)
- [x] 1.2 structures from `record` (`with_structures`, `molecule_structure`,
      `runtime.molecules.structure` for the UI)
- [x] 1.3 pruned reads
- [x] 1.4 delete library convention (`shards.py`, `shard_browser`, `library_stats`, `promotion`,
      `materialize`, `io/repack`, exclusion sidecars → `molecule_state.excluded`,
      `docking/results/dataset.py` result containers)
- [ ] 2.1/2.2 feeds yield id ranges, workers read — **deferred**: chemistry/prep/docking run on
      `AMDOCKVS_OFFLOADABLE_EXECUTORS` (HPC), which cannot open project files; feeds keep carrying
      the structure bytes until ms_flow transfers files (see the HTP file-centric plan)
- [x] 2.3 automatic chunk size: `auto_chunk_size(n) = min(256, ceil(n / (cpus × 4)))`, no ligand
      knob (receptor batch knob kept); `cpus` = local `os.cpu_count()`
- [x] 2.4 granular capabilities: the rows path restored from c17b42f minus its shard parts
- [x] 2.5 shard jobs deleted (prepare_ligand_shards, run_shards/DockShards/TopN/ShardHitWriter,
      shard chemistry, shard fingerprints); diversity fingerprints are computed serially in the job
- [x] 3 UI counts molecules; the Shards tab is gone

Lost with the shard path (not rebuilt): HPC off-target on a queue, library cuts UI, repack,
generations, Recover Top N.
