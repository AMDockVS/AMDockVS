# What is left of the port to Strata (2026-12-02)

Decisions taken with Mario on 2026-12-02, in the order they will be built. Every step is
small, self-contained and ticked here when it lands.

## Decisions

- **HPC**: copy whole containers to the host. Not the most efficient, but sending only the
  fragment a task needs is far more complex, and `repack` is exactly the tool that makes the
  copied set small. With the containers there, the runner distributes **ids**, not molecule
  bytes, and the worker reads them from the original files.
- **Control vs data in SQLite**: a table that is reference or metadata stays in SQLite. A
  table that holds data goes to containers.
- **Proteins**: no separate profile (the old H5). Receptors go into shards in containers like
  everything else.
- **#197 (`feat/ipc-containers`)**: superseded by this line of work; close it.
- **Molecule sets as index files**: Mario's proposal — a set is one row in SQLite plus an
  index file of ids; clustering writes a two-column file (centroid id, member id); selecting
  only some molecules pushes the rest to the exclusions. This is already the design in the
  tree (`MoleculeSetStore` sidecars, the clustering Strata collection,
  `DiversityAPI.exclude_non_representatives`), so nothing is rewritten: containers stay
  append-only and selection is a cut, not a copy.
- Docking by (receptor, binding site, ligand) is **already in this branch** (the closed PR
  #180 came in with the `feat/ipc-containers` merge, commit 4623e3d).

## Steps

- [x] **A. The docking result stores the ligand version.** `input_key` only covers the
      receptor's input and the box, so a rebuilt (Build) ligand is still skipped by
      `skip_existing`. Store `ligand_payload_id` on the result and compare it with what the
      ligand would dock now.
      Built as: `ligand_payload_id` on `DOCKING_RESULT_SCHEMA` / `DockingResult` (and in
      `PAYLOAD_COLUMNS` + the payload references, so the docked structure survives a Repair);
      the pair carries it (`build_docking_pair`, `build_failed_docking_pair`) and
      `dock_pairs` stamps it on each row. The guard: `docked_ligands_spec` is now raw SQL
      joining `amd_molecules` (and `amd_ligand_preps` for `prep_family`) and only counts a
      result whose `ligand_payload_id` is what would be docked now; redocking's
      `existing_result_pairs` keys by it too. NULL/0 still counts as docked, like
      `legacy_input_key`. Tests: `test_skip_existing_inputs.py` (a rebuilt ligand docks
      again; older results keep counting).
      Left loose on purpose: `count_docked_pairs` (the preview number) still asks only about
      `input_key`, so it can over-count by stale ligands.
- [x] **B. Recover Top-N.** The base of the off-target funnel and of bringing back only the
      relevant results instead of all of them.
      Built as: `docking.select_top_ligands(receptor_id=, top_n=, protocol_hash=, max_score=)`
      ranks the results already stored (`top_ligands_spec`, the same SQL the off-target funnel
      docks through) and saves them as a molecule set, so an interrupted run — or one whose
      scores arrived from a host before its poses — is recovered without redocking anything.
      `_runs_spec` now takes an empty engine as "every program", since the Results view knows
      only the protocol hash. UI: receptor context menu "Select top ligands…" in
      `ui/catalog/results.py`. Test: `test_top_ligands_selection.py` (one row per ligand ranked
      by its best pose, threshold + ceiling, pose_rank > 1 never ranks).
      Not here: fetching only that set's poses from a host — that is step F's side of it.
- [x] **A2. A structural change discards the docking.** Mario's simpler rule instead of
      comparing payloads: energy minimisation does not change the structure, protonation and
      the like do, so a molecule modified by one of those loses its docking results outright.
      Also removes the `count_docked_pairs` looseness left by A.
      Built as: `STRUCTURAL_LIGAND_STEPS = {standardize, protonate}` in `chemistry/pipeline.py`,
      `project.deletion.discard_docking_results` and `chemistry.jobs.discard_structural_dockings`,
      called where `invalidate_ligand_preparations` already is — on the way out of the feed, the
      batch whole. A's comparison in `docked_ligands_spec` / `_already_redocked` /
      `existing_result_pairs` is reverted (the stored `ligand_payload_id` stays: it is what a
      pose points back to), so every "already docked" question is again one question.
      Already covered elsewhere: hand edits and `select_fragment` call `clear_derived` (results
      included); a receptor's structural change moves its prep payload, which `input_key`
      already carries. Tests: `test_chemistry_state.py` (protonate discards, minimize keeps),
      `test_skip_existing_inputs.py` (the result records the structure it docked).
- [x] **C. Off-target on a queue (HPC).**
      Built as: the refusal in `DockingAPI._check_queue` is now a condition — an off-target
      stage goes to a queue once its reference has results for the protocol
      (`count_docked_pairs`), because the queue packs the pairs when the run is submitted and
      the funnel's subquery (`top_ligands_spec`) resolves right there, in the packing job. So
      `move_to_queue` works on an off-target run as well, and so does
      `docking.run(selected_from_receptor_id=...)` against a queue.
      What is refused instead: the UI's two stages chained onto a queue
      (`DockingSubmissionService.submit`), before anything is submitted — the reference's
      Top-N does not exist yet when the pair list is made. On a queue the off-target run is a
      second submission: dock the reference, then B's "Select top ligands…" and a run of the
      other receptors against that set (or the same stage again, now that the results are in).
      Tests: `test_dock_rows_campaign.py` (the gate opens when the reference is docked),
      `test_docking_phase4.py` (nothing is submitted for the chained form).
- [x] **D. Repack.** Needed on its own and needed by the HPC copy.
      Built as: `StrataMoleculeStore.repack(min_dead=0.0)` — a deleted molecule is only a
      tombstone in `molecule_state`, so its base row (record bytes included) stayed in the
      immutable `molecules:<type>` containers. Repack writes a new version of each collection
      with deleted rows (more than `min_dead` of the rows), holding the live rows with their
      current state and effective role baked in, ids kept, shards read in id order so the new
      shards stay disjoint and ascending (the pager needs that); the old version and its files
      go at once (its `parent_id` is cleared before `activate_version`, so it is not kept one
      step back). Excluded (cut) molecules stay: a cut is undone by including them again; to
      make it final, delete them first. Same writer as the import (`_commit_part`, split out of
      `_write_typed_batch`). Physical entity ids change, so `runtime.repack_molecules()`
      refuses while a job is active; the storage panel's Compact runs it before
      `merge_containers` and reports the rows dropped. Not run automatically
      (`compact_if_idle`): add it there with a threshold if deletions pile up unnoticed.
      Test: `test_molecule_repack.py` (threshold, rows dropped, reads and pager unchanged,
      old container gone from disk).
- [x] **E. Filter / library cuts UI** (see and undo the exclusions a cut wrote).
      Built as: a cut is its exclusion reason — no new table. Each filter Apply now writes
      its own (`_cut_reason`: `ui.moltools.filter:<action> <timestamp> (<rules>)`, so
      Recover's prefix match still works); diversity, QSAR, preparation failures and manual
      exclusions already wrote theirs. `filtering.cut_counts` (`MoleculeAPI.cuts()`) counts
      excluded molecules by reason (two columns read, Ro5 not derived).
      Undoing it re-includes exactly those molecules, whether or not they pass the current
      rules (Recover is the rules-based one), as a job (`undo_molecule_cut_job`,
      `MoleculeAPI.submit_undo_cut`): the chunker lists the ids (`filtering.cut_ids`), the
      light task `molecules.cut_tasks.reinclude_molecules` turns each chunk into state rows and
      a Strata sink upserts them, so a cut of millions shows in Jobs and can be
      cancelled. UI: a **Cuts** group in the Filter tool (reason, count, Re-include), loaded
      off the GUI thread on refresh and after every Apply. Tests: `test_molecule_cuts.py`,
      `test_slim_library_row.py` (the widget shows the Apply as one cut and undoes it
      through the job).
- [x] **F. HPC: containers travel, the runner distributes ids.** Replaces the deferred
      2.1/2.2 of `plan_one_granular_mode_2026-12-02.md` (feeds carrying bytes).
      - [x] **F1. Docking on a cluster's queue.** Built as: ms_flow
        `PayloadStore.references(ids)` → `{id: (container path, n_shards, shard, row,
        offset, length)}` and `strata_payloads.read_references(refs)` that reads them from the
        container files alone (no catalog, no project.db: a copy on the host is enough).
        `_run_rows_on_queue` plans the chunks in process with `ligand_refs=True`
        (`repository.with_input_references`: no bytes read); `campaign.pack_rows` turns each
        ligand's container into a `File`, so ms_flow `carry()` sends it whole and once
        (`ms_locations`) and the host reads its ligands by place (`tasks.dock_rows`). Gone:
        transport shards, the pack job, `pack_transport`, digests (ms_flow hashes what it
        sends). Costs: a shipped container is sealed; one that grew is sent again whole; its
        sha is computed on every submit. Tests: ms_flow `test_strata_payloads.py`
        (`test_references_read_from_a_copy_of_the_containers_with_no_catalog`), AMDockVS
        `test_dock_rows_campaign.py`.
      - [x] **F2. Every job on an executor that does not see this disk.** Built as:
        `core.payloads.far_from_disk(config)` (the job's executor has `shared` False: a queue,
        Ray over other hosts) turns the feeds of docking (`DockingPairsInput.ligand_refs`),
        chemistry (`_chemistry_batches`), QSAR descriptors/alerts/prediction
        (`_iter_descriptor_batches`) and docking preparation (`_with_structures`) from bytes into
        places (`with_places` / `with_structures(places=True)`: `[File(container), n_shards,
        shard, row, offset, length]`); each task reads them on entry (`read_placed`, which
        `dock_pairs` does for the queue's `dock_rows` too). A local executor still gets bytes:
        `read_references` reads whole shards, so places would only cost there. ms_flow: Ray
        already lands a `File` once per node; a queue's jobs now place the project's files in
        `projects/<uid>/` once (`locations.place`, recorded in `ms_locations`, checked by size
        per job) instead of tarring them into every job; `Flow.submit` gives the executor its
        project. Needs the executor name in the chunk's config (`executor_name`, from
        `Flow.submit`'s `executor=` to the source); without it a feed carries bytes as before.
        Tests: ms_flow `test_remote.py`
        (`test_a_project_file_goes_to_its_folder_there_once_for_every_job`), AMDockVS
        `test_dock_rows_campaign.py` (`test_structures_sent_as_places_read_the_same_bytes_as_inline_ones`).
- [x] **G. Control tables review.** Keep reference/metadata in SQLite, move data out.
      Built as: a new project's SQLite holds the six `CONTROL_MODELS` (`amd_codes`,
      `amd_import_batches`, `amd_docking_runs`, `amd_qsar_models`, `amd_clustering_runs`,
      `amd_molecule_sets`: one row per vocabulary entry, batch, run, model or set) and ms_flow's
      own catalog (`ms_collections`/`_versions`, `ms_containers`, `ms_payloads`, `ms_relations`,
      `ms_locations`, `ms_artifacts`, `ms_project_meta`); every other model is a Strata
      collection. Their JSON columns are small (a protocol, a model's scalar metrics, an import's
      `extra`, two variance ratios) except `amd_clustering_runs.cluster_stats`, one entry per
      cluster (100k+ for a BitBIRCH of a large library): no longer written,
      `load_clustering_result` derives the sizes from the run's Strata rows (the per-cluster
      tightness was always 0.0 there). The column stays so older projects insert into it.
      Left as it is: `ms_payloads` has one pointer row per payload (structures, preps, poses),
      millions in a big project — a reference index by definition, and ms_flow's (it keeps its
      three storage modes); revisit in ms_flow if its size or insert rate ever shows up in a
      profile. Test: `test_clusters_view.py`.
- [x] **H. Relations left out of the declared set** (docking results by site or complex,
      `complexes.activity_id`, molecule sets, P2Rank folders) + wire the orphan check into
      the UI storage check.
      Built as: `RELATIONS` gains `docking_results.binding_site_id` → `binding_sites` and
      `docking_results.complex_id` → `complexes` (cascade: a pose goes with its site or
      complex; `delete_complexes` keeps dropping the pair's other results too) and
      `complexes.activity_id` → `ligand_activities` (set null: `ActivityStore.delete` now runs
      the cascade). Molecule sets (sidecars, `MoleculeSetStore.remove_from_all`) and P2Rank
      folders (files, `_drop_unreferenced_predictions`) stay explicit code: no collections to
      declare. Orphan rows: `deletion.row_orphans` (`ms_flow.strata.orphans` with the live
      molecule ids; 0 is "none", never an id) and `repair_row_orphans` (each relation's
      parent deletion done after the fact, payloads released). `storage_stats(project=)`
      counts them (`StorageStats.rows`, in `leftovers` and the summary), the panel's Check and
      Repair pass the runtime, and `repair_if_idle` repairs them. Not in the automatic
      `check_storage` on open nor in `compact_if_idle`: the check reads every child column and
      every molecule id. Test: `test_deletion.py`
      (`test_rows_left_pointing_to_a_deleted_site_are_found_and_repaired`).
- [x] **I. Generations** — only if we still want them; undecided.
      Not built (2026-12-04): what the shard line's generations (`ShardGenerationWriter`,
      `activate_generation`) did is already done per molecule. A chemistry rewrite keeps the
      import (`stored_payload_id`) and the latest Build (`MoleculeModelStore.prune_superseded`
      retires only the Builds in between); a rewritten ligand's preparations are invalidated and
      a structural step discards its dockings (A2); a payload a docking result holds survives
      Repair, so nothing docked is lost; a container rewrite is a collection version (D's
      repack). What generations would add is switching a whole library back to an earlier
      rewrite in one step. Reopen this if that is ever wanted; a Build that went wrong is
      undone today by building again from the import.

## Log

(appended as steps land)
