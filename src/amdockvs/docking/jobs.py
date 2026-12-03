"""The docking and redocking jobs: database rows in, result rows out.

One chunk is a batch of (ligand, receptor) pairs; the engine is chosen by the protocol and
reached through :mod:`amdockvs.docking.engines.registry`. Post-processing jobs
(interactions, diagrams) live in :mod:`amdockvs.docking.results.jobs`.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Callable, Iterator, Mapping

from pydantic import BaseModel, Field

from ms_flow.specs import InputSource
from amdockvs.core.jobs import JobSpec
from amdockvs.docking.tasks import dock_pairs, dock_together, dock_with_interactions

from amdockvs.core.configuration import DEFAULT_DOCKING_BATCH_SIZE, DEFAULT_LIGAND_BATCH_SIZE
from amdockvs.core.payloads import molecule_payload_id, payload_store
from amdockvs.core.worker_io import worker_output_dir
from amdockvs.core.constants import (
    AMDOCKVS_OFFLOADABLE_EXECUTORS,
    DEFAULT_VINA_COMMAND,
)
from amdockvs.docking.pairs import (
    build_docking_pair,
    build_failed_docking_pair,
    docking_input_key,
    iter_docking_batches_from_rows,
    matching_input_keys,
    receptor_box,
    site_targets,
)
from amdockvs.docking.preparation.state import grid_from_row
from amdockvs.docking.methods import excludes
from amdockvs.core.vocab import TargetState
from amdockvs.screening.campaign import finish_run, plan_targets, stop_run
from amdockvs.docking.repository import (
    count_entity_rows,
    docked_ligands_spec,
    top_ligands_spec,
    inputs_dir,
    iter_entity_rows,
    molecule_scope_spec,
    get_molecule_rows_by_ids,
    list_complex_rows,
    list_entity_rows,
    resolve_docking_output_dir,
    with_input_bytes,
    with_input_files,
)
from amdockvs.docking.results.repository import (
    count_docking_results,
    docking_run_id,
    find_docking_run,
    drop_redocked_pairs,
    supersede_results,
    existing_result_pairs,
)
from amdockvs.docking.protocols import DockingProtocolMetadata
from amdockvs.models import DockingResultRecord, InteractionsResult
from amdockvs.project.strata_query import strata_count
from amdockvs.project.strata_sinks import strata_graph_handler, strata_table_handler


def _with_docking_run(chunks: Iterator[dict], project_db, run_kind: str) -> Iterator[dict]:
    """Each chunk names the `docking_runs` row its results point to, created with the first one."""
    run = None
    for chunk in chunks:
        if run is None:
            run = docking_run_id(project_db, run_id=chunk.get("run_id") or "", engine=chunk["engine"],
                                 run_kind=run_kind, protocol=dict(chunk.get("protocol_metadata") or {}))
        chunk["docking_run_id"] = run
        yield chunk


def _transport_docking_chunk(chunk: dict[str, Any]) -> dict[str, Any]:
    """The output folder is the only path a worker opens that is not already a `File`."""
    chunk["output_dir"] = worker_output_dir(str(chunk["output_dir"]))
    return chunk


_RECEPTOR_FIELDS = ("id", "stored_payload_id", "current_payload_id", "metadata_json",
                    "prepared_payload_id", "flex_payload_id", "grid_engine_payload", "binding_sites")


def screening_input_keys(receptor_rows, *, box_center, box_size, spacing, preparation_engine,
                         requires_binding_site) -> dict[int, list[str]]:
    """Per target (receptor, site), the stored `input_key`s that mean "docked against what it
    would dock now"."""
    keys: dict[tuple[int, int], list[str]] = {}
    for row in receptor_rows:
        center, size, grid_spacing = receptor_box(
            row, box_center=box_center, box_size=box_size, spacing=spacing,
            preparation_engine=preparation_engine, requires_binding_site=requires_binding_site,
        )
        keys[target_key(row)] = matching_input_keys(row, docking_input_key(row, center, size, grid_spacing))
    return keys


def target_key(row: Mapping[str, Any]) -> tuple[int, int]:
    """A target is a receptor *and* one of its sites: a receptor with three active sites is
    three of them, each docked and counted on its own."""
    return int(row.get("id") or 0), int(row.get("binding_site_id") or 0)


def _complex_box(receptor_row, *, box_center, box_size, spacing, preparation_engine):
    """The box a redocking pair docks in: each explicit value, else the receptor's grid."""
    grid = grid_from_row(receptor_row, engine=preparation_engine) or {}
    center = tuple(float(v) for v in (box_center if box_center is not None else grid.get("center", ())))
    size = tuple(float(v) for v in (box_size if box_size is not None else grid.get("size", ())))
    return center, size, float(grid.get("spacing") or spacing)


def _redocking_key(receptor_row, **box) -> str:
    return docking_input_key(receptor_row, *_complex_box(receptor_row, **box))


def _already_redocked(skip: set, receptor_row, ligand_row: Mapping[str, Any], key: str) -> bool:
    """The pair has a result docked against these inputs *and* this ligand structure. A result
    from before `ligand_payload_id` existed (0) still counts, like `legacy_input_key`."""
    receptor_id = int(receptor_row.get("id") or 0)
    ligand_id = int(ligand_row.get("id") or 0)
    ligand_payload = int(
        ligand_row.get("input_payload_id")
        or ligand_row.get("prepared_payload_id")
        or molecule_payload_id(ligand_row)
        or 0
    )
    return any(
        (receptor_id, ligand_id, each, payload) in skip
        for each in matching_input_keys(receptor_row, key)
        for payload in {ligand_payload, 0}
    )


def count_pending_docking_pairs(
    *,
    project_db,
    engine: str,
    preparation_engine: str,
    ligand_set_id: int | None,
    receptor_set_id: int | None,
    ligand_filters: Mapping[str, Any] | None,
    receptor_filters: Mapping[str, Any] | None,
    protocol_metadata: Mapping[str, Any] | None,
    skip_existing: bool,
    requires_ligand_preparation: bool = True,
    requires_receptor_preparation: bool = True,
    requires_binding_site: bool = True,
    box_center: tuple[float, float, float] | None = None,
    box_size: tuple[float, float, float] | None = None,
    spacing: float = 0.375,
) -> int:
    """Count exactly the receptor-ligand pairs that ``iter_docking_batches`` will emit.

    Receptors are few, so they are listed; ligands are a library, so they are only counted —
    once per receptor, with the "already docked" guard pushed into the query as a subquery.
    Docked counts only against the receptor's current input and box, as the feed skips.
    """
    ligand_scope = dict(ligand_filters or {})
    receptor_scope = dict(receptor_filters or {})
    if requires_ligand_preparation:
        ligand_scope["prepared_engine"] = True
    if requires_receptor_preparation:
        receptor_scope["prepared_engine"] = True
    receptor_rows = list_entity_rows(
        project_db,
        entity_kind="receptor",
        engine=preparation_engine,
        set_id=receptor_set_id,
        filters=receptor_scope,
        fields=_RECEPTOR_FIELDS,
    )
    if not receptor_rows:
        return 0
    # One target per active site, exactly as the feed expands them (an explicit box overrides
    # the sites): a receptor with three of them is three counted targets.
    explicit_box = box_center is not None and box_size is not None
    targets = [target for row in receptor_rows
               for target in ([{**row, "binding_site_id": 0}] if explicit_box else site_targets(row))]

    def _count(extra_filters: Mapping[str, Any] | None = None) -> int:
        return strata_count(
            project_db,
            molecule_scope_spec(
                entity_kind="ligand",
                engine=preparation_engine,
                set_id=ligand_set_id,
                filters=ligand_scope,
                extra_filters=extra_filters,
                order=(),
            ),
        )

    if not skip_existing:
        return _count() * len(targets)

    protocol_hash = str(
        DockingProtocolMetadata.from_mapping(protocol_metadata).as_metrics_payload().get("hash") or ""
    ).strip()
    keys = screening_input_keys(targets, box_center=box_center, box_size=box_size, spacing=spacing,
                                preparation_engine=preparation_engine,
                                requires_binding_site=requires_binding_site)
    return sum(
        _count({
            "id__not_in_subquery": docked_ligands_spec(
                receptor_id=receptor_id,
                engine=engine,
                run_kind="screening",
                protocol_hash=protocol_hash or None,
                input_keys=target_keys,
                prep_family=preparation_engine or "",
            )
        })
        for (receptor_id, _site_id), target_keys in keys.items()
    )


def count_pending_redocking_pairs(
    *,
    project_db,
    engine: str,
    preparation_engine: str | None = None,
    complex_set_id: int | None,
    complex_ids: list[int] | None,
    purpose: str,
    protocol_metadata: Mapping[str, Any] | None,
    skip_existing: bool,
    box_center: tuple[float, float, float] | None = None,
    box_size: tuple[float, float, float] | None = None,
    spacing: float = 0.375,
) -> int:
    """Count exactly the valid complex rows that ``iter_redocking_batches`` will emit."""
    complex_rows = list_complex_rows(project_db, set_id=complex_set_id, purpose=purpose)
    allowed = {int(value) for value in (complex_ids or ()) if int(value) > 0}
    if allowed:
        complex_rows = [row for row in complex_rows if int(row.get("id") or 0) in allowed]
    molecule_ids = [
        int(value)
        for row in complex_rows
        for value in (row.get("receptor_molecule_id"), row.get("ligand_molecule_id"))
        if int(value or 0) > 0
    ]
    prep_engine = str(preparation_engine or get_docking_program(engine).preparation_engine)
    molecules = get_molecule_rows_by_ids(project_db, molecule_ids, engine=prep_engine)
    candidates = [
        row for row in complex_rows
        if int(row.get("id") or 0) > 0
        and int(row.get("receptor_molecule_id") or 0) in molecules
        and int(row.get("ligand_molecule_id") or 0) in molecules
    ]
    if not skip_existing:
        return len(candidates)
    protocol_hash = str(
        DockingProtocolMetadata.from_mapping(protocol_metadata).as_metrics_payload().get("hash") or ""
    ).strip()
    skipped_pairs = existing_result_pairs(
        project_db,
        engine=engine,
        run_kind="redocking",
        protocol_hash=protocol_hash or None,
    )
    box = {"box_center": box_center, "box_size": box_size, "spacing": spacing, "preparation_engine": prep_engine}
    pending = 0
    for row in candidates:
        receptor_row = molecules[int(row["receptor_molecule_id"])]
        key = _redocking_key(receptor_row, **box)
        pending += not _already_redocked(
            skipped_pairs, receptor_row, molecules[int(row["ligand_molecule_id"])], key)
    return pending


class DockingJobParams(BaseModel):
    output_dir: str | None = None
    batch_size: int = Field(default=DEFAULT_DOCKING_BATCH_SIZE, ge=1)
    # Rows per DB page while walking the ligand scope — unrelated to `batch_size` (pairs per
    # task). Resolved on the submit side so the project's settings layer reaches the worker.
    row_batch_size: int = Field(default=DEFAULT_LIGAND_BATCH_SIZE, ge=1)
    engine: str = "vina"
    preparation_engine: str = "ad4"
    requires_ligand_preparation: bool = True
    requires_receptor_preparation: bool = True
    requires_binding_site: bool = True
    ligand_set_id: int | None = Field(default=None, ge=1)
    receptor_set_id: int | None = Field(default=None, ge=1)
    ligand_filters: dict[str, Any] = Field(default_factory=dict)
    receptor_filters: dict[str, Any] = Field(default_factory=dict)
    exhaustiveness: int = 8
    num_modes: int = 9
    box_center: tuple[float, float, float] | None = None
    box_size: tuple[float, float, float] | None = None
    scoring_function: str = "vina"
    vina_command: str = DEFAULT_VINA_COMMAND
    vina_cpu: int = Field(default=1, ge=0)
    seed: int = 0
    spacing: float = Field(default=0.375, gt=0.0)
    energy_range: float = Field(default=3.0, ge=0.0)
    min_rmsd: float = Field(default=1.0, ge=0.0)
    run_id: str = ""
    protocol_metadata: DockingProtocolMetadata = Field(default_factory=DockingProtocolMetadata)
    engine_config: dict[str, Any] = Field(default_factory=dict)
    skip_existing: bool = True
    # Threshold AND cap, whichever binds first (§4). Off by default: `hit_cap=0` docks
    # everything, which is what a `vs` run wants.
    hit_threshold: float | None = None
    hit_cap: int = Field(default=0, ge=0)
    interactions: bool = False  # each chunk also finds its poses' interactions (`interaction_results`)
    # Off-target funnel: dock the other receptors only against this receptor's Top-N.
    selected_from_receptor_id: int | None = Field(default=None, ge=1)
    selected_top_n: int | None = Field(default=None, ge=1)
    selected_max_score: float | None = None


class RedockingJobParams(BaseModel):
    output_dir: str | None = None
    batch_size: int = Field(default=DEFAULT_DOCKING_BATCH_SIZE, ge=1)
    engine: str = "vina"
    preparation_engine: str = "ad4"
    requires_binding_site: bool = True
    complex_set_id: int | None = Field(default=None, ge=1)
    complex_ids: list[int] = Field(default_factory=list)
    purpose: str = "redocking"
    exhaustiveness: int = 8
    num_modes: int = 9
    box_center: tuple[float, float, float] | None = None
    box_size: tuple[float, float, float] | None = None
    scoring_function: str = "vina"
    vina_command: str = DEFAULT_VINA_COMMAND
    vina_cpu: int = Field(default=1, ge=0)
    seed: int = 0
    spacing: float = Field(default=0.375, gt=0.0)
    energy_range: float = Field(default=3.0, ge=0.0)
    min_rmsd: float = Field(default=1.0, ge=0.0)
    run_id: str = ""
    protocol_metadata: DockingProtocolMetadata = Field(default_factory=DockingProtocolMetadata)
    engine_config: dict[str, Any] = Field(default_factory=dict)
    skip_existing: bool = True


from amdockvs.docking.engines.programs import chunk_resources, get_docking_program


def iter_docking_batches(
    *,
    project_db,
    output_dir: str | Path,
    batch_size: int = DEFAULT_DOCKING_BATCH_SIZE,
    row_batch_size: int = DEFAULT_LIGAND_BATCH_SIZE,
    engine: str = "vina",
    ligand_set_id: int | None = None,
    receptor_set_id: int | None = None,
    ligand_filters: Mapping[str, Any] | None = None,
    receptor_filters: Mapping[str, Any] | None = None,
    exhaustiveness: int = 8,
    num_modes: int = 9,
    box_center: tuple[float, float, float] | None = None,
    box_size: tuple[float, float, float] | None = None,
    scoring_function: str = "vina",
    vina_command: str = DEFAULT_VINA_COMMAND,
    vina_cpu: int = 1,
    seed: int = 0,
    spacing: float = 0.375,
    energy_range: float = 3.0,
    min_rmsd: float = 1.0,
    run_id: str = "",
    protocol_metadata: Mapping[str, Any] | DockingProtocolMetadata | None = None,
    engine_config: Mapping[str, Any] | None = None,
    preparation_engine: str | None = None,
    skip_existing: bool = True,
    requires_ligand_preparation: bool = True,
    requires_receptor_preparation: bool = True,
    requires_binding_site: bool = True,
    selected_from_receptor_id: int | None = None,
    selected_top_n: int | None = None,
    selected_max_score: float | None = None,
    keep: Callable[[Mapping[str, Any]], bool] | None = None,
) -> Iterator[dict]:
    prep_engine = str(preparation_engine or get_docking_program(engine).preparation_engine)
    normalized_ligand_filters = dict(ligand_filters or {})
    normalized_receptor_filters = dict(receptor_filters or {})
    if requires_ligand_preparation:
        normalized_ligand_filters["prepared_engine"] = True
    if requires_receptor_preparation:
        normalized_receptor_filters["prepared_engine"] = True
    receptor_rows = list_entity_rows(
        project_db,
        entity_kind="receptor",
        engine=prep_engine,
        set_id=receptor_set_id,
        filters=normalized_receptor_filters,
        fields=_RECEPTOR_FIELDS,
    )
    if selected_from_receptor_id:
        receptor_rows = [row for row in receptor_rows if int(row.get("id") or 0) != int(selected_from_receptor_id)]
    # One target per active binding site, expanded before the files are written: a site that
    # carved out flexible side chains docks against its own rigid receptor. An explicit box
    # overrides the sites — it is one box for every receptor of the run, so one target each.
    explicit_box = box_center is not None and box_size is not None
    receptors = [with_input_files(project_db, target, inputs_dir(project_db))
                 for row in receptor_rows
                 # binding_site_id 0, not absent: that is what makes the expansion downstream a
                 # no-op, so the explicit box stays one target per receptor.
                 for target in ([{**row, "binding_site_id": 0}] if explicit_box else site_targets(row))]
    if not receptors:
        return
    # What each receptor would dock against now: a result counts as already docked only if it
    # was docked against the same (another box or a new preparation docks the pair again).
    input_keys = screening_input_keys(receptors, box_center=box_center, box_size=box_size, spacing=spacing,
                                      preparation_engine=prep_engine,
                                      requires_binding_site=requires_binding_site)

    # Lightweight "already computed" guard: skip pairs that already have results (default). A
    # forced re-dock docks them again, and their older results go now, so the two never mix.
    protocol_payload = (
        protocol_metadata.as_metrics_payload()
        if isinstance(protocol_metadata, DockingProtocolMetadata)
        else DockingProtocolMetadata.from_mapping(protocol_metadata).as_metrics_payload()
    )
    protocol_hash = str(protocol_payload.get("hash") or "").strip()
    # Resolved here, when the feed starts: the dependent job waits for the target's run.
    selection = (
        {"id__in_subquery": top_ligands_spec(
            receptor_id=int(selected_from_receptor_id), engine=engine,
            top_n=int(selected_top_n or 1), protocol_hash=protocol_hash or None, max_score=selected_max_score,
            ligand_scope=molecule_scope_spec(entity_kind="ligand", engine=prep_engine, set_id=ligand_set_id,
                                             filters=normalized_ligand_filters, order=()),
        )}
        if selected_from_receptor_id else {}
    )
    if run_id:
        # The plan lists every receptor of the run before its first result lands (the feed
        # docks receptor by receptor), so Results shows them all with the full ligand count.
        # ponytail: only the plan and its end state (`_supersede`) — Docked still counts
        # `docking_results` rows; the state only colors the Docked bar.
        run = docking_run_id(project_db, run_id=run_id, engine=engine, run_kind="screening",
                             protocol=protocol_payload)
        if not skip_existing:
            drop_redocked_pairs(
                project_db, docking_run_id=run, receptor_ids=[row.get("id") for row in receptors],
                ligand_scope=molecule_scope_spec(entity_kind="ligand", engine=prep_engine, set_id=ligand_set_id,
                                                 filters=normalized_ligand_filters, extra_filters=selection,
                                                 order=()),
                engine=engine, protocol_hash=protocol_hash,
            )
        # Docked counts inside the selection: each receptor starts from the ligands of this run
        # that other runs of the program had already docked — none, after a forced re-dock.
        def already_docked(target: Mapping[str, Any]) -> int:
            receptor_id, site_id = target_key(target)
            return count_entity_rows(
                project_db, entity_kind="ligand", engine=prep_engine, set_id=ligand_set_id,
                filters=normalized_ligand_filters, extra_filters={**selection, "id__in_subquery":
                    docked_ligands_spec(receptor_id=receptor_id, engine=engine, run_kind="screening",
                                        protocol_hash=protocol_hash or None, except_run=run,
                                        input_keys=input_keys.get((receptor_id, site_id), []),
                                        prep_family=prep_engine)},
            ) if protocol_hash else 0

        plan_targets(
            project_db,
            docking_run_id=run,
            receptors=[{"receptor_id": row.get("id"), "ligands_done": already_docked(row)}
                       for row in receptors],
            ligands_total=count_entity_rows(
                project_db, entity_kind="ligand", engine=prep_engine,
                set_id=ligand_set_id, filters=normalized_ligand_filters, extra_filters=selection,
            ),
            engine=engine,
        )

    def ligands_for(target: Mapping[str, Any]):
        """A fresh ligand stream per target (receptor and site), with the already-docked guard
        in the query.

        The skip used to be a set of every (receptor, ligand) pair already computed, held in
        memory for the whole job. Now the database answers it: `id NOT IN (docked for R)`.
        """
        receptor_id, site_id = target_key(target)
        extra_filters = dict(selection)
        if skip_existing:
            extra_filters["id__not_in_subquery"] = docked_ligands_spec(
                receptor_id=receptor_id,
                engine=engine,
                run_kind="screening",
                protocol_hash=protocol_hash or None,
                input_keys=input_keys.get((receptor_id, site_id), []),
                prep_family=prep_engine,
            )
        return with_input_bytes(project_db, iter_entity_rows(
            project_db,
            entity_kind="ligand",
            engine=prep_engine,
            set_id=ligand_set_id,
            filters=normalized_ligand_filters,
            extra_filters=extra_filters,
            # Descriptors travel with the row: they are what feeds LLE/BEI/SEI in the worker.
            fields=("id", "stored_payload_id", "current_payload_id", "prepared_payload_id",
                    "heavy_atom_count", "mw", "logp", "tpsa", "hbd", "hba"),
            order=("id",),
            batch_size=int(row_batch_size),
        ))

    yield from iter_docking_batches_from_rows(
        ligands=ligands_for,
        receptors=receptors,
        output_dir=output_dir,
        batch_size=batch_size,
        exhaustiveness=exhaustiveness,
        num_modes=num_modes,
        box_center=box_center,
        box_size=box_size,
        scoring_function=scoring_function,
        vina_cpu=vina_cpu,
        vina_command=vina_command,
        seed=seed,
        spacing=spacing,
        energy_range=energy_range,
        min_rmsd=min_rmsd,
        run_id=str(run_id or ""),
        protocol_metadata=protocol_payload,
        engine_config=engine_config,
        engine=engine,
        preparation_engine=prep_engine,
        requires_binding_site=requires_binding_site,
        keep=keep,
    )


def iter_redocking_batches(
    *,
    project_db,
    output_dir: str | Path,
    batch_size: int = DEFAULT_DOCKING_BATCH_SIZE,
    engine: str = "vina",
    preparation_engine: str | None = None,
    complex_set_id: int | None = None,
    complex_ids: list[int] | None = None,
    purpose: str = "redocking",
    exhaustiveness: int = 8,
    num_modes: int = 9,
    box_center: tuple[float, float, float] | None = None,
    box_size: tuple[float, float, float] | None = None,
    scoring_function: str = "vina",
    vina_command: str = DEFAULT_VINA_COMMAND,
    vina_cpu: int = 1,
    seed: int = 0,
    spacing: float = 0.375,
    energy_range: float = 3.0,
    min_rmsd: float = 1.0,
    run_id: str = "",
    protocol_metadata: Mapping[str, Any] | DockingProtocolMetadata | None = None,
    engine_config: Mapping[str, Any] | None = None,
    skip_existing: bool = True,
    requires_binding_site: bool = True,
) -> Iterator[dict]:
    complex_rows = list_complex_rows(
        project_db,
        set_id=complex_set_id,
        purpose=None if not str(purpose or "").strip() else str(purpose),
    )
    allowed_complex_ids = {int(value) for value in (complex_ids or []) if int(value) > 0}
    if allowed_complex_ids:
        complex_rows = [row for row in complex_rows if int(row.get("id") or 0) in allowed_complex_ids]
    if not complex_rows:
        return
    protocol_payload = (
        protocol_metadata.as_metrics_payload()
        if isinstance(protocol_metadata, DockingProtocolMetadata)
        else DockingProtocolMetadata.from_mapping(protocol_metadata).as_metrics_payload()
    )
    protocol_hash = str(protocol_payload.get("hash") or "").strip()
    method = dict(engine_config or {}).get("method")
    skip_pairs = (
        existing_result_pairs(
            project_db,
            engine=engine,
            run_kind="redocking",
            protocol_hash=protocol_hash or None,
        )
        if skip_existing
        else set()
    )
    molecule_ids: list[int] = []
    for row in complex_rows:
        receptor_id = int(row.get("receptor_molecule_id") or 0)
        ligand_id = int(row.get("ligand_molecule_id") or 0)
        if receptor_id > 0:
            molecule_ids.append(receptor_id)
        if ligand_id > 0:
            molecule_ids.append(ligand_id)
    prep_engine = str(preparation_engine or get_docking_program(engine).preparation_engine)
    resolved_output_dir = Path(output_dir).expanduser().resolve()
    resolved_output_dir.mkdir(parents=True, exist_ok=True)
    directory = inputs_dir(project_db)
    molecule_rows = get_molecule_rows_by_ids(project_db, molecule_ids, engine=prep_engine)
    ligand_ids = {int(row.get("ligand_molecule_id") or 0) for row in complex_rows}
    for row in with_input_bytes(project_db, [molecule_rows[i] for i in ligand_ids if i in molecule_rows]):
        molecule_rows[int(row["id"])] = row
    store = payload_store(project_db)
    normalized_batch_size = max(1, int(batch_size))
    batch: list[dict[str, Any]] = []
    for complex_row in complex_rows:
        complex_id = int(complex_row.get("id") or 0)
        receptor_row = molecule_rows.get(int(complex_row.get("receptor_molecule_id") or 0))
        ligand_row = molecule_rows.get(int(complex_row.get("ligand_molecule_id") or 0))
        if complex_id <= 0 or receptor_row is None or ligand_row is None:
            continue
        # A complex is one pose in one pocket: its first active site, not every one of them.
        receptor_row = site_targets(receptor_row)[0]
        effective_center, effective_size, effective_spacing = _complex_box(
            receptor_row, box_center=box_center, box_size=box_size, spacing=spacing, preparation_engine=prep_engine)
        input_key = docking_input_key(receptor_row, effective_center, effective_size, effective_spacing)
        if _already_redocked(skip_pairs, receptor_row, ligand_row, input_key):
            continue  # already docked for this engine, against these inputs — lightweight skip
        # The frozen snapshot captured at pair creation, not the molecules' live structures.
        reference_ligand_path, reference_receptor_path = (
            store.materialize(pid, directory) if pid else ""
            for pid in (complex_row.get("reference_ligand_payload_id"),
                        complex_row.get("reference_receptor_payload_id"))
        )
        if requires_binding_site and (len(effective_center) != 3 or len(effective_size) != 3):
            batch.append(
                build_failed_docking_pair(
                    ligand_row=ligand_row,
                    receptor_row=receptor_row,
                    complex_id=complex_id,
                    run_kind="redocking",
                    reason=(
                        f"Complex {complex_id} requires explicit box_center/box_size "
                        "or a stored receptor grid."
                    ),
                    input_key=input_key,
                )
            )
        else:
            try:
                pair = build_docking_pair(
                    ligand_row=ligand_row,
                    receptor_row=with_input_files(project_db, receptor_row, directory),
                    exhaustiveness=exhaustiveness,
                    num_modes=num_modes,
                    complex_id=complex_id,
                    run_kind="redocking",
                    box_center=effective_center,
                    box_size=effective_size,
                    spacing=effective_spacing,
                    reference_ligand_path=reference_ligand_path,
                    reference_receptor_path=reference_receptor_path,
                    input_key=input_key,
                )
                if len(effective_center) == 3 and excludes(method, pair["receptor_path"], effective_center, effective_size):
                    continue  # the complex's site does not fit the docking method
                batch.append(pair)
            except Exception as exc:
                batch.append(
                    build_failed_docking_pair(
                        ligand_row=ligand_row,
                        receptor_row=receptor_row,
                        complex_id=complex_id,
                        run_kind="redocking",
                        reason=str(exc),
                        input_key=input_key,
                    )
                )
        if len(batch) >= normalized_batch_size:
            report_name = f"batch_{(complex_id or len(batch)):06d}_{len(batch)}.json"
            yield {
                "pairs": list(batch),
                "engine": str(engine),
                "output_dir": str(resolved_output_dir),
                "box_center": [],
                "box_size": [],
                "scoring_function": str(scoring_function),
                "vina_command": str(vina_command or "vina"),
                "vina_cpu": int(vina_cpu),
                "seed": int(seed),
                "spacing": float(spacing),
                "energy_range": float(energy_range),
                "min_rmsd": float(min_rmsd),
                "run_id": str(run_id or ""),
                "protocol_metadata": protocol_payload,
                "engine_config": dict(engine_config or {}),
                **chunk_resources(engine, {**dict(engine_config or {}), "scoring_function": scoring_function}),
                "report_name": report_name,
            }
            batch = []
    if batch:
        yield {
            "pairs": list(batch),
            "engine": str(engine),
            "output_dir": str(resolved_output_dir),
            "box_center": [],
            "box_size": [],
            "scoring_function": str(scoring_function),
            "vina_command": str(vina_command or "vina"),
            "vina_cpu": int(vina_cpu),
            "seed": int(seed),
            "spacing": float(spacing),
            "energy_range": float(energy_range),
            "min_rmsd": float(min_rmsd),
            "run_id": str(run_id or ""),
            "protocol_metadata": protocol_payload,
            "engine_config": dict(engine_config or {}),
            **chunk_resources(engine, {**dict(engine_config or {}), "scoring_function": scoring_function}),
            "report_name": f"batch_tail_{len(batch)}.json",
        }


class DockingPairsInput(InputSource):
    """The pairs to dock, already batched by the feed: `iter_chunks` is the source and `iter_items`
    its pairs. `.filter()` predicates see one pair each.

    ponytail: the job's declared total comes from `count_pending_docking_pairs`, which knows no
    predicate, and an over-declared streaming job never completes. A job that filters here must
    declare no total (or count the kept pairs); no job filters yet.
    """

    def iter_items(self, params: dict[str, Any], config: dict[str, Any]) -> Iterator[dict[str, Any]]:
        for chunk in self.iter_chunks(params, config):
            yield from chunk["pairs"]

    def iter_chunks(
        self,
        params: Mapping[str, Any] | None = None,
        config: Mapping[str, Any] | None = None,
    ) -> Iterator[dict[str, Any]]:
        params_map = dict(params or {})
        config_map = dict(config or {})
        project_db = config_map.get("project_db")
        if project_db is None:
            raise ValueError("DockingPairsInput requires project_db in config.")
        output_dir = str(params_map.get("output_dir") or "").strip()
        if not output_dir:
            raise ValueError("DockingPairsInput requires output_dir in params.")
        box_center = list(params_map.get("box_center") or [])
        box_size = list(params_map.get("box_size") or [])
        if box_center and len(box_center) != 3:
            raise ValueError(
                "DockingPairsInput requires box_center to have three values when provided."
            )
        if box_size and len(box_size) != 3:
            raise ValueError(
                "DockingPairsInput requires box_size to have three values when provided."
            )
        yield from iter_docking_batches(
            project_db=project_db,
            output_dir=output_dir,
            batch_size=int(params_map.get("batch_size", self.batch_size)),
            row_batch_size=int(params_map.get("row_batch_size") or DEFAULT_LIGAND_BATCH_SIZE),
            engine=str(params_map.get("engine") or "vina"),
            preparation_engine=str(params_map.get("preparation_engine") or params_map.get("engine") or "ad4"),
            ligand_set_id=params_map.get("ligand_set_id"),
            receptor_set_id=params_map.get("receptor_set_id"),
            ligand_filters=dict(params_map.get("ligand_filters") or {}),
            receptor_filters=dict(params_map.get("receptor_filters") or {}),
            exhaustiveness=int(params_map.get("exhaustiveness", 8)),
            num_modes=int(params_map.get("num_modes", 9)),
            box_center=None if not box_center else tuple(float(value) for value in box_center),
            box_size=None if not box_size else tuple(float(value) for value in box_size),
            scoring_function=str(params_map.get("scoring_function") or "vina"),
            vina_command=str(params_map.get("vina_command") or "vina"),
            vina_cpu=int(params_map.get("vina_cpu", 1)),
            seed=int(params_map.get("seed", 0)),
            spacing=float(params_map.get("spacing", 0.375)),
            energy_range=float(params_map.get("energy_range", 3.0)),
            min_rmsd=float(params_map.get("min_rmsd", 1.0)),
            run_id=str(params_map.get("run_id") or ""),
            protocol_metadata=dict(params_map.get("protocol_metadata") or {}),
            engine_config=dict(params_map.get("engine_config") or {}),
            skip_existing=bool(params_map.get("skip_existing", True)),
            requires_ligand_preparation=bool(params_map.get("requires_ligand_preparation", True)),
            requires_receptor_preparation=bool(params_map.get("requires_receptor_preparation", True)),
            requires_binding_site=bool(params_map.get("requires_binding_site", True)),
            selected_from_receptor_id=params_map.get("selected_from_receptor_id"),
            selected_top_n=params_map.get("selected_top_n"),
            selected_max_score=params_map.get("selected_max_score"),
            keep=(lambda pair: all(test(pair) for test in self.predicates)) if self.predicates else None,
        )


def pairs_label(payload: dict) -> str:
    """What a chunk of pairs goes by in the monitor: `vina-R1-L7`, and how many more travel with it."""
    pairs = payload.get("pairs") or [{}]
    name = f"{payload.get('engine')}-R{pairs[0].get('receptor_id')}-L{pairs[0].get('ligand_id')}"
    return name if len(pairs) == 1 else f"{name} +{len(pairs) - 1}"


def _waits_for_program(params: dict) -> bool:
    """Whether the tasks of these params only start a program and wait for it, telling the engine
    of it: the engines that are programs. An engine registered from outside may dock in the
    process itself, which would hold the GIL of the app: only the built-in programs go on a thread."""
    return str(params.get("engine") or "vina") in {"vina", "qvina", "gnina", "adgpu", "unidock"}


def _supersede(params: dict, config: dict) -> None:
    """When a run ends, however it ends: what it stored replaces the older rows of the same
    pairs. A forced re-dock docks every pair again; one with skip_existing docks again only the
    pairs whose inputs changed (another box, a new preparation), and their stale rows go too.
    A pair it did not get to (canceled, failed) keeps the result it had.

    Any run with a plan also leaves its end state there, so Results shows a stopped run."""
    project_db = config.get("project_db")
    if project_db is None:
        return
    run_id = str(params.get("run_id") or "")
    supersede_results(project_db, run_id=run_id)
    if run_id:
        run = find_docking_run(
            project_db, run_id=run_id, engine=str(params.get("engine") or "vina"), run_kind="screening",
            protocol_hash=str(DockingProtocolMetadata.from_mapping(params.get("protocol_metadata")).hash or ""),
        )
        status = config.get("terminal_status")
        if status in (TargetState.FAILED, TargetState.CANCELED):
            stop_run(project_db, docking_run_id=run, state=status)
        elif status == "completed":
            finish_run(project_db, docking_run_id=run)


class DockingJobSpec(JobSpec):
    name = "amdock_docking_job"
    task_label = pairs_label
    on_thread = staticmethod(_waits_for_program)
    task_name = "amdock_run_vina_docking_batch"
    description = "Run a registered docking engine for receptor-ligand pairs."
    params_model = DockingJobParams
    executor = "compute"
    supported_executors = AMDOCKVS_OFFLOADABLE_EXECUTORS
    # One node per step of `dock_with_interactions`; a pose in both is stored once.
    result_handler_factory = staticmethod(
        strata_graph_handler(
            nodes=(
                {"name": "docking_results", "model": DockingResultRecord},
                {"name": "interaction_results", "model": InteractionsResult},
            )
        )
    )
    # Batch result rows per flush: flush_every=1 with the sink's >=1 MiB payload budget triggers
    # the framework's "small costly flushes" guardrail. Result rows are tiny and docking is slow
    # per pair, so 25 stays timely while avoiding the tiny-flush amplification.
    output_flush_every = 25
    store_results = False
    required = ()
    produces = ()

    run_chunk = dock_with_interactions
    run_chunks = staticmethod(dock_together)
    finalize = staticmethod(_supersede)

    @staticmethod
    def build_chunks(params: dict, config: dict | None = None) -> Iterator[dict]:
        parsed = DockingJobParams(**params)
        output_dir = resolve_docking_output_dir(params, config)
        enriched_params = dict(params)
        enriched_params["output_dir"] = str(output_dir)
        project_db = (config or {}).get("project_db")
        for chunk in _with_docking_run(DockingPairsInput(batch_size=parsed.batch_size, item_key="pairs").iter_chunks(
            params=enriched_params,
            config=config or {},
        ), project_db, "screening"):
            # The cap half of the gate: the feed stops handing out work once the run has
            # written its quota. ponytail: checked between chunks against the committed rows,
            # so chunks already in flight can overshoot by their own row count — it bounds the
            # campaign, the exact ceiling is the ingest gate (amdockvs.screening.materialize).
            if parsed.hit_cap and project_db is not None:
                written = count_docking_results(
                    project_db, run_id=parsed.run_id, score_lte=parsed.hit_threshold
                )
                if written >= int(parsed.hit_cap):
                    break
            if parsed.hit_threshold is not None:
                chunk["hit_threshold"] = float(parsed.hit_threshold)
            chunk["interactions"] = parsed.interactions
            yield _transport_docking_chunk(chunk)


DockingVinaJobSpec = DockingJobSpec  # Backward-compatible import name.
docking_job = DockingJobSpec.to_job_definition()


class RedockingJobSpec(JobSpec):
    name = "amdock_redocking_job"
    task_label = pairs_label
    on_thread = staticmethod(_waits_for_program)
    task_name = "amdock_run_vina_redocking_batch"
    description = "Run a registered docking engine for explicit complex receptor-ligand pairs."
    params_model = RedockingJobParams
    executor = "compute"
    supported_executors = AMDOCKVS_OFFLOADABLE_EXECUTORS
    result_handler_factory = staticmethod(strata_table_handler(model=DockingResultRecord))
    # Batch result rows per flush: flush_every=1 with the sink's >=1 MiB payload budget triggers
    # the framework's "small costly flushes" guardrail. Result rows are tiny and docking is slow
    # per pair, so 25 stays timely while avoiding the tiny-flush amplification.
    output_flush_every = 25
    store_results = False
    required = ()
    produces = ()

    run_chunk = staticmethod(dock_pairs)
    run_chunks = staticmethod(dock_together)
    finalize = staticmethod(_supersede)

    @staticmethod
    def build_chunks(params: dict, config: dict | None = None) -> Iterator[dict]:
        parsed = RedockingJobParams(**params)
        config_map = dict(config or {})
        project_db = config_map.get("project_db")
        if project_db is None:
            raise ValueError("RedockingJobSpec requires project_db in config.")
        output_dir = resolve_docking_output_dir(params, config)
        for chunk in _with_docking_run(iter_redocking_batches(
            project_db=project_db,
            output_dir=output_dir,
            batch_size=parsed.batch_size,
            engine=str(parsed.engine or "vina"),
            preparation_engine=parsed.preparation_engine,
            complex_set_id=parsed.complex_set_id,
            complex_ids=list(parsed.complex_ids or []),
            purpose=parsed.purpose,
            exhaustiveness=parsed.exhaustiveness,
            num_modes=parsed.num_modes,
            box_center=parsed.box_center,
            box_size=parsed.box_size,
            scoring_function=parsed.scoring_function,
            vina_command=parsed.vina_command,
            vina_cpu=parsed.vina_cpu,
            seed=parsed.seed,
            spacing=parsed.spacing,
            energy_range=parsed.energy_range,
            min_rmsd=parsed.min_rmsd,
            run_id=parsed.run_id,
            protocol_metadata=parsed.protocol_metadata,
            engine_config=parsed.engine_config,
            skip_existing=parsed.skip_existing,
            requires_binding_site=parsed.requires_binding_site,
        ), project_db, "redocking"):
            yield _transport_docking_chunk(chunk)


RedockingVinaJobSpec = RedockingJobSpec  # Backward-compatible import name.
redocking_job = RedockingJobSpec.to_job_definition()
