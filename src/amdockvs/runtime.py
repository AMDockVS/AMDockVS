from __future__ import annotations

import inspect
import os
import time
import weakref
from datetime import datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any, Iterable, Optional
from uuid import UUID, uuid4

from ms_flow.api import resolve_project_store
from ms_flow.runtime import AppRuntime
from ms_flow.table_reads import readers

from amdockvs.core.constants import (
    AMDOCKVS_APP_ID,
    AMDOCKVS_APP_NAME,
    AMDOCKVS_SCOPE_ID,
    RESOURCE_DOCKING_RESULTS,
    RESOURCE_QSAR_MODELS,
    TABLE_QSAR_MODELS,
)
from amdockvs.manifest import AMDOCKVS_PROJECT_RESOURCES
from amdockvs.core.configuration import (
    MAX_2D_PREVIEW_HEAVY_ATOMS,
    MAX_2D_PREVIEW_HEAVY_ATOMS_PATH,
    create_amdock_configuration,
    create_contact_map_configuration,
)
import amdockvs.models  # noqa: F401  # Ensure SQLModel metadata is registered before project DB setup.
from amdockvs.core.jobs import STATUS as JOB_STATUS
from amdockvs.core.jobs import configs as job_configs
from amdockvs.core.job_titles import job_title
from amdockvs.core.jobs import jobs_setup, reads_setup
from amdockvs.core.paths import set_default_project_root
from amdockvs.project.summaries import JobStatus, ProjectSummary
from amdockvs.molecules.storage import general_ligand_count

if TYPE_CHECKING:
    from amdockvs.chemistry.api import ChemistryAPI
    from amdockvs.complexes.api import ComplexAPI
    from amdockvs.docking.api import DockingAPI
    from amdockvs.io.api import LoaderAPI
    from amdockvs.molecules.api import MoleculeAPI
    from amdockvs.qsar.api import QSARAPI
    from amdockvs.binding_sites.api import BindingSiteAPI
    from amdockvs.integrations.api import ToolAPI

KNOWN_JOB_STATUSES = ("pending", "running", "completed", "failed", "canceled")
TERMINAL_JOB_STATUSES = {"completed", "failed", "canceled"}
NON_TERMINAL_JOB_STATUSES = tuple(s for s in KNOWN_JOB_STATUSES if s not in TERMINAL_JOB_STATUSES)

_LEGACY_FILTER_DESCRIPTOR_JOBS = {
    "amdockvs.qsar.jobs:calculate_molecule_descriptors_job.engine",
    "amdockvs.qsar.jobs:calculate_molecule_alerts_job.engine",
}


def _is_legacy_filter_job(origin) -> bool:
    name = origin.get("job")
    params = origin.get("params") or {}
    if name == "amdockvs.molecules.filter_jobs:preview_molecule_filter_job.engine":
        # A partial SQLite preview cannot accept IPC shards.
        return params.get("containers") is None or not params.get("ipc_results")
    return (
        name in _LEGACY_FILTER_DESCRIPTOR_JOBS
        and bool(params.get("filter_properties"))
    )

# Pipeline dependency graph by job category. A newly submitted job auto-waits for every
# active (non-terminal) job of its prerequisite categories, so a whole pipeline can be queued
# up-front (import -> 3D -> prepare -> docking) and chains itself unattended. Coarse on purpose:
# over-waiting a little is safe; a job never starts before its inputs are ready.
# (substring, category) — task_type == job definition name, matched case-insensitively.
_JOB_CATEGORY_RULES = (
    ("chemistry", "chemistry"),   # standardize/protonate/3D/minimize/conformers (ligand+receptor)
    ("prepare_", "prepare"),
    ("descriptor", "descriptors"),
    ("docking", "docking"),       # also matches redocking
    ("_dock_", "docking"),         # amdock_dock_rows_campaign / future explicit dock_* jobs
    ("load_", "import"),
    ("shard_ligands", "import"),
    ("import_project_ligands", "import"),
    ("export_ligands", "export"),  # reads the ligands: after what writes them
    ("materialize", "import"),
)
_JOB_PREREQS = {
    "import": (),
    "export": ("import", "chemistry", "descriptors", "prepare"),
    "chemistry": ("import",),
    "descriptors": ("import", "chemistry"),
    "prepare": ("import", "chemistry"),
    "docking": ("import", "chemistry", "prepare"),
}


_ENDED = ("completed", "completed_with_errors", "failed", "canceled")  # ms_flow's terminal states

def _job_side(name: str) -> Optional[str]:
    """"ligand" / "receptor" when the job's name says which molecules it works on, None: both
    (docking, a generic import). Prepare receptors does not wait for a ligand 3D job."""
    lowered = str(name or "").lower()
    sides = [side for side in ("ligand", "receptor") if side in lowered]
    return sides[0] if len(sides) == 1 else None


def _job_category(name: str) -> Optional[str]:
    lowered = str(name or "").lower()
    for substring, category in _JOB_CATEGORY_RULES:
        if substring in lowered:
            return category
    return None


class AMDockVSRuntime(AppRuntime):
    """Public AMDockVS runtime on top of the stable MolSuite API."""

    def __init__(self, *, read_host: str | None = None):
        """`read_host`: where the tables' pages and counts are read (see `ms_flow.Workspace`). The
        window asks for `process`, so a running job does not slow its tables; a script has none."""
        super().__init__(
            app_id=AMDOCKVS_APP_ID,
            logger_name=AMDOCKVS_APP_ID,
            project_resources=AMDOCKVS_PROJECT_RESOURCES,
            # The engine runs in ms_flow's child, off the GUI thread's GIL: inline, a fast job keeps
            # this process's GIL busy (16 threads: -30 % throughput, 60 stalls >= 100 ms a minute and a
            # half). Inline only where there is no child (Windows) or to diagnose
            # (MSFLOW_ENGINE_HOST=inline; tests: `inline_engine`).
            engine_host=os.environ.get("MSFLOW_ENGINE_HOST") or ("process" if os.name == "posix" else "inline"),
            read_host=read_host,
        )
        # A host kept with no environment named is given the one of this app.
        self.workspace.host_env = self._host_env
        # What the jobs read of the project, said in the process that runs them.
        self.workspace.jobs_setup = jobs_setup
        self.workspace.reads_setup = reads_setup  # in the process of the reads, if any
        # What the jobs sent to each cluster's queue ask of it instead of what its executor asks
        # (CPUs, time...), for this session: set by the "Queue resources" of any tool.
        self.queue_asks: dict[str, dict] = {}
        amdock_configuration = create_amdock_configuration()
        self._migrate_legacy_app_settings(amdock_configuration)
        self._configuration_sources = [
            self.workspace.settings_manager,
            amdock_configuration,
            create_contact_map_configuration(),
        ]
        self._loader_api: LoaderAPI | None = None
        # job_id -> (count() -> (done, total), unit): what the monitor shows besides chunks.
        self._job_items: dict[str, tuple] = {}
        # job_id -> what the monitor and the notices call it, titled when it is submitted.
        self._job_titles: dict[str, str] = {}
        self.interactive_docking_jobs: set[str] = set()
        self._molecule_api: MoleculeAPI | None = None
        self._complex_api: ComplexAPI | None = None
        self._chemistry_api: ChemistryAPI | None = None
        self._qsar_api: QSARAPI | None = None
        self._docking_api: DockingAPI | None = None
        self._binding_sites_api: BindingSiteAPI | None = None
        self._tools_api: ToolAPI | None = None

    def _host_env(self, address: str, busy=None, on_line=None) -> str:
        from amdockvs.integrations.hosts import prepare_host

        def say(line: str) -> None:
            self.logger.info(line)
            if on_line is not None:
                on_line(line)

        return prepare_host(address, say, self, busy)

    def _migrate_legacy_app_settings(self, configuration) -> None:
        """Move first-generation flat settings into AMDock's TOML provider once."""
        manager = self.workspace.settings_manager
        legacy_values = manager.settings.applications.get(AMDOCKVS_APP_ID, {})
        if MAX_2D_PREVIEW_HEAVY_ATOMS not in legacy_values:
            return
        try:
            current_source = configuration.get_source(MAX_2D_PREVIEW_HEAVY_ATOMS_PATH)
            can_migrate = current_source != "project" if manager.has_project else current_source == "default"
            if can_migrate:
                configuration.set_value(
                    MAX_2D_PREVIEW_HEAVY_ATOMS_PATH,
                    legacy_values[MAX_2D_PREVIEW_HEAVY_ATOMS],
                )
        except (TypeError, ValueError) as exc:
            self.logger.warning("Ignoring invalid legacy AMDock configuration: %s", exc)
        finally:
            manager.remove_app_settings(AMDOCKVS_APP_ID)

    @property
    def loader(self) -> LoaderAPI:
        if self._loader_api is None:
            from amdockvs.io.api import LoaderAPI

            self._loader_api = LoaderAPI(self)
        return self._loader_api

    @property
    def molecules(self) -> MoleculeAPI:
        if self._molecule_api is None:
            from amdockvs.molecules.api import MoleculeAPI

            self._molecule_api = MoleculeAPI(self)
        return self._molecule_api

    @property
    def chemistry(self) -> ChemistryAPI:
        if self._chemistry_api is None:
            from amdockvs.chemistry.api import ChemistryAPI

            self._chemistry_api = ChemistryAPI(self)
        return self._chemistry_api

    @property
    def complexes(self) -> ComplexAPI:
        if self._complex_api is None:
            from amdockvs.complexes.api import ComplexAPI

            self._complex_api = ComplexAPI(self)
        return self._complex_api

    @property
    def qsar(self) -> QSARAPI:
        if self._qsar_api is None:
            from amdockvs.qsar.api import QSARAPI

            self._qsar_api = QSARAPI(self)
        return self._qsar_api

    @property
    def docking(self) -> DockingAPI:
        if self._docking_api is None:
            from amdockvs.docking.api import DockingAPI

            self._docking_api = DockingAPI(self)
        return self._docking_api

    @property
    def binding_sites(self) -> BindingSiteAPI:
        if self._binding_sites_api is None:
            from amdockvs.binding_sites.api import BindingSiteAPI

            self._binding_sites_api = BindingSiteAPI(self)
        return self._binding_sites_api

    @property
    def tools(self) -> ToolAPI:
        """Optional external programs managed by AMDockVS."""
        if self._tools_api is None:
            from amdockvs.integrations.api import ToolAPI

            self._tools_api = ToolAPI(self)
        return self._tools_api

    @property
    def diversity(self):
        if getattr(self, "_diversity_api", None) is None:
            from amdockvs.diversity.api import DiversityAPI

            self._diversity_api = DiversityAPI(self)
        return self._diversity_api

    def configuration_sources(self) -> tuple[object, ...]:
        return tuple(self._configuration_sources)

    @property
    def amdock_configuration(self):
        return next(item for item in self._configuration_sources if item.config_id == "amdockvs")

    @property
    def contact_map_configuration(self):
        return next(item for item in self._configuration_sources if item.config_id == "ms_contactmap")

    def list_projects(self, page: int = 1, items_per_page: int = 20) -> list[ProjectSummary]:
        projects = self.project_catalog.list_projects(page=page, items_per_page=items_per_page)
        return [self._project_summary_from_project(project) for project in projects]

    def create_project(
        self,
        name: str,
        folder: Path | str,
        description: str = "",
        tags: list[str] | None = None,
        extra_dirs: list[str] | None = None,
        storage_mode: str = "strata",
    ) -> ProjectSummary:
        if storage_mode != "strata":
            raise ValueError("AMDockVS projects require Strata storage.")
        context = self.workspace.create_project(
            name=name,
            folder=folder,
            description=description,
            tags=tags,
            scope=AMDOCKVS_SCOPE_ID,
            activate=True,
            extra_dirs=extra_dirs,
            storage_mode="strata",
        )
        self.on_project_activated(context)
        return self._project_summary_from_context(context)

    def open_project(
        self,
        project_id: UUID | str,
        extra_dirs: list[str] | None = None,
        storage_mode: str = "strata",
    ) -> ProjectSummary:
        if storage_mode != "strata":
            raise ValueError("AMDockVS projects require Strata storage.")
        self._validate_project_app_id(project_id)
        context = self.workspace.open_project(project_id, extra_dirs=extra_dirs, storage_mode="strata")
        self.on_project_activated(context)
        return self._project_summary_from_context(context)

    def create_or_open_project(
        self,
        name: str,
        folder: Path | str,
        description: str = "",
        tags: list[str] | None = None,
        extra_dirs: list[str] | None = None,
        storage_mode: str = "strata",
    ) -> ProjectSummary:
        if storage_mode != "strata":
            raise ValueError("AMDockVS projects require Strata storage.")
        context = self.workspace.create_or_open_project(
            name=name,
            folder=folder,
            description=description,
            tags=tags,
            scope=AMDOCKVS_SCOPE_ID,
            activate=True,
            extra_dirs=extra_dirs,
            storage_mode="strata",
        )
        self.on_project_activated(context)
        return self._project_summary_from_context(context)

    def general_ligand_count(self) -> int:
        """How many screening ligands are rows here — what the importer asks before offering
        to shard, since the two libraries cannot coexist."""
        self._require_active_project()
        return general_ligand_count(self.workspace.project_db)

    def get_active_project(self) -> ProjectSummary:
        return self._project_summary_from_context(self._require_active_project())

    def get_project_paths(self) -> dict[str, Path]:
        context = self._require_active_project()
        return {
            "project_root": Path(context.path).expanduser().resolve(),
            "docking_results_dir": self.get_project_resource_path(RESOURCE_DOCKING_RESULTS),
            "qsar_models_dir": self.get_project_resource_path(RESOURCE_QSAR_MODELS),
        }

    def on_project_activated(self, context):
        from amdockvs.project.storage import open_strata_storage

        self._check_qsar_models_schema()
        try:
            open_strata_storage(self.workspace.project_db)
        except ValueError:
            self.close_project()
            raise
        # the tables of this project read off this process (see `read_data`)
        readers[resolve_project_store(self.workspace.project_db)] = weakref.WeakMethod(self.read_data)
        set_default_project_root(Path(context.path).expanduser().resolve())
        for configuration in self._configuration_sources:
            if hasattr(configuration, "set_project_root"):
                configuration.set_project_root(context.path)
        self._migrate_legacy_app_settings(self.amdock_configuration)

    def _check_qsar_models_schema(self) -> None:
        columns = self.workspace.project_db.table_columns(TABLE_QSAR_MODELS)
        if columns and "task" not in columns:
            self.close_project()
            raise ValueError("The project's QSAR registry uses an older format. Open it with its original AMDockVS version.")

    def close_project(self):
        super().close_project()
        set_default_project_root(None)  # a runtime-less app_config() must not read a closed project
        for configuration in self._configuration_sources:
            if hasattr(configuration, "set_project_root"):
                configuration.set_project_root(None)

    def check_storage(self) -> tuple[str, str, str]:
        """(level, title, text) of a fast check of the project's stored bytes."""
        self._require_active_project()
        return self.read(_check_storage)

    def library_changes(self) -> list[tuple[str, str, str]]:
        """(level, title, text) for each library this project took data from that changed or is
        gone since; each change is told once."""
        self._require_active_project()
        return self.read(_library_changes)

    def compact_storage_if_due(self) -> dict | None:
        """Once no job is active, release the structures no row uses and fold the containers; the
        stats, or None when nothing was due."""
        from amdockvs.project.storage import compact_if_idle

        self._require_active_project()
        return compact_if_idle(
            self.workspace.project_db, busy=bool(self.list_jobs(statuses=NON_TERMINAL_JOB_STATUSES))
        )

    def release_emptied_files(self) -> int:
        """Delete the files that finished jobs left empty; nothing while a job is active."""
        from amdockvs.project.storage import release_emptied_files

        self._require_active_project()
        return release_emptied_files(
            self.workspace.project_db, busy=bool(self.list_jobs(statuses=NON_TERMINAL_JOB_STATUSES))
        )

    def repair_storage(self):
        """Clear the stored bytes' leftovers (see `check_storage`); refused while a job is active."""
        from amdockvs.project.storage import repair_if_idle

        self._require_active_project()
        return repair_if_idle(
            self.workspace.project_db, busy=bool(self.list_jobs(statuses=NON_TERMINAL_JOB_STATUSES))
        )

    def repack_molecules(self) -> int:
        """The molecule collections rewritten without their deleted molecules
        (`StrataMoleculeStore.repack`); how many rows went. Refused while a job is active: it
        changes the molecules' physical ids under whatever reads them."""
        from amdockvs.project.strata_store import StrataMoleculeStore

        self._require_active_project()
        if self.list_jobs(statuses=NON_TERMINAL_JOB_STATUSES):
            raise RuntimeError("Jobs are running; repack the molecules once they end.")
        return sum(StrataMoleculeStore(self.workspace.project_db).repack().values())

    def merge_containers(self) -> int:
        """The project's small containers (and those with retired shards) merged into few, role by
        role, their shards copied as bytes; how many went. Refused while a job is
        active: a merge changes shard ids under whatever reads them."""
        from ms_flow.strata import Table

        self._require_active_project()
        if self.list_jobs(statuses=NON_TERMINAL_JOB_STATUSES):
            raise RuntimeError("Jobs are running; merge the containers once they end.")
        return Table.merge_files(self.workspace.project_db)

    def queue_copies(self) -> dict[str, dict[str, int]]:
        """By executor, the project's containers only on its queue and those here with a copy there."""
        from ms_flow import locations

        self._require_active_project()
        return locations.copies(self.workspace.project_db)

    def bring_from(self, executor: str) -> list[int]:
        """Every container the project has only on the queue `executor`, brought here as far as it is
        made; the catalog ids brought. The executor must be active."""
        from ms_flow.query import db_rows

        self._require_active_project()
        rows = db_rows(self.workspace.project_db, "ms_containers", fields=("id",),
                       filters={"location": str(executor)})
        ids = [int(row["id"]) for row in rows]
        return self.workspace.bring_there(str(executor), ids) if ids else []

    def clean_host(self, executor: str, *, dry: bool = False, confirm: bool = False) -> list[dict]:
        """The copies on the queue `executor` that have the same copy here removed there; with
        `confirm` the others too; with `dry` only said. The executor must be active."""
        self._require_active_project()
        return self.workspace.clean_host(str(executor), dry=dry, confirm=confirm)

    def clear_transport(self) -> int:
        """Delete the files campaigns of rows packed for a queue (see `clear_transport`); the bytes
        freed. Refused while a job is active or interrupted: a campaign going on there needs them."""
        from amdockvs.docking.campaign import clear_transport

        self._require_active_project()
        if any(not str(job.status).startswith(("completed", "failed", "canceled")) for job in self.workspace.jobs()):
            raise RuntimeError("Jobs are running; clear the queue files once they end.")
        return clear_transport(self.workspace.project_db)

    def create_monitor_bridge(self, *, poll_ms: int | None = None, max_recent_jobs: int | None = None):
        from ms_components.ms_monitor import MolSuiteMonitorBridge

        # Defaults live in the component's MonitorConfig, nested in AMDock's config so
        # the user can persist overrides in AMDock's file; explicit args still win.
        monitor_cfg = self.amdock_configuration.get_value("monitor")
        # An ms_components without `measure` or `title` shows chunks alone, under the job's name.
        # ponytail: drop the check once pyproject requires a release that has both.
        accepted = inspect.signature(MolSuiteMonitorBridge.__init__).parameters
        extra = {key: hook for key, hook in (("measure", self.measure_job), ("title", self.job_title))
                 if key in accepted}
        return MolSuiteMonitorBridge(
            workspace=self.workspace,
            poll_ms=monitor_cfg.poll_ms if poll_ms is None else poll_ms,
            max_recent_jobs=monitor_cfg.max_recent_jobs if max_recent_jobs is None else max_recent_jobs,
            resume=self.resume_job,
            destinations=lambda job_id: [name for name, _label in self.job_destinations(job_id)],
            **extra,
        )

    def track_job_items(self, job_id: str, count, *, unit: str, estimate_from_items: bool = False) -> None:
        """Say what a job's chunks hold, for the monitor: `count() -> (done, total)` in `unit`.

        Kept for this session only; a job of an earlier one shows its chunks alone.
        """
        self._job_items[str(job_id)] = (count, str(unit), estimate_from_items)

    def track_chunk_items(self, job_id: str, total: int, per_chunk: int, *, unit: str) -> None:
        """`track_job_items` for a job whose chunks hold `per_chunk` items each, the last one
        fewer: read from the engine's own count, so the monitor's poll touches no database."""
        engine = self.workspace.engine

        def count():
            done = engine.status(self._engine_ids()[str(job_id)]).chunks_done
            return min(done * per_chunk, total), total

        self.track_job_items(job_id, count, unit=unit)

    def job_title(self, job_id: str, name: str) -> str:
        """The monitor's `title`: "Docking · gnina (CNN)" for `amdock_docking_job`. A job of an
        earlier session is titled from the params the journal kept of it."""
        title = self._job_titles.get(str(job_id))
        if title is None:
            try:
                params = self.workspace.origin(str(job_id)).get("params")
            except Exception:  # noqa: BLE001 - not on record: its kind alone
                params = None
            title = self._job_titles[str(job_id)] = job_title(name, params)
        return title

    def measure_job(self, job_id: str) -> dict | None:
        """The monitor's `measure`: called on its polling thread, so `count` only reads."""
        tracked = self._job_items.get(str(job_id))
        if tracked is None:
            return None
        count, unit, estimate_from_items = tracked
        done, total = count()
        return {"done": int(done), "total": int(total or 0), "unit": unit,
                **({"estimate_from_items": True} if estimate_from_items else {})}

    @property
    def workflow(self):
        """The single active workflow (a WorkflowRunner). Panels add steps to this shared
        instance via runtime.workflow.add_step(...); it persists for the session."""
        if getattr(self, "_workflow", None) is None:
            from amdockvs.workflows.orchestrator import WorkflowRunner

            self._workflow = WorkflowRunner(self)
        return self._workflow

    def set_forced_dependencies(self, job_ids: Optional[list[str]]) -> None:
        """Workflow channel: ids the NEXT submit_job call(s) must also depend on. Lets the
        orchestrator inject same-category serialization that the category auto-deps don't cover,
        without every submit API needing a depends_on parameter. Cleared by passing None."""
        self._forced_dependencies = list(job_ids) if job_ids else None

    def submit_job(
        self,
        job,
        *,
        params: Any = None,
        executor_name: Optional[str] = None,
        cpu_required: Optional[int] = None,
        max_job_cpu: Optional[int] = None,
        max_inflight_tasks: Optional[int] = None,
        grow_window: bool = True,
        total_chunks: Optional[int] = None,
        depends_on: Optional[list[str]] = None,
        priority: int = 0,
        auto_depends: bool = True,
        queue_behind: Optional[str] = None,
        autobatch: int = 0,
        progress: bool | None = None,
    ) -> str:
        """Submit a job, auto-waiting for active prerequisite jobs by default.

        `autobatch` (a number of chunks) lets the executor size its tasks: they start at that
        many of the job's chunks, never fewer than one, and grow while bigger ones pay (see
        `ms_flow.Engine.submit`). Its chunks then run through the job's `run_chunks`; an
        executor that takes one chunk to a task runs them one by one.

        `queue_behind` names a lane (e.g. "docking"): the job goes a priority level below every
        active job of that lane on the same executor, so long jobs of a kind run one after the
        other, each on what the ones before it leave free, instead of sharing the machine.

        With auto_depends=True (default) the job is held until every active job of its
        prerequisite categories finishes, so a deferred pipeline can be queued at once.
        Pass auto_depends=False to submit immediately regardless of running jobs.
        Returns the key of the job in the project's journal, which is its id everywhere here.
        """
        self._require_active_project()
        depends_on = list(depends_on or [])
        depends_on += [job_id for job_id in getattr(self, "_forced_dependencies", None) or () if job_id not in depends_on]
        if auto_depends:
            depends_on = self.resolve_job_dependencies(job, depends_on) or []
        workspace = self.workspace
        job_config = self._job_config()
        job_params = job.validate_params(params)
        total = total_chunks if total_chunks is not None else job.count_chunks(job_params, config=job_config)
        job_id = uuid4().hex
        engine_ids = self._engine_ids()
        executor = self._run_on(job, executor_name)
        if queue_behind:
            priority += self._behind(queue_behind, executor)
        task_batch = job.task_batch_options(executor, max_inflight_tasks)
        if not task_batch and autobatch and job.run_chunks is not None and executor != "thread":
            task_batch = {"batch": 1, "batched": True, "autobatch": int(autobatch)}
        engine_ids[job_id] = workspace.submit(
            job.engine,
            job_params,
            key=job_id,
            executor=executor,
            **self._asks(executor),
            # A job that ended in an earlier session has nothing left to wait for.
            after=[engine_ids[dep] for dep in depends_on if dep in engine_ids],
            total=total,
            cpu=cpu_required,
            window=max_inflight_tasks,
            **({} if grow_window else {"grow_window": False}),  # ms_flow's default window, never grown
            max_cpu=max_job_cpu,
            priority=priority,
            **({} if progress is None else {"progress": progress}),
            **({"thread": True} if job.on_thread is not None and job.on_thread(job_params) else {}),
            **({} if self._far_ok(job) else {"here": True}),  # on a Ray of other machines too: tasks stay here
            **task_batch,
        )
        if queue_behind:
            self._lanes()[job_id] = (queue_behind, executor, priority)
        self._job_titles[job_id] = job_title(str(getattr(job, "name", "") or ""), job_params)
        if job.name == "amdock_docking_job" and job_params.get("result_segment"):
            self.interactive_docking_jobs.add(job_id)
        # Single funnel for "a job just started" UI feedback (the main window plugs a toast in
        # here). May fire from a worker thread, so the hook must be thread-safe (a Qt signal).
        hook = getattr(self, "on_job_submitted", None)
        if hook is not None:
            try:
                hook(self._job_titles[job_id], job_id)
            except Exception:  # noqa: BLE001 - feedback must never break a submit
                pass
        return job_id

    def is_queue(self, executor_name: Optional[str]) -> bool:
        """Whether `executor_name` is a cluster's queue: what goes there is a campaign."""
        executor = self.workspace.settings_manager.settings.executors.get(str(executor_name or ""))
        return executor is not None and executor.kind == "queue"

    def submit_campaign(self, job, *, params: Any, executor_name: str, priority: int = 0) -> str:
        """Submit an `ms_flow.campaign` to the queue `executor_name`; its key in the journal is
        its identity, so the same campaign submitted again is the job that already follows it.

        ponytail: its elements are made now, from what the project has now: it waits for no job.
        """
        self._require_active_project()
        self._job_config()  # what its source and writer read of the project
        engine_id = self.workspace.submit(job, params, executor=executor_name, priority=priority,
                                          **self._asks(executor_name))
        job_id = str(self.workspace.engine.status(engine_id).key)
        self._engine_ids()[job_id] = engine_id
        self._job_titles[job_id] = job_title(str(job.__job__["name"]), params)
        hook = getattr(self, "on_job_submitted", None)
        if hook is not None:
            try:
                hook(self._job_titles[job_id], job_id)
            except Exception:  # noqa: BLE001 - feedback must never break a submit
                pass
        return job_id

    def _job_config(self) -> dict:
        """What a chunker is given of the active project, said where its job finds it."""
        jobs_setup(self.workspace)
        return job_configs[self.workspace.project_db]

    def _recorded_job(self, job_id: str):
        """The declaration of a job on record and its submission. Raises for one
        that cannot be submitted again (a declaration that is not module-level, or params that are
        not JSON)."""
        from ms_flow.engine.flow import named

        origin = self.workspace.origin(str(job_id))
        if _is_legacy_filter_job(origin):
            raise ValueError("This job uses the previous filter workflow. Open Filter and request a preview.")
        # a campaign (`ms_flow.campaign`) is a function, not a job declaration: None for it
        return getattr(named(origin["job"]), "definition", None), origin

    def interrupted_jobs_to_resume(self):
        """Jobs to offer at startup. Legacy filter calculations remain in the journal."""
        workspace = self.workspace
        resumable = []
        for snapshot in workspace.jobs():
            if snapshot.status != "interrupted":
                continue
            try:
                origin = workspace.origin(snapshot.key)
            except ValueError:
                continue
            if not _is_legacy_filter_job(origin):
                resumable.append(snapshot)
        return resumable

    def job_destinations(self, job_id: str) -> list[tuple[str, str]]:
        """`run_destinations` for a job on record: where it may be continued now. Nowhere for one
        that cannot be submitted again; a campaign, only to an active queue."""
        try:
            job, origin = self._recorded_job(job_id)
            if job is None:
                return [(name, label) for name, label in self.run_destinations() if self.is_queue(name)]
            destinations = self.run_destinations(job)
            if job.name == "amdock_docking_job" and origin["params"].get("result_segment"):
                return [(name, label) for name, label in destinations if self.docking.supports_interactive_results(name)]
            return destinations
        except Exception:  # noqa: BLE001 - not on record, or its declaration is gone
            return []

    def resume_job(self, job_id: str, executor_name: Optional[str] = None) -> str:
        """Continue a job that was canceled or interrupted, on `executor_name` or where it was.

        A job that is still running is canceled first and waited for, which is how it is moved
        to another executor: not from a thread that cannot wait. It waits for the jobs its kind
        waits for, as when it was submitted.
        """
        self._require_active_project()
        job_id = str(job_id)
        job, origin = self._recorded_job(job_id)
        options = origin["options"]
        was_on = options.get("executor")
        if job is None:  # a campaign: back to its queue, where what it has there is found again by its key
            executor = executor_name or was_on
            if not self.is_queue(executor):
                raise ValueError(f"a campaign goes to a cluster's queue, and `{executor}` is not one")
            self._job_config()  # what its writer and its end read of the project
            self._engine_ids()[job_id] = self.workspace.move(job_id, executor, **self._asks(executor))
            return job_id
        executor = self._run_on(job, executor_name or was_on)
        interactive = job.name == "amdock_docking_job" and origin["params"].get("result_segment")
        if interactive and not self.docking.supports_interactive_results(executor):
            raise ValueError("Interactive docking results require a local executor.")
        if job.name == "amdock_docking_job" and self.is_queue(executor):
            return self.docking.move_to_queue(job_id, executor)  # one job of the queue, not a task per chunk
        self._job_config()
        engine_ids = self._engine_ids()
        waits = [engine_ids[dep] for dep in self.resolve_job_dependencies(job) or ()
                 if dep in engine_ids and dep != job_id]
        task_batch = job.task_batch_options(executor, options.get("window"))
        engine_ids[job_id] = self.workspace.move(job_id, executor, after=waits, **task_batch)
        if interactive:
            self.interactive_docking_jobs.add(job_id)
        return job_id

    def _lanes(self) -> dict[str, tuple[str, str, int]]:
        """Job id -> (lane, executor, priority) of the `queue_behind` jobs this session submitted."""
        if getattr(self, "_job_lanes", None) is None:
            self._job_lanes = {}
        return self._job_lanes

    def _behind(self, lane: str, executor: str) -> int:
        """How far below 0 a new job of `lane` on `executor` goes: one level under the lowest
        active one. Whatever level it was asked at (shards -1) keeps its place inside the step."""
        engine, lanes = self.workspace.engine, self._lanes()
        active = [priority for job_id, (name, where, priority) in list(lanes.items())
                  if name == lane and where == executor
                  and engine.status(self._engine_ids()[job_id]).status not in _ENDED]
        return min(active) - 1 if active else 0

    def _engine_ids(self) -> dict[str, int]:
        """Job id -> what the engine calls it, for the jobs this session submitted."""
        if getattr(self, "_job_engine_ids", None) is None:
            self._job_engine_ids = {}
        return self._job_engine_ids

    def resolve_job_dependencies(self, job, explicit: Optional[list[str]] = None) -> Optional[list[str]]:
        """Union of explicit depends_on and the ids of active jobs this one should wait for."""
        name = getattr(job, "name", "") or ""
        category, side = _job_category(name), _job_side(name)
        prereqs = _JOB_PREREQS.get(category or "", ())
        deps: list[str] = list(explicit or [])
        if prereqs or category == "chemistry":
            for status in self.list_jobs(statuses=NON_TERMINAL_JOB_STATUSES):
                active_category = _job_category(status.task_type)
                active_side = _job_side(status.task_type)
                if side and active_side and side != active_side:
                    continue  # receptors and ligands are different molecules
                serial_chemistry = category == "chemistry" and active_category == "chemistry"
                if (active_category in prereqs or serial_chemistry) and status.job_id not in deps:
                    deps.append(status.job_id)
        return deps or None

    def list_jobs(self, *, statuses: Iterable[str] = KNOWN_JOB_STATUSES) -> list[JobStatus]:
        self._require_active_project()
        wanted = {str(item).strip() for item in statuses if str(item).strip()}
        rows = [self._job_status_from_snapshot(snapshot) for snapshot in self.workspace.jobs()]
        return [row for row in rows if row.status in wanted]

    def get_job_status(self, job_id: str) -> Optional[JobStatus]:
        normalized_job_id = str(job_id)
        for row in self.list_jobs():
            if row.job_id == normalized_job_id:
                return row
        return None

    def wait_for_job(self, job_id: str, *, poll_s: float = 0.2) -> JobStatus:
        """Block until the job has ended. `poll_s` is not used: the engine tells."""
        self._require_active_project()
        engine_id = self._engine_ids().get(str(job_id))
        if engine_id is None:  # of an earlier session: it ended with it
            status = self.get_job_status(job_id)
            if status is None:
                raise KeyError(f"Unknown job: {job_id}")
            return status
        return self._job_status_from_snapshot(self.workspace.engine.wait(engine_id))

    def watch_job(self, job_id: str, *, poll_s: float = 0.2) -> JobStatus:
        """Display tqdm progress in a terminal or notebook and return the job status."""
        return self.watch_jobs([job_id], poll_s=poll_s)[str(job_id)]

    def watch_jobs(self, job_ids: Iterable[str], *, poll_s: float = 0.2) -> dict[str, JobStatus]:
        """Display concurrent tqdm progress for several jobs of this session."""
        self._require_active_project()
        from ms_flow.progress import watch_jobs

        job_ids = [str(item) for item in job_ids]
        engine_ids = self._engine_ids()
        snapshots = watch_jobs(self.workspace.engine, [engine_ids[job_id] for job_id in job_ids], poll_s=poll_s)
        return {job_id: self._job_status_from_snapshot(snapshots[engine_ids[job_id]]) for job_id in job_ids}

    def wait_for_jobs(
        self,
        job_ids: Iterable[str],
        *,
        timeout_s: float = 3600.0,
        poll_s: float = 0.2,
    ) -> dict[str, JobStatus]:
        self._require_active_project()
        ordered_job_ids = [str(item) for item in job_ids]
        pending = set(ordered_job_ids)
        status_map: dict[str, JobStatus] = {}
        deadline = time.monotonic() + max(1.0, float(timeout_s))

        while pending and time.monotonic() < deadline:
            observed = {row.job_id: row for row in self.list_jobs()}
            for job_id in list(pending):
                row = observed.get(job_id)
                if row is not None and row.status in TERMINAL_JOB_STATUSES:
                    status_map[job_id] = row
                    pending.remove(job_id)
            if pending:
                time.sleep(max(0.05, float(poll_s)))

        if pending:
            raise TimeoutError(f"Jobs did not finish before timeout: {sorted(pending)}")
        return {job_id: self.wait_for_job(job_id, poll_s=0.0) for job_id in ordered_job_ids}

    def read(self, fn, /, *args, **kwargs):
        """`fn(workspace, *args, **kwargs)` where ms_flow's engine runs, and its value. In its process
        the reading holds that process's GIL, not this one's; inline (or in that process) it runs here.
        Blocks until the value comes: call it off the GUI thread. `fn` has to be importable."""
        workspace = self.workspace
        if workspace.engine_host != "process":
            return fn(workspace, *args, **kwargs)
        return workspace.request(fn, *args, **kwargs).result()

    def read_data(self, fn, /, *args, **kwargs):
        """`read` for what only reads the project's data (tables, counts): with
        `read_host="process"`, as the window has it, in a process that does nothing else, away from the running jobs.
        `fn` can use `workspace.project_db` and no more of it."""
        if self.workspace.read_host != "process":
            return self.read(fn, *args, **kwargs)
        return self.workspace.read(fn, *args, **kwargs).result()

    def cancel_job(self, job_id: str, *, keep_dependents: bool = False) -> None:
        """Cancel `job_id`; the jobs waiting for it fail with it, or with `keep_dependents` stop
        waiting and run on what it did."""
        self._require_active_project()
        engine_id = self._engine_ids().get(str(job_id))
        if engine_id is None:  # only a job of this session can still be running
            return
        if keep_dependents:
            self.workspace.engine.cancel(engine_id, keep_dependents=True)
        else:
            self.workspace.engine.cancel(engine_id)

    def run_destinations(self, job=None) -> list[tuple[str, str]]:
        """Where a job may be sent now, as (executor_name, label): the executors that are
        active, the default one first. With `job`, only the ones that job can run on.
        """
        self._require_active_project()
        rows = [row for row in self.workspace.executors() if row["state"] == "on"]
        # ponytail: `hpc` in the old list of a job is what says its worker needs nothing of
        # this machine but its payload and the files marked in it; one flag when the lists go.
        # The others read this disk: a Ray that has this machine keeps their tasks on it.
        if job is not None and not self._far_ok(job):
            rows = [row for row in rows if row["hosts"] == ["local"] or (row["kind"] == "ray" and "local" in row["hosts"])]
        if job is not None and job.name == "amdock_preview_molecule_filter_job":
            rows = [row for row in rows if row["kind"] in {"loky", "ray"}]
        return [(row["name"], row["name"]) for row in sorted(rows, key=lambda row: not row["default"])]

    @staticmethod
    def _far_ok(job) -> bool:
        """Whether the worker of `job` needs nothing of this machine but its payload (see `run_destinations`)."""
        return "hpc" in job.supported_executors

    def _asks(self, executor_name: str) -> dict:
        asks = self.queue_asks.get(executor_name) if self.is_queue(executor_name) else None
        return {"resources": dict(asks)} if asks else {}

    def _run_on(self, job, asked: Optional[str]) -> str:
        """The executor `job` goes to: the one asked for by name, else the first of
        `run_destinations`. `compute`, the old name of the pool, names nobody."""
        asked = asked or job.executor
        if asked == "thread":
            return "thread"
        offered = [name for name, _label in self.run_destinations(job)]
        if asked in offered:
            return asked
        if asked in self.workspace.settings_manager.settings.executors:
            active = asked in [name for name, _label in self.run_destinations()]
            raise ValueError(f"`{job.name}` is not sent to `{asked}`: " + (
                "its worker runs on this machine only" if active else "it is not active, start it in Executors"))
        if not offered:
            raise RuntimeError(f"no active executor runs `{job.name}` now: start one in Executors")
        return offered[0]

    def _project_summary_from_project(self, project) -> ProjectSummary:
        return ProjectSummary(
            id=str(project.id),
            name=project.name,
            path=Path(project.path).expanduser().resolve(),
            app_id=project.app_id or self.app_id,
            scope=project.scope or "full",
            description=project.description or "",
            tags=self.project_catalog.parse_tags(getattr(project, "tags", "")),
            favorite=bool(getattr(project, "favorite", False)),
            created_at=getattr(project, "created_at", None),
            updated_at=getattr(project, "updated_at", None),
        )

    def _project_summary_from_context(self, context: Any) -> ProjectSummary:
        try:
            project = self.project_catalog.get_project(context.id)
        except Exception:
            project = None
        if project is not None:
            return self._project_summary_from_project(project)
        return ProjectSummary(
            id=str(context.id),
            name=context.name,
            path=Path(context.path).expanduser().resolve(),
            app_id=context.app_id or self.app_id,
            scope=context.scope or "full",
            description=context.description or "",
            tags=[],
            favorite=False,
            created_at=getattr(context, "created_at", None),
            updated_at=getattr(context, "updated_at", None) or getattr(context, "update_at", None),
        )

    @staticmethod
    def _job_status_from_snapshot(snapshot: Any) -> JobStatus:
        """A job of the engine as AMDockVS reads it: its key as id, a percentage as progress."""
        total = snapshot.chunks_total or 0
        ended = snapshot.chunks_done + snapshot.chunks_failed
        status = JOB_STATUS.get(snapshot.status, snapshot.status)
        progress = 100.0 if status == "completed" else 100.0 * (snapshot.progress or 0.0)
        started_at = datetime.fromtimestamp(snapshot.started_at) if snapshot.started_at else None
        return JobStatus(
            job_id=str(snapshot.key or snapshot.id),
            task_type=snapshot.name,
            status=status,
            progress=progress,
            progress_structural=progress,
            progress_operational=progress,
            chunks_total=total,
            chunks_emitted=ended + snapshot.chunks_inflight,
            chunks_dispatched=ended + snapshot.chunks_inflight,
            chunks_started=ended + snapshot.chunks_inflight,
            chunks_done=snapshot.chunks_done,
            chunks_failed=snapshot.chunks_failed,
            chunks_running=snapshot.chunks_inflight,
            chunks_pending=max(0, total - ended - snapshot.chunks_inflight),
            feed_exhausted=snapshot.chunks_total is not None,
            error=snapshot.error or "",
            created_at=started_at,
            started_at=started_at,
            finished_at=datetime.fromtimestamp(snapshot.finished_at) if snapshot.finished_at else None,
        )


__all__ = [
    "AMDOCKVS_APP_ID",
    "AMDOCKVS_APP_NAME",
    "AMDOCKVS_PROJECT_RESOURCES",
    "AMDOCKVS_SCOPE_ID",
    "AMDockVSRuntime",
]


def _check_storage(workspace):
    """`AMDockVSRuntime.check_storage` where the engine runs: it reads every molecule's payload ids."""
    from amdockvs.project.storage import check_storage

    return check_storage(workspace.project_db)


def _library_changes(workspace):
    """`AMDockVSRuntime.library_changes` where the engine runs."""
    from ms_flow.library import library_changes

    return [
        ("warning", f"Library '{c['name']}' is gone",
         f"This project took data from {c['path']}, which no longer exists.") if c["now"] is None else
        ("warning", f"Library '{c['name']}' changed",
         f"It is at revision {c['now']}; this project took data from revision {c['revision']}.")
        for c in library_changes(workspace.project_db, acknowledge=True)
    ]
