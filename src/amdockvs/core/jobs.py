"""How AMDockVS declares a job, and what turns the declaration into a job of the ms_flow engine.

A job is a chunker `(params, config)` that yields payloads, and a `run_chunk(payload)` or
`run_chunk(payload, progress_cb)` that runs one in a worker. `config` brings the project:
`project_db`, `project_store`, `project_context` and `project_resources`. The rows a chunk
returns go to `output_spec`, or to the handler `result_handler_factory(params, config)` builds
(`handle`, `on_error`, `flush`, `on_job_terminal`, `close`): a job is its name and its params,
and what it reads of the project is read where it runs. `task_label` is what a payload goes by in the
monitor: a template its keys fill, or a function `(payload)` that returns the text.
`relative_paths` is for a job whose chunks write files the project keeps by a path relative to
its folder: a chunk names them by their whole path, which is what an executor on another disk
brings back, and they are cut to relative ones before `output_spec` writes them.

A declaration is one job of the engine under a name of its own (`engine`), so one on record
is submitted again by that name: `runtime.resume_job`. What it is given of the project is not
in it: the runtime says it in `configs`.

ponytail: the declarations stay as they were written for the engine before this one, and
`engine` is the only place that knows both. A job written straight as
`ms_flow.engine.job` goes to `runtime.workspace.submit` and needs none of this.
"""
from __future__ import annotations

import functools
import inspect
import os
import weakref
from dataclasses import dataclass, fields, replace
from pathlib import Path
from typing import Any, Callable, Iterable, Iterator, Optional

from ms_flow.engine import job as _engine_job
from ms_flow.engine import report, writer
from ms_flow.engine.files import swap

# What a job ended as, for whoever was written against the statuses of the engine before:
# there a job with a chunk that failed had failed, and a job was never left for another run.
STATUS = {"waiting": "pending", "completed_with_errors": "failed", "interrupted": "canceled"}

# The `config` of a chunker, by the store the engine hands the job of its project: filled where
# the engine runs (`jobs_setup`), in its process when it has one.
configs: "weakref.WeakKeyDictionary[Any, dict]" = weakref.WeakKeyDictionary()
workspaces = weakref.WeakKeyDictionary()


def jobs_setup(workspace) -> None:
    """`Workspace.jobs_setup`: says in `configs` what the jobs of the active project are given of it."""
    from amdockvs.core import rdkit_log

    rdkit_log.install()  # where the jobs run: RDKit to rdkit.log, not to the console
    workspaces[workspace.project_db] = weakref.ref(workspace)
    configs[workspace.project_db] = {
        "project_db": workspace.project_db,
        "project_store": workspace.advanced.project_store,
        "project_context": workspace.active_context,
        "project_resources": workspace.get_project_resource_map(),
    }


def reads_setup(project_db) -> None:
    """`Workspace.reads_setup`: where this project's data is, said in the process that reads it."""
    from amdockvs.project.storage import configure_strata_storage

    configure_strata_storage(project_db)


def _takes(fn: Callable[..., Any]) -> int:
    try:
        return len(inspect.signature(fn).parameters)
    except (TypeError, ValueError):
        return 1


def _with_config(fn: Callable[..., Any], params: dict, config: dict) -> Any:
    return fn(params, config) if _takes(fn) >= 2 else fn(params)


def _percent(value: float) -> None:
    report(float(value) / 100.0)


def _run_chunk(payload: dict | list, run: Callable[..., Any], together: Optional[Callable[..., Any]] = None) -> Any:
    """One payload in a worker. `progress_cb` takes a percentage. A `ms_flow.chain` takes `params`
    second, not a callback: its steps report for themselves. A list is the payloads of one task of
    a job submitted with `autobatch`: `together(payloads, run)` runs them and gives one result each."""
    if isinstance(payload, list):
        return together(payload, functools.partial(_run_chunk, run=run))
    return run(payload, _percent) if _takes(run) >= 2 and not hasattr(run, "steps") else run(payload)


class _Relative:
    """The writer of a sink, for results that name files of the project by their whole path."""

    def __init__(self, sink, root: Path):
        self._sink, self._root = sink, str(root) + os.sep

    def write(self, results: list) -> None:
        self._sink.write([self._relative(result) for result in results])

    def _relative(self, result):
        def cut(text: str) -> str:
            return text[len(self._root):] if text.startswith(self._root) else text

        return swap(result, cut, str)

    def __getattr__(self, name: str):  # `tables`, and `finish` when the sink has one
        if name == "write_batch":
            write = getattr(self._sink, name)
            return lambda job_key, pairs: write(job_key, [(key, self._relative(result)) for key, result in pairs])
        return getattr(self._sink, name)


class _Counted:
    """A job's chunks that know how many are left: ms_flow reads `remaining()` at the first chunk
    and every `_RECOUNT` seconds after, which gives the job its total while it runs.

    The source can update its plan while it feeds. Otherwise the count is read once, after
    the jobs this one waits for have ended.
    ms_flow makes the total exact once the feed ends, so a count that misses is only shown, never
    waited on.
    """

    def __init__(self, definition: "JobDefinition", params: Any, project: Any, executor=None):
        self._definition, self._params, self._project = definition, params, project
        self._executor = executor
        self._source = None
        self._count: Optional[int] = None
        self._given = 0

    def remaining(self) -> int:
        if count := getattr(self._source, "remaining", None):
            return count()
        if self._count is None:
            try:
                self._count = self._definition.count_chunks(self._params, config=configs[self._project]) or 0
            except Exception:  # noqa: BLE001 — a total is a hint; it must never fail the feed
                self._count = 0
        return max(0, self._count - self._given)

    def __iter__(self) -> Iterator[dict]:
        config = {**configs[self._project], "executor_name": self._executor}
        self._source = self._definition.build_chunks(self._params, config=config)
        for chunk in self._source:
            self._given += 1
            yield chunk


# What of a declaration only the application reads: a copy that changes only these runs the same job.
_APP_SIDE = frozenset({"executor", "supported_executors", "on_thread", "chunks_per_task"})


@dataclass(frozen=True)
class JobDefinition:
    name: str
    run_chunk: Callable[..., Any]
    chunker: Callable[..., Any]
    params_model: Any = None
    output_spec: Any = None
    finalize: Optional[Callable[..., Any]] = None
    result_handler_factory: Optional[Callable[..., Any]] = None
    chunk_counter: Optional[Callable[..., Any]] = None
    task_label: Any = None
    executor: str = "compute"
    supported_executors: tuple[str, ...] = ()
    cpu_required: int = 1
    relative_paths: bool = False
    # (payloads, run) -> one result for each: how several chunks run as one task (`autobatch`).
    run_chunks: Optional[Callable[..., Any]] = None
    # (params) -> its tasks only wait for a program they start: on this machine they run on threads
    # of ms_flow's helper process, and no worker of the pool is kept for them.
    on_thread: Optional[Callable[[dict], bool]] = None
    where: str = ""  # `module:qualname` of this declaration
    # What a chunk goes through, in order, a line each, or `(params) -> lines`: the monitor shows them.
    steps: Any = ()
    chunks_per_task: int | None = None
    max_consecutive_failures: int | None = None

    def task_batch_options(self, executor: str, window: int | None = None) -> dict:
        if self.chunks_per_task is not None:
            # The thread executor already takes one chunk per task and rejects a batch size.
            batch = min(self.chunks_per_task, window) if window is not None else self.chunks_per_task
            return {"batch": None if executor == "thread" else batch, "autobatch": False}
        return {}

    def with_options(self, **changes) -> "JobDefinition":
        known = {field.name for field in fields(self)}
        changes = {name: value for name, value in changes.items() if name in known}
        copy = replace(self, **changes)
        if set(changes) <= _APP_SIDE:  # the same job of the engine: it goes there by this one's name
            copy.__dict__["engine"] = self.engine
        return copy

    def validate_params(self, params: Any) -> dict:
        if self.params_model is None:
            return params.model_dump(mode="python") if hasattr(params, "model_dump") else dict(params or {})
        return self.params_model.model_validate(params).model_dump(mode="python")

    def build_chunks(self, params: Any, *, config: Optional[dict] = None) -> Iterator[dict]:
        produced = _with_config(self.chunker, self.validate_params(params), dict(config or {}))
        return iter([produced] if isinstance(produced, dict) else produced)

    def count_chunks(self, params: Any, *, config: Optional[dict] = None) -> Optional[int]:
        if self.chunk_counter is None:
            return None
        return max(0, int(_with_config(self.chunk_counter, self.validate_params(params), dict(config or {}))))

    def submit_with_options(self, runtime, *, params: Any, job_options: Optional[dict] = None, **kwargs) -> str:
        return runtime.submit_job(self.with_options(**job_options) if job_options else self, params=params, **kwargs)

    @functools.cached_property
    def engine(self):
        """This declaration as the one job of the engine `Workspace.submit` takes, named after
        it: it goes to the engine's process by that name, and `Workspace.resume` submits it again
        by it. Its handler is made there, from the params and the project (`configs`).
        ponytail: a copy (`with_options`) that changes what the engine runs answers to the name
        of the one it was copied from, so it runs only with the engine in this process and is
        not resumed. One that changes only `_APP_SIDE` is the same job."""
        run = functools.partial(_run_chunk, run=self.run_chunk, together=self.run_chunks)
        # `batched` and `autobatch` are said by whoever submits (`runtime.submit_job`).
        run.__task__ = {"cpu": max(1, int(self.cpu_required or 1)), "gpu": 0, "mem_mb": 0, "retries": 0,
                        "batch": None, "label": self.task_label, "steps": self.steps}
        if self.max_consecutive_failures is not None:
            run.__task__["max_consecutive_failures"] = self.max_consecutive_failures

        def source(params, project, *, executor=None) -> Iterable[dict]:
            yield from self.build_chunks(params, config={**configs[project], "executor_name": executor})

        if self.chunk_counter is not None:
            # Lazy as well: nothing is read until the engine starts feeding, after the jobs this
            # one waits for. The source also says what it has left, which gives the job a total.
            def source(params, project, *, executor=None) -> Iterable[dict]:  # noqa: F811
                return _Counted(self, params, project, executor)

        output = self.output_spec
        if self.result_handler_factory is not None:
            def output(params, project):
                params = self.validate_params(params)
                handled = _Handled(self.result_handler_factory(params, configs[project]))
                if self.relative_paths:
                    root = Path(configs[project]["project_context"].path).expanduser().resolve()
                    return _Relative(handled, root)
                return handled
        elif self.relative_paths:
            def output(params, project):
                root = Path(configs[project]["project_context"].path).expanduser().resolve()
                return _Relative(writer(self.output_spec, project), root)

        finalize = None
        if self.finalize is not None:
            def finalize(params, project, snapshot) -> None:
                params = self.validate_params(params)
                status = STATUS.get(snapshot.status, snapshot.status)
                self.finalize(params, {"job_params": params, "terminal_status": status, **configs[project]})

        source.__name__ = self.name
        # With its model the engine keeps the params as JSON, which is what it submits again.
        made = _engine_job(task=run, name=self.name, params_model=self.params_model, output=output,
                           finalize=finalize)(source)
        if self.where:
            module, _, name = self.where.partition(":")
            made.__module__, made.__qualname__ = module, f"{name}.engine"
        made.definition = self
        return made


class _Handled:
    """The writer of a job whose rows go to its handler (`handle`, `on_error`, `flush`,
    `on_job_terminal`, `close`)."""

    def __init__(self, handler):
        self._handler, self._failed, self._closed = handler, 0, False

    def write(self, results: list) -> None:
        if hasattr(self._handler, "write"):  # a group commit (`catalog.ContainerWriter`): the whole group
            self._handler.write(results)
            return
        for result in results:
            self._handler.handle("", result)

    def __getattr__(self, name):
        if name == "write_batch":
            return getattr(self._handler, name)
        raise AttributeError(name)

    def on_error(self, key, error) -> None:
        self._failed += 1
        if hasattr(self._handler, "on_error"):
            self._handler.on_error(str(key), str(error))

    def finish(self) -> None:  # every chunk has ended: what it raises fails the job
        self._handler.flush()  # once, and never for a job that was stopped halfway
        self._close("failed" if self._failed else "completed")

    def ended(self, snapshot) -> None:  # a job that was stopped never got to `finish`
        self._close(STATUS.get(snapshot.status, snapshot.status))

    def _close(self, status: str) -> None:
        if self._closed:
            return
        self._closed = True
        for name, args in (("on_job_terminal", (status,)), ("close", ())):
            if hasattr(self._handler, name):
                getattr(self._handler, name)(*args)


class JobSpec:
    """A job declared as a class: `build_chunks`, `run_chunk` and, when it has them, `count_chunks`,
    `finalize` and `result_handler_factory`."""

    name: str = ""
    params_model: Any = None
    executor: str = "compute"
    supported_executors: tuple[str, ...] = ()
    cpu_required: int | None = 1
    output_spec: Any = None
    task_label: Any = None
    steps: Any = ()  # what a chunk goes through, in order, or `staticmethod((params) -> lines)`: the monitor shows them
    max_consecutive_failures: int | None = None

    @staticmethod
    def build_chunks(params: dict, config: dict | None = None) -> Iterable[dict]:
        yield params

    @staticmethod
    def run_chunk(payload: dict, progress=None) -> Any:
        raise NotImplementedError("JobSpec subclasses must implement run_chunk().")

    @classmethod
    def _own(cls, name: str) -> Callable[..., Any] | None:
        for base in cls.__mro__:
            if base is JobSpec:
                break
            if name in base.__dict__:
                value = getattr(cls, name)
                return value if callable(value) else None
        return None

    @classmethod
    def to_job_definition(cls) -> JobDefinition:
        cls.definition = JobDefinition(
            where=f"{cls.__module__}:{cls.__qualname__}.definition",
            name=str(cls.name or cls.__name__),
            run_chunk=cls.run_chunk,
            chunker=cls.build_chunks,
            params_model=cls.params_model,
            output_spec=cls.output_spec,
            finalize=cls._own("finalize"),
            result_handler_factory=cls._own("result_handler_factory"),
            chunk_counter=cls._own("count_chunks"),
            task_label=cls.task_label,
            executor=str(cls.executor or "compute"),
            supported_executors=tuple(cls.supported_executors or ()),
            cpu_required=cls.cpu_required or 1,
            on_thread=cls._own("on_thread"),
            run_chunks=cls._own("run_chunks"),
            steps=cls.steps if callable(cls.steps) else tuple(cls.steps),
            max_consecutive_failures=cls.max_consecutive_failures,
        )
        return cls.definition


def task(*, name: Optional[str] = None, executor: str = "compute", supported_executors: Iterable[str] = (),
         cpu_required: int = 1):
    """Mark `run_chunk`. It stays the plain function it is."""
    def mark(fn):
        fn.task_name, fn.executor = name or fn.__name__, executor
        fn.supported_executors, fn.cpu_required = tuple(supported_executors), cpu_required
        return fn
    return mark


def job(*, task, name: Optional[str] = None, params_model: Any = None, executor: str = "",
        supported_executors: Iterable[str] = (), cpu_required: Optional[int] = None, finalize=None,
        output_spec: Any = None, result_handler_factory=None, task_label: Any = None,
        relative_paths: bool = False, count_chunks=None, steps: Any = (), chunks_per_task: int | None = None):
    """Declare the job a chunker feeds: its payloads go to `task`. `steps`: what a chunk goes through,
    a line each, or `(params) -> lines`."""
    def declare(chunker) -> JobDefinition:
        return JobDefinition(
            name=name or chunker.__name__,
            run_chunk=task,
            chunker=chunker,
            params_model=params_model,
            output_spec=output_spec,
            finalize=finalize,
            result_handler_factory=result_handler_factory,
            chunk_counter=count_chunks,
            task_label=task_label,
            executor=executor or getattr(task, "executor", "compute"),
            supported_executors=tuple(supported_executors) or getattr(task, "supported_executors", ()),
            cpu_required=cpu_required or getattr(task, "cpu_required", 1),
            relative_paths=relative_paths,
            where=f"{chunker.__module__}:{chunker.__qualname__}",
            steps=steps if callable(steps) else tuple(steps),
            chunks_per_task=chunks_per_task,
        )
    return declare


def handler_output(spec) -> Callable[..., Any]:
    """A `JobSpec`'s handler as the `output` of a job of ms_flow written by hand (a campaign of
    that job: what comes back from the cluster goes to the same tables, `JobDefinition.engine`
    does this for the job itself)."""
    def output(params, project):
        values = params.model_dump(mode="python") if hasattr(params, "model_dump") else dict(params or {})
        return _Handled(spec.result_handler_factory(values, configs[project]))
    return output


__all__ = ["JobDefinition", "JobSpec", "STATUS", "configs", "handler_output", "job", "task"]
