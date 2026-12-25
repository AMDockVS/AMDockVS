"""A job declared the AMDockVS way, run by the ms_flow engine: what its handler and finalize see."""
import os
import signal
import time
from pathlib import Path

import pytest

from amdockvs import AMDockVSRuntime
from amdockvs.core.jobs import job, task

CALLS: list = []


class Recorder:
    def __init__(self, params, config):  # made where the job runs, from its params and the project
        assert config["project_db"] is not None and "bad" in params

    def handle(self, chunk_id, result):
        CALLS.append(("handle", result))

    def on_error(self, chunk_id, error):
        CALLS.append(("on_error", "boom" in error))

    def flush(self):
        CALLS.append(("flush",))

    def on_job_terminal(self, status):
        CALLS.append(("terminal", status))

    def close(self):
        CALLS.append(("close",))


class FlushOnly:  # as the shard writers of io/shards.py: no `close`, no `on_job_terminal`
    __init__ = Recorder.__init__

    def handle(self, chunk_id, result):
        CALLS.append(("handle", result))

    def flush(self):
        CALLS.append(("flush",))


def _finalize(params, context):
    CALLS.append(("finalize", context["terminal_status"], sorted(context)))


@task(name="double", executor="thread")
def _double(payload):
    if payload["value"] == payload["bad"]:
        raise ValueError("boom")
    return [payload["value"] * 2]


def _declare(handler):
    @job(task=_double, name="adapter_check", finalize=_finalize, result_handler_factory=handler)
    def chunks(params, config):
        assert config["project_db"] is not None
        for value in range(1, 4):
            yield {"value": value, "bad": params["bad"]}

    return chunks


@pytest.mark.parametrize("handler, bad, status", [(Recorder, 0, "completed"), (Recorder, 2, "failed"),
                                                  (FlushOnly, 0, "completed")])
@pytest.mark.usefixtures("inline_engine")
def test_handler_and_finalize_follow_the_job(tmp_path, monkeypatch, handler, bad, status):
    monkeypatch.setenv("HOME", str(tmp_path))
    CALLS.clear()
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="adapter", folder=tmp_path / "adapter", description="")
        ended = runtime.wait_for_job(runtime.submit_job(_declare(handler), params={"bad": bad}))
    finally:
        runtime.shutdown()

    assert ended.status == status
    assert sorted(call[1] for call in CALLS if call[0] == "handle") == [[v * 2] for v in (1, 2, 3) if v != bad]
    assert CALLS.count(("flush",)) == 1
    assert CALLS.count(("on_error", True)) == (1 if bad else 0)
    tail = [call for call in CALLS if call[0] in ("flush", "terminal", "close", "finalize")]
    lifecycle = [("flush",), ("terminal", status), ("close",)] if handler is Recorder else [("flush",)]
    assert tail == lifecycle + [("finalize", status, ["job_params", "project_context", "project_db",
                                                       "project_resources", "project_store", "terminal_status"])]


def test_a_counted_job_says_what_is_left_only_once_it_is_fed():
    """The total comes from the counter when the engine starts feeding, not at submit: a job that
    waits for the import of its library counts the library that import built."""
    from amdockvs.core.jobs import configs

    counted: list = []

    def _count(params, config):
        counted.append(config["marker"])
        return params["n"]

    @job(task=_double, name="counted_check", count_chunks=_count)
    def chunks(params, config):
        for value in range(params["n"]):
            yield {"value": value, "bad": -1}

    class Project:  # configs is keyed weakly by the project
        pass

    project = Project()
    configs[project] = {"marker": "fed"}
    source = chunks.engine({"n": 3}, project)
    assert counted == []  # submitting reads nothing
    feed = iter(source)
    next(feed)
    assert source.remaining() == 2 and counted == ["fed"]
    assert len(list(feed)) == 2 and source.remaining() == 0
    assert counted == ["fed"]  # counted once, then followed by what was given


class Handled:
    """A handler that writes where the job runs: a file of the project."""

    def __init__(self, params, config):
        self.path = Path(config["project_context"].path) / "handled.txt"

    def handle(self, chunk_id, result):
        with self.path.open("a") as out:
            out.write(f"{result[0]}\n")

    def flush(self):
        pass


@task(name="slow_double", executor="thread")
def _slow_double(payload):
    time.sleep(0.3)
    return [payload["value"] * 2]


@job(task=_slow_double, name="resumable_check", result_handler_factory=Handled)
def resumable(params, config):
    yield from ({"value": value} for value in range(params["n"]))


def test_a_job_with_a_handler_continues_after_the_engines_process_died(tmp_path, monkeypatch):
    """It goes to the engine's process by its name and its params, and its handler is made
    there: so the journal can submit it again once another process takes over."""
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("MSFLOW_ENGINE_HOST", "process")
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="resumed", folder=tmp_path / "resumed", description="")
        job_id = runtime.submit_job(resumable, params={"n": 600}, executor_name="thread")
        first, handled = runtime.workspace.engine.process.pid, tmp_path / "resumed" / "handled.txt"
        end = time.monotonic() + 30
        while not (handled.exists() and handled.read_text()) and time.monotonic() < end:
            time.sleep(0.02)
        os.kill(first, signal.SIGKILL)  # with rows written and more to come
        while runtime.workspace._engine is not None and time.monotonic() < end:
            time.sleep(0.05)
        assert runtime.workspace._engine is None  # the app stands; the job is interrupted
        assert runtime.wait_for_job(runtime.resume_job(job_id)).status == "completed"
        assert runtime.workspace.engine.process.pid != first
    finally:
        runtime.shutdown()
    assert sorted({int(value) for value in handled.read_text().split()}) == [value * 2 for value in range(600)]


def test_a_handler_with_write_gets_the_whole_group():
    """Group commit (M4b): a handler that can take a group gets it in one call, not one by one."""
    from amdockvs.core.jobs import _Handled

    class Grouped:
        def __init__(self):
            self.calls = []

        def write(self, results):
            self.calls.append(list(results))

        def handle(self, key, result):
            raise AssertionError("one by one")

    handler = Grouped()
    _Handled(handler).write([1, 2, 3])
    assert handler.calls == [[1, 2, 3]]


def _read_where(workspace, scope_spec):
    from amdockvs.molecules.api import count_spec

    return os.getpid(), count_spec(workspace, scope_spec)


def test_reads_go_to_the_engines_process(tmp_path, monkeypatch):
    """`runtime.read` runs the reading where the engine runs: off the GUI process's GIL."""
    from amdockvs.molecules.api import _molecule_spec

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("MSFLOW_ENGINE_HOST", "process")
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="reads", folder=tmp_path / "reads", description="")
        scope = runtime.molecules.select()
        pid, total = runtime.read(_read_where, _molecule_spec(scope))
        assert pid == runtime.workspace.engine.process.pid != os.getpid()
        assert total == runtime.molecules.count(scope) == 0
    finally:
        runtime.shutdown()


def test_table_reads_go_to_the_engines_process(tmp_path, monkeypatch):
    """A table's SQL runs where the engine runs once its project is active; here when no runtime registered it."""
    from ms_flow.core.database import resolve_project_store

    from amdockvs.project import table_reads

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("MSFLOW_ENGINE_HOST", "process")
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="tables", folder=tmp_path / "tables", description="")
        store = resolve_project_store(runtime.workspace.project_db)
        assert table_reads.read(store, _pid) == runtime.workspace.engine.process.pid != os.getpid()
        assert table_reads.read(type("Unregistered", (), {})(), _pid) == os.getpid()
    finally:
        runtime.shutdown()


def _pid(workspace):
    return os.getpid()


def test_table_reads_take_the_process_of_the_reads(tmp_path, monkeypatch):
    """`MSFLOW_READ_HOST=process`: tables and counts leave the engine's process alone, which keeps the rest."""
    from amdockvs.molecules.api import _molecule_spec

    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("MSFLOW_ENGINE_HOST", "process")
    monkeypatch.setenv("MSFLOW_READ_HOST", "process")
    runtime = AMDockVSRuntime()
    try:
        runtime.create_project(name="reads", folder=tmp_path / "reads", description="")
        spec = _molecule_spec(runtime.molecules.select())
        reader, total = runtime.read_data(_read_where, spec)
        engine, _ = runtime.read(_read_where, spec)
        assert len({reader, engine, os.getpid()}) == 3 and total == 0
        assert engine == runtime.workspace.engine.process.pid
    finally:
        runtime.shutdown()
