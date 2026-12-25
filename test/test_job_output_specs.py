"""No job writes rows through a path of its own: it either declares a sink or is whitelisted.

Without this, a new job can persist from `finalize` with its own session and nobody notices —
which is exactly how `amdock_pocket_prediction_job` ended up before it became additive. The test
does not guess whether a job writes: it forces every exception to be explicit and argued here.
"""
from __future__ import annotations

import importlib
import pkgutil

import amdockvs
from amdockvs.core.jobs import JobDefinition

# Why each one has no sink or result_handler_factory. If one gains one, this test fails and its line must be deleted.
WITHOUT_SINK = {
    "amdock_diagram_job": "writes no rows: it leaves PNG/SVG on disk.",
    "amdock_apply_molecule_filter_job": "writes no rows: cuts, state and filter sets go to Strata in its own publication.",
    "amdock_import_project_receptors_job": "the receptors go to Strata in the task's own publication.",
    "amdock_export_ligands_job": "writes no project rows: the ligands go to the library, in its own edit.",
}


def _job_definitions() -> dict[str, JobDefinition]:
    found: dict[str, JobDefinition] = {}
    for module in pkgutil.walk_packages(amdockvs.__path__, "amdockvs."):
        imported = importlib.import_module(module.name)
        for value in vars(imported).values():
            if isinstance(value, JobDefinition):
                found[value.name] = value
    return found


def test_every_job_declares_a_sink_or_is_whitelisted():
    jobs = _job_definitions()
    assert jobs, "no JobDefinition was found: the module walk is broken."
    assert {
        name for name, job in jobs.items()
        if job.output_spec is None and job.result_handler_factory is None
    } == set(WITHOUT_SINK)
