from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import tarfile
from pathlib import Path
from types import SimpleNamespace

import pytest
from strata_seed import strata_add

from amdockvs.core.constants import TABLE_MOLECULE_MODELS
from amdockvs.models import BindingSite, MoleculeRecord
from amdockvs.project.strata_store import BindingSiteStore
from amdockvs.binding_sites.api import BindingSiteAPI, defined_reference_ligands
from amdockvs.binding_sites.jobs import (
    P2RankPredictionParams,
    p2rank_prediction_finalize,
)
from amdockvs.binding_sites.p2rank import (
    B_FACTOR_CONSTANT,
    B_FACTOR_PREDICTED,
    B_FACTOR_VARIES,
    P2RANK_VERSION,
    b_factors_vary,
    b_factors_vary_in_file,
    effective_profile,
    _safe_archive_members,
    ensure_p2rank,
    parse_p2rank_outputs,
    p2rank_status,
    run_p2rank_prediction,
)
from ms_flow.core.database import ProjectStore


def test_defined_reference_ligands_uses_import_metadata():
    assert defined_reference_ligands(
        {
            "workflow": {
                "reference_ligands": ["A:HEM:401", "", "B:NAD:502"],
                "ligand_candidates": ["ignored"],
            }
        }
    ) == ["A:HEM:401", "B:NAD:502"]
    assert defined_reference_ligands({"workflow": {"ligand_candidates": ["A:LIG:1"]}}) == []


def test_prediction_params_validate_per_receptor_profiles():
    params = P2RankPredictionParams(
        receptor_ids=[4, 7],
        profile="default",
        profiles={"4": "alphafold", 7: "default"},
        run_id="run",
        p2rank_command="/tmp/prank",
        java_command="/tmp/java",
    )
    assert params.profiles == {4: "alphafold", 7: "default"}
    with pytest.raises(ValueError, match="profiles values"):
        P2RankPredictionParams(
            receptor_ids=[4],
            profiles={4: "unsupported"},
            run_id="run",
            p2rank_command="/tmp/prank",
            java_command="/tmp/java",
        )


def _write_outputs(root: Path, name: str = "protein.pdb") -> None:
    root.mkdir(parents=True, exist_ok=True)
    with (root / f"{name}_predictions.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "name",
                "rank",
                "score",
                "probability",
                "sas_points",
                "surf_atoms",
                "center_x",
                "center_y",
                "center_z",
                "residue_ids",
                "surf_atom_ids",
            ]
        )
        writer.writerow(
            ["pocket1", 1, 9.5, 0.7, 12, 8, 1.0, 2.0, 3.0, "A_10 A_11", "1 2 3"]
        )
    visualizations = root / "visualizations"
    data = visualizations / "data"
    data.mkdir(parents=True, exist_ok=True)
    with gzip.open(data / f"{name}_points.pdb.gz", "wt", encoding="utf-8") as handle:
        handle.write(
            "HETATM    1 H    STP 1   1       0.000   1.000   2.000  0.50 0.100\n"
            "HETATM    2 H    STP 1   1      12.000  13.000  14.000  0.50 0.600\n"
        )
    (visualizations / f"{name}_pymol.pml").write_text("show spheres\n", encoding="utf-8")


@pytest.mark.parametrize("profile", [None, "auto", "default", "alphafold"])
def test_prediction_command_runs_the_resolved_profile(tmp_path, monkeypatch, profile):
    output = tmp_path / "output"
    receptor = tmp_path / "protein.pdb"
    receptor.touch()
    command = tmp_path / "prank"
    command.touch()
    java = tmp_path / "java"
    java.touch()
    monkeypatch.setattr("amdockvs.binding_sites.p2rank.java_major_version", lambda _path: 17)
    commands = []
    def predict_dataset(args, **kwargs):
        commands.append(args)
        entries = Path(args[2]).read_text(encoding="utf-8").splitlines()
        assert entries == ["receptor_7.pdb", "receptor_8.pdb"]
        for name in entries:
            _write_outputs(Path(args[args.index("-o") + 1]), name)
        return "", ""

    monkeypatch.setattr("amdockvs.binding_sites.p2rank._run_managed", predict_dataset)
    payload = {
        "receptor_path": str(receptor), "output_dir": str(output),
        "p2rank_command": str(command), "java_command": str(java),
        "receptor_id": 7, "run_id": "run",
    }
    if profile is not None:
        payload["profile"] = profile
    rows = run_p2rank_prediction({
        **payload, "threads": 7, "receptors": [
            payload, {**payload, "receptor_id": 8, "output_dir": str(tmp_path / "other")},
        ],
    })
    # The receptor is an empty file: "auto" (the default) cannot judge it and keeps P2Rank's own model.
    expected = profile if profile in {"default", "alphafold"} else "default"
    assert rows[0]["extra_data"]["profile"] == expected
    assert {row["molecule_id"] for row in rows} == {7, 8}
    assert len(commands) == 1
    assert commands[0][commands[0].index("-threads") + 1] == "2"
    if expected == "alphafold":
        assert commands[0][-2:] == ["-c", "alphafold"]
    else:
        assert "-c" not in commands[0]


def test_parse_p2rank_outputs_builds_binding_site_rows(tmp_path):
    output = tmp_path / "output"
    _write_outputs(output)

    rows = parse_p2rank_outputs(
        output_dir=output,
        receptor_id=7,
        run_id="run-1",
        profile="default",
    )

    assert len(rows) == 1
    row = rows[0]
    assert (row["molecule_id"], row["source"], row["source_ref"]) == (7, "p2rank", "1")
    assert (row["center_x"], row["center_y"], row["center_z"]) == (1.0, 2.0, 3.0)
    assert (row["size_x"], row["size_y"], row["size_z"]) == (20.0, 20.0, 20.0)
    assert row["extra_data"]["score"] == 9.5
    assert row["extra_data"]["probability"] == 0.7
    assert row["extra_data"]["residue_ids"] == ["A_10", "A_11"]
    assert Path(row["extra_data"]["points_path"]).is_file()


def test_p2rank_publishes_shared_points_and_run_metadata(tmp_path, monkeypatch):
    from ms_flow.core.database.project_models import ProjectOperationRun
    from ms_flow.strata import resolve_path

    from amdockvs.binding_sites.jobs import _prediction_handler
    from amdockvs.project.deletion import delete_binding_sites
    from amdockvs.project.strata_store import BlobStore

    store = ProjectStore.open_at(tmp_path / "project.db")
    strata_add(store, MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True))
    command, java, receptor = (tmp_path / name for name in ("prank", "java", "input.pdb"))
    for file in (command, java, receptor):
        file.touch()

    def predict(args, **_):
        output = Path(args[args.index("-o") + 1])
        _write_outputs(output, "receptor_7.pdb")
        with (output / "receptor_7.pdb_predictions.csv").open("a") as stream:
            stream.write("pocket2,2,8,0.6,3,4,2,3,4,A_20,7\n")
        (output / "params.txt").write_text("profile=default\n")
        (output / "run.log").write_text("completed\n")
        return "", ""

    monkeypatch.setattr("amdockvs.binding_sites.p2rank.java_major_version", lambda _: 17)
    monkeypatch.setattr("amdockvs.binding_sites.p2rank._run_managed", predict)
    result = run_p2rank_prediction({
        "receptor_path": str(receptor), "p2rank_command": str(command), "java_command": str(java),
        "receptor_id": 7, "run_id": "strata-run", "profile": "default", "strata_outputs": True,
    })
    handler = _prediction_handler({}, {"project_db": store})
    handler.write_batch("p2rank-job", [("batch", result)])
    handler.write_batch("p2rank-job", [("batch", result)])

    first, second = BindingSiteStore(store).list_records(source="p2rank")
    points_id = first.extra_data["points_payload_id"]
    assert second.extra_data["points_payload_id"] == points_id
    assert "points_path" not in first.extra_data
    blobs = BlobStore(store)
    assert blobs.get(points_id).startswith(b"HETATM")
    assert not list(tmp_path.rglob("*_predictions.csv"))
    run, = store.select(ProjectOperationRun, filters={"operation_name": "p2rank"})
    assert run.job_id == "p2rank-job"
    assert json.loads(run.params_json)["effective"] == "profile=default\n"
    assert Path(resolve_path(store, json.loads(run.output_ref_json)["log"])).read_text() == "completed\n"
    assert _pocket_api(store).plan_prediction(receptor_ids=[7], profile="default").reused_receptor_ids == (7,)
    delete_binding_sites(store, [first.id])
    assert blobs.kinds([points_id]) == {points_id: "pdb"}
    delete_binding_sites(store, [second.id])
    assert not blobs.kinds([points_id])


def _pocket_api(project_store: ProjectStore) -> BindingSiteAPI:
    runtime = SimpleNamespace(
        workspace=SimpleNamespace(project_db=project_store),
        _require_active_project=lambda: None,
    )
    return BindingSiteAPI(runtime)


def _pdb(*b_factors: float) -> str:
    """One PDB per B-factor, in the column P2Rank's default model reads."""
    return "".join(
        f"ATOM  {index:>5}  CA  ALA A{index:>4}    {0.0:>8.3f}{0.0:>8.3f}{float(index):>8.3f}"
        f"{1.0:>6.2f}{b_factor:>6.2f}          C\n"
        for index, b_factor in enumerate(b_factors, start=1)
    ) + "END\n"


def _as_cif(pdb_text: str) -> str:
    """What an ESMFold prediction is stored as: gemmi-written mmCIF, not PDB."""
    import gemmi

    structure = gemmi.read_structure_string(pdb_text)
    structure.setup_entities()
    return structure.make_mmcif_document().as_string()


@pytest.mark.parametrize(
    "text, kind, expected",
    [
        (_pdb(23.45, 77.0), "pdb", True),  # experimental: real flexibility
        (_pdb(0.0, 0.0), "pdb", False),  # what OpenMM's writer leaves behind
        (_pdb(1.0, 1.0), "pdb", False),  # one value everywhere is no value
        (_as_cif(_pdb(88.5, 42.0)), "cif", True),  # predictions are stored as mmCIF
        (_as_cif(_pdb(0.0, 0.0)), "cif", False),
        ("not a structure at all", "pdb", None),  # nothing can be claimed
        ("END\n", "pdb", None),  # no atoms
    ],
)
def test_b_factor_variation_is_read_from_the_column_itself(text, kind, expected):
    assert b_factors_vary(text, kind) is expected


@pytest.mark.parametrize("requested, predicted, b_factors, expected", [
    ("auto", False, (23.45, 77.0), ("default", B_FACTOR_VARIES)),  # real flexibility: use it
    ("auto", True, (88.5, 42.0), ("alphafold", B_FACTOR_PREDICTED)),  # pLDDT, not flexibility
    ("auto", False, (0.0, 0.0), ("alphafold", B_FACTOR_CONSTANT)),  # what OpenMM left
    ("auto", False, (1.0, 1.0), ("alphafold", B_FACTOR_CONSTANT)),
    ("default", True, (0.0, 0.0), ("default", "")),  # asked for, never second-guessed
    ("alphafold", False, (23.45, 77.0), ("alphafold", "")),
])
def test_the_executor_resolves_the_profile_against_the_structure(tmp_path, requested, predicted,
                                                                 b_factors, expected):
    """Only "auto" is resolved, and always with its reason; an explicit profile runs as asked."""
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(_pdb(*b_factors))
    assert effective_profile(requested, receptor, predicted=predicted) == expected


def test_an_unreadable_structure_leaves_the_requested_profile_alone(tmp_path):
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text("not a structure at all")
    assert b_factors_vary_in_file(receptor) is None
    assert effective_profile("default", receptor) == ("default", "")
    assert effective_profile("auto", tmp_path / "missing.pdb")[0] == "default"


def test_an_auto_run_is_reusable(tmp_path):
    """Without this, an "auto" request would recalculate the same receptors forever.

    The executor resolves "auto" to one model, so what is stored can never equal what was
    asked for. The recorded reason is what closes the loop.
    """
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output = tmp_path / "results" / "pockets" / "run" / "receptor_7"
    _write_outputs(output)
    resolved = parse_p2rank_outputs(output_dir=output, receptor_id=7, run_id="run",
                                    profile="alphafold", profile_reason=B_FACTOR_CONSTANT)
    assert resolved[0]["extra_data"]["profile_reason"] == B_FACTOR_CONSTANT
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True),
        BindingSite(**resolved[0]),
    )

    api = _pocket_api(project_store)
    assert api.plan_prediction(receptor_ids=[7], profile="auto").reused_receptor_ids == (7,)
    assert api.plan_prediction(receptor_ids=[7], profile="alphafold").reused_receptor_ids == (7,)
    assert api.plan_prediction(receptor_ids=[7], profile="default").recalculate_receptor_ids == (7,)

    # A plain alphafold run never looked at the structure, so "auto" is a real change.
    plain = parse_p2rank_outputs(output_dir=output, receptor_id=8, run_id="run", profile="alphafold")
    strata_add(
        project_store,
        MoleculeRecord(id=8, name="other", is_receptor=True, has_3d=True),
        BindingSite(**plain[0]),
    )
    assert api.plan_prediction(receptor_ids=[8], profile="auto").recalculate_receptor_ids == (8,)
    ProjectStore.clear_cached_stores()


def test_prediction_plan_reuses_only_one_coherent_current_run(tmp_path):
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output = tmp_path / "results" / "pockets" / "old" / "receptor_7"
    _write_outputs(output)
    parsed = parse_p2rank_outputs(
        output_dir=output,
        receptor_id=7,
        run_id="old",
        profile="default",
    )
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True),
        BindingSite(**parsed[0]),
    )

    api = _pocket_api(project_store)
    reused = api.plan_prediction(receptor_ids=[7], profiles={7: "default"})
    assert reused.reused_receptor_ids == (7,)
    assert reused.recalculate_receptor_ids == ()

    changed = api.plan_prediction(receptor_ids=[7], profiles={7: "alphafold"})
    assert changed.recalculate_receptor_ids == (7,)
    assert api.plan_prediction(receptor_ids=[7]).recalculate_receptor_ids == (7,)

    strata_add(
        project_store,
        BindingSite(
            molecule_id=7,
            name="duplicate",
            source="p2rank",
            source_ref="1",
            extra_data=dict(parsed[0]["extra_data"]),
        ),
    )
    duplicated = api.plan_prediction(receptor_ids=[7], profiles={7: "default"})
    assert duplicated.recalculate_receptor_ids == (7,)
    ProjectStore.clear_cached_stores()


def test_parsed_rows_go_through_the_real_sink_unchanged(tmp_path):
    """What the parser returns is written AS-IS: there is no SQLModel on the path.

    A model default_factory only runs when instantiating `BindingSite(...)`, which the sink never
    does. This test writes through the same `result_handler_factory` as the job.
    """
    from amdockvs.binding_sites.jobs import p2rank_prediction_job

    output = tmp_path / "results" / "pockets" / "run" / "receptor_7"
    _write_outputs(output)
    rows = parse_p2rank_outputs(
        output_dir=output, receptor_id=7, run_id="run", profile="default"
    )
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    strata_add(project_store, MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True))

    handler = p2rank_prediction_job.result_handler_factory({}, {"project_db": project_store})
    handler.write([rows])

    stored = BindingSiteStore(project_store).list_records()
    assert len(stored) == len(rows)
    assert all(dict(site.extra_data or {}).get("run_id") == "run" for site in stored)
    ProjectStore.clear_cached_stores()


def test_a_second_run_is_added_next_to_the_first_and_leaves_the_active_site_alone(tmp_path):
    """Prediction rewrites nothing: it appends. The old stays until the user deletes it.

    This used to be a reconciliation (match by source_ref, reserve free indices, move the active
    site if its own disappeared). Now the rows are written by the sink and the only invariant
    left is this one: the new run does not touch a single row of the old one.
    """
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output_root = tmp_path / "results" / "pockets"
    for run in ("old-run", "new-run"):
        _write_outputs(output_root / run / "receptor_7")
    old_rows = parse_p2rank_outputs(
        output_dir=output_root / "old-run" / "receptor_7",
        receptor_id=7,
        run_id="old-run",
        profile="default",
    )
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True),
        BindingSite(molecule_id=7, name="Manual", source="manual"),
    )
    old_prediction = strata_add(project_store, BindingSite(**{**old_rows[0], "is_active": True}))
    old_prediction_id = int(old_prediction.id)

    new_rows = parse_p2rank_outputs(
        output_dir=output_root / "new-run" / "receptor_7",
        receptor_id=7,
        run_id="new-run",
        profile="alphafold",
    )
    strata_add(project_store, BindingSite(**new_rows[0]))

    params = P2RankPredictionParams(
        receptor_ids=[7],
        profiles={7: "alphafold"},
        recalculate_receptor_ids=[7],
        run_id="new-run",
        output_dir=str(output_root),
        p2rank_command="/tmp/prank",
        java_command="/tmp/java",
    )
    result = p2rank_prediction_finalize(
        {"job_id": "job"},
        {
            "job_params": params.model_dump(mode="python"),
            "terminal_status": "completed",
            "project_db_path": str(project_store.db_path),
        },
    )
    assert result == {"predicted_receptors": 1, "status": "added"}

    sites = BindingSiteStore(project_store).list_records(molecule_id=7)
    assert [site.source for site in sites] == ["manual", "p2rank", "p2rank"]
    assert [dict(site.extra_data or {}).get("run_id") for site in sites[1:]] == ["old-run", "new-run"]
    # The active one is still the one the user chose, even if its run is no longer the latest.
    assert [site.id for site in sites if site.is_active] == [old_prediction_id]
    # And the files of the old run are not thrown away either.
    assert (output_root / "old-run" / "receptor_7").exists()
    ProjectStore.clear_cached_stores()


def test_plan_prediction_judges_only_the_latest_run(tmp_path):
    """With two runs stacked, consistency is measured on the latest one, not on the mixture."""
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output_root = tmp_path / "results" / "pockets"
    strata_add(project_store, MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True))
    for run in ("old-run", "new-run"):
        output = output_root / run / "receptor_7"
        _write_outputs(output)
        rows = parse_p2rank_outputs(
            output_dir=output, receptor_id=7, run_id=run, profile="default"
        )
        strata_add(project_store, BindingSite(**rows[0]))

    api = _pocket_api(project_store)
    assert api.plan_prediction(receptor_ids=[7], profiles={7: "default"}).reused_receptor_ids == (7,)
    ProjectStore.clear_cached_stores()


@pytest.mark.parametrize("terminal_status", ["canceled", "failed", "interrupted", "completed_with_errors"])
def test_p2rank_finalize_preserves_predictions_from_partially_finished_job(tmp_path, terminal_status):
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output_root = tmp_path / "results" / "pockets"
    failed_output = output_root / "failed-run" / "receptor_7"
    _write_outputs(failed_output)
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True),
        BindingSite(
            molecule_id=7,
            name="Old",
            source="p2rank",
            source_ref="1",
            extra_data={"profile": "default", "run_id": "old-run"},
        ),
        # The sink has already committed a successful receptor from this run.
        *(
            BindingSite(**row)
            for row in parse_p2rank_outputs(
                output_dir=failed_output, receptor_id=7, run_id="failed-run", profile="default"
            )
        ),
    )
    params = P2RankPredictionParams(
        receptor_ids=[7],
        recalculate_receptor_ids=[7],
        run_id="failed-run",
        output_dir=str(output_root),
        p2rank_command="/tmp/prank",
        java_command="/tmp/java",
    )
    result = p2rank_prediction_finalize(
        {"job_id": "job"},
        {
            "job_params": params.model_dump(mode="python"),
            "terminal_status": terminal_status,
            "project_db_path": str(project_store.db_path),
        },
    )
    assert result["status"] == "skipped_failed_job"
    sites = BindingSiteStore(project_store).list_records()
    assert len(sites) == 2
    assert sites[0].extra_data["run_id"] == "old-run"
    current = next(site for site in sites if site.extra_data["run_id"] == "failed-run")
    assert Path(current.extra_data["points_path"]).is_file()
    assert Path(current.extra_data["predictions_path"]).is_file()
    assert Path(current.extra_data["pymol_script_path"]).is_file()
    assert _pocket_api(project_store).plan_prediction(
        receptor_ids=[7], profile="default"
    ).reused_receptor_ids == (7,)
    ProjectStore.clear_cached_stores()


def test_safe_archive_rejects_parent_traversal():
    memory = io.BytesIO()
    with tarfile.open(fileobj=memory, mode="w:gz") as archive:
        info = tarfile.TarInfo("../escape")
        info.size = 1
        archive.addfile(info, io.BytesIO(b"x"))
    memory.seek(0)
    with tarfile.open(fileobj=memory, mode="r:gz") as archive:
        with pytest.raises(ValueError, match="Unsafe path"):
            _safe_archive_members(archive)


def test_ensure_p2rank_installs_verified_local_archive(tmp_path, monkeypatch):
    archive_path = tmp_path / "p2rank_test.tar.gz"
    with tarfile.open(archive_path, mode="w:gz") as archive:
        for name, content, mode in (
            ("p2rank_test/prank", b"#!/bin/sh\n", 0o755),
            ("p2rank_test/bin/p2rank.jar", b"jar", 0o644),
        ):
            info = tarfile.TarInfo(name)
            info.mode = mode
            info.size = len(content)
            archive.addfile(info, io.BytesIO(content))
    checksum = hashlib.sha256(archive_path.read_bytes()).hexdigest()
    tools_home = tmp_path / "tools"
    monkeypatch.setenv("AMDOCK_TOOLS_HOME", str(tools_home))
    monkeypatch.delenv("AMDOCK_P2RANK_HOME", raising=False)
    monkeypatch.setattr("amdockvs.binding_sites.p2rank.java_major_version", lambda _command=None: 17)
    monkeypatch.setattr(
        "amdockvs.binding_sites.p2rank.find_java_command",
        lambda: Path("/fake/java"),
    )

    installed = ensure_p2rank(
        version="test",
        archive_path=archive_path,
        expected_sha256=checksum,
    )

    assert installed.installed is True
    assert installed.command.is_file()
    assert installed.command.stat().st_mode & 0o111
    assert (installed.home / "bin" / "p2rank.jar").read_bytes() == b"jar"


def test_installed_p2rank_distribution_reports_ready():
    status = p2rank_status(P2RANK_VERSION)
    if not status.installed:
        pytest.skip("P2Rank distribution is not installed in this environment.")
    assert status.java_version is not None and status.java_version >= 17
    assert status.command.is_file()


def test_the_job_marks_predicted_receptors_with_one_query_for_the_whole_run(tmp_path, monkeypatch):
    """The flag the executor cannot work out from a file, resolved without a query per receptor.

    A scope can hold thousands of receptors, so the predictions of the whole project are read
    once — and not at all when the run names its profile.
    """
    from amdockvs.binding_sites import jobs
    from amdockvs.models import MoleculeModel

    project_store = ProjectStore.open_at(tmp_path / "project.db")
    from strata_seed import seed_structure

    predicted = _as_cif(_pdb(88.5, 42.0))
    strata_add(
        project_store,
        MoleculeRecord(id=1, name="predicted", is_receptor=True, has_3d=True),
        MoleculeRecord(id=2, name="experimental", is_receptor=True, has_3d=True),
        # A repaired copy is still a prediction: its B-factors are pLDDT or OpenMM's zeros.
        MoleculeModel(molecule_id=1, slot="stored", source="alphafold_db"),
    )
    seed_structure(project_store, 1, predicted, "cif", slot="stored")
    seed_structure(project_store, 2, _pdb(23.45, 77.0), "pdb", slot="stored")

    queries = []
    real_pages = jobs.strata_pages

    def counting_pages(db, spec, **kwargs):
        queries.append(spec.table)
        return real_pages(db, spec, **kwargs)

    monkeypatch.setattr(jobs, "strata_pages", counting_pages)

    def submitted(profile):
        queries.clear()
        params = P2RankPredictionParams(
            receptor_ids=[1, 2], profile=profile, recalculate_receptor_ids=[1, 2],
            run_id="run", output_dir=str(tmp_path / "out"), p2rank_command="prank",
            java_command="java", version=P2RANK_VERSION,
        )
        chunks = list(jobs.p2rank_prediction_job.build_chunks(
            params.model_dump(mode="python"), config={"project_db": project_store},
        ))
        return {int(chunk["receptor_id"]): bool(chunk["predicted"]) for chunk in chunks}

    assert submitted("auto") == {1: True, 2: False}
    assert queries.count(TABLE_MOLECULE_MODELS) == 1  # once, not once per receptor

    for explicit in ("alphafold", "default"):
        assert submitted(explicit) == {1: False, 2: False}  # nothing to resolve, nothing read
        assert TABLE_MOLECULE_MODELS not in queries
    ProjectStore.clear_cached_stores()


def test_a_receptor_without_a_3d_structure_is_named_not_silently_dropped(tmp_path, monkeypatch):
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="1a1b_protein", is_receptor=True, has_3d=True),
        MoleculeRecord(id=8, name="no_structure", is_receptor=True, has_3d=False),
    )
    api = _pocket_api(project_store)

    plan = api.plan_prediction(receptor_ids=[7, 8], profile="default")
    assert plan.missing_structure_ids == (8,)
    assert 8 not in plan.recalculate_receptor_ids + plan.reused_receptor_ids

    # predict() is the API's only say: a scope it cannot fully run is refused, by name.
    import amdockvs.binding_sites.api as pocket_api
    monkeypatch.setattr(pocket_api, "p2rank_status", lambda: SimpleNamespace(
        installed=True, java_version=17, message="", command="prank", java_command="java"))
    api.runtime.submit_job = lambda *args, **kwargs: pytest.fail("a partial scope must not be submitted")
    for scope in ([7, 8], [8]):
        with pytest.raises(ValueError, match=r"no 3D structure.*no_structure"):
            api.predict(receptor_ids=scope, profile="default")
    ProjectStore.clear_cached_stores()


def test_the_job_names_requested_receptors_it_cannot_read(tmp_path):
    from amdockvs.binding_sites.jobs import p2rank_prediction_job

    project_store = ProjectStore.open_at(tmp_path / "project.db")
    strata_add(project_store, MoleculeRecord(id=8, name="no_structure", is_receptor=True, has_3d=False))
    params = P2RankPredictionParams(
        receptor_ids=[8], recalculate_receptor_ids=[8], run_id="run",
        output_dir=str(tmp_path / "out"), p2rank_command="prank", java_command="java",
    )
    with pytest.raises(ValueError, match=r"no 3D structure.*no_structure"):
        list(p2rank_prediction_job.chunker(params.model_dump(mode="python"), {"project_db": project_store}))
    ProjectStore.clear_cached_stores()


def _submitting_pocket_api(project_store: ProjectStore, tmp_path, monkeypatch) -> tuple[BindingSiteAPI, list]:
    """A pocket API whose P2Rank is installed and whose jobs are recorded, not run."""
    from amdockvs.binding_sites import api as api_module
    from amdockvs.binding_sites.p2rank import P2RankInstallation

    monkeypatch.setattr(api_module, "p2rank_status", lambda: P2RankInstallation(
        version=P2RANK_VERSION, home=tmp_path / "p2rank", command=tmp_path / "p2rank" / "prank",
        java_command=tmp_path / "java", installed=True, java_version=17, message="ready",
    ))
    submitted: list = []
    runtime = SimpleNamespace(
        workspace=SimpleNamespace(
            project_db=project_store, settings_manager=SimpleNamespace(settings=SimpleNamespace(executors={})),
            engine=SimpleNamespace(executor_node_resources=lambda *a, **k: ((14, 0, 8192),)),
        ),
        _require_active_project=lambda: None,
        _run_on=lambda _job, executor: executor,
        _asks=lambda _executor: {},
        get_project_resource_path=lambda _resource: tmp_path / "results" / "pockets",
        submit_job=lambda *a, **k: submitted.append(k) or f"job-{len(submitted)}",
    )
    return BindingSiteAPI(runtime), submitted


def test_prediction_submits_fixed_batches_and_resolves_auto_at_the_destination(tmp_path, monkeypatch):
    from amdockvs.binding_sites.jobs import p2rank_prediction_job
    from strata_seed import seed_structure

    store = ProjectStore.open_at(tmp_path / "project.db")
    try:
        strata_add(store, [MoleculeRecord(id=i, name=f"receptor {i}", is_receptor=True, has_3d=True)
                           for i in range(1, 17)])
        for i in range(1, 17):
            seed_structure(store, i, _pdb(23.45, 77.0), "pdb", slot="stored")
        api, submitted = _submitting_pocket_api(store, tmp_path, monkeypatch)
        api.predict(receptor_ids=list(range(1, 17)), batch_size=10)
        request, = submitted
        assert request["cpu_required"] == request["params"]["threads"] == 7
        assert request["total_chunks"] == 2
        chunks = list(p2rank_prediction_job.build_chunks(request["params"], config={"project_db": store}))
        assert [[item["receptor_id"] for item in chunk["receptors"]] for chunk in chunks] == [
            list(range(1, 11)), list(range(11, 17)),
        ]
        api.runtime.workspace.engine.executor_node_resources = lambda *a, **k: ((14, 0, 8192), (4, 0, 8192))
        api.predict(receptor_ids=list(range(1, 17)), batch_size=10)
        assert submitted[-1]["cpu_required"] == 2
    finally:
        ProjectStore.clear_cached_stores()


def test_a_named_run_refuses_to_predict_a_receptor_it_already_predicted(tmp_path, monkeypatch):
    """RR-03: a run's outputs live in one directory named after it, while its sites are only
    ever appended. Predicting a receptor twice under one run id wrote the second run's CSV and
    points over the files the first batch of sites was parsed from, leaving two batches saying
    the same run and rank with different scores and both pointing at the survivor."""
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output = tmp_path / "results" / "pockets" / "baseline" / "receptor_7"
    _write_outputs(output)
    parsed = parse_p2rank_outputs(
        output_dir=output, receptor_id=7, run_id="baseline", profile="default")
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True),
        MoleculeRecord(id=8, name="other", is_receptor=True, has_3d=True),
    )
    site = strata_add(project_store, BindingSite(**parsed[0]))
    before = int(site.id)

    api, submitted = _submitting_pocket_api(project_store, tmp_path, monkeypatch)
    with pytest.raises(ValueError, match="baseline.*already has predictions for rec"):
        api.predict(receptor_ids=[7], profile="alphafold", run_id="baseline", force=True)
    assert submitted == []
    # nothing was written on the way to refusing
    assert [int(s.id) for s in BindingSiteStore(project_store).list_records()] == [before]
    assert (output / "protein.pdb_predictions.csv").exists()

    # Another receptor joins the same named run: its own directory, nothing to overwrite.
    api.predict(receptor_ids=[8], profile="alphafold", run_id="baseline", force=True)
    # Another run id keeps its own history and its own directory, as before.
    api.predict(receptor_ids=[7], profile="alphafold", run_id="second", force=True)
    # And an unnamed run is never in the way of re-predicting.
    api.predict(receptor_ids=[7], profile="alphafold", force=True)
    assert [params["params"]["run_id"] for params in submitted][:2] == ["baseline", "second"]
    assert len(submitted) == 3
    ProjectStore.clear_cached_stores()


def test_a_run_id_is_normalized_before_it_is_checked_for_a_collision(tmp_path, monkeypatch):
    """RR-03: the params strip the run id, so a guard reading the raw text checked ` baseline `,
    found nothing under that name and then submitted under `baseline` -- straight over the
    outputs the sites of the real `baseline` were parsed from."""
    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output = tmp_path / "results" / "pockets" / "baseline" / "receptor_7"
    _write_outputs(output)
    parsed = parse_p2rank_outputs(
        output_dir=output, receptor_id=7, run_id="baseline", profile="default")
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True),
        BindingSite(**parsed[0]),
    )

    api, submitted = _submitting_pocket_api(project_store, tmp_path, monkeypatch)
    with pytest.raises(ValueError, match="baseline.*already has predictions for rec"):
        api.predict(receptor_ids=[7], profile="alphafold", run_id="  baseline  ", force=True)
    assert submitted == []
    # The same name, padded, still reaches the job as the one directory it means.
    api.predict(receptor_ids=[7], profile="alphafold", run_id="  second  ", force=True)
    assert [params["params"]["run_id"] for params in submitted] == ["second"]
    # A run id that is not a usable directory name is refused before anything is submitted.
    for bad in ("..", "../escape", "   "):
        with pytest.raises(ValueError, match="run_id must contain"):
            api.predict(receptor_ids=[7], profile="alphafold", run_id=bad, force=True)
    assert len(submitted) == 1
    ProjectStore.clear_cached_stores()


def _prediction_outputs(output_root: Path, run: str, receptor_id: int) -> Path:
    """One prediction's directory, with the four files no site row ever names beside the three
    it does — what P2Rank actually leaves behind."""
    directory = output_root / run / f"receptor_{receptor_id}"
    _write_outputs(directory)
    (directory / "params.txt").write_text("threads: 1\n", encoding="utf-8")
    (directory / "run.log").write_text("done\n", encoding="utf-8")
    (directory / "protein.pdb_residues.csv").write_text("chain,residue\n", encoding="utf-8")
    (directory / "protein.pdb").write_text("END\n", encoding="utf-8")
    return directory


def test_deleting_the_last_site_of_a_prediction_takes_its_outputs(tmp_path):
    """RR-04: pruning a run left its P2Rank outputs behind for good — nothing in the project
    referenced them, no maintenance pass covered them, and no feature could read them back."""
    from amdockvs.project.deletion import delete_binding_sites

    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output_root = tmp_path / "results" / "pockets"
    kept, pruned = _prediction_outputs(output_root, "keep", 7), _prediction_outputs(output_root, "prune", 7)
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True),
        *(
            BindingSite(**row)
            for run in ("keep", "prune")
            for row in parse_p2rank_outputs(
                output_dir=output_root / run / "receptor_7", receptor_id=7,
                run_id=run, profile="default",
            )
        ),
    )
    doomed = [
        int(site.id) for site in BindingSiteStore(project_store).list_records()
        if dict(site.extra_data or {}).get("run_id") == "prune"
    ]
    assert len(list(pruned.rglob("*"))) > len(list(pruned.glob("*")))  # files in subdirectories too

    assert delete_binding_sites(project_store, doomed) == len(doomed)

    assert not pruned.exists()  # all seven files, not only the three a row named
    assert not (output_root / "prune").exists()  # and the run's own folder
    assert kept.exists() and (kept / "run.log").exists()  # the other run is untouched
    survivors = BindingSiteStore(project_store).list_records()
    assert survivors and {dict(site.extra_data or {}).get("run_id") for site in survivors} == {"keep"}
    ProjectStore.clear_cached_stores()


def test_a_prediction_outlives_a_deletion_while_any_site_still_points_into_it(tmp_path):
    """Only the last site of a prediction takes it: one rank deleted of three leaves the files,
    and so does a site that merely carries a copy of those paths."""
    from amdockvs.project.deletion import delete_binding_sites

    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output_root = tmp_path / "results" / "pockets"
    directory = _prediction_outputs(output_root, "run", 7)
    rows = parse_p2rank_outputs(
        output_dir=directory, receptor_id=7, run_id="run", profile="default")
    extra = dict(rows[0]["extra_data"])
    strata_add(project_store, MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True))
    s1 = strata_add(project_store, BindingSite(**rows[0]))
    s2 = strata_add(project_store, BindingSite(**{**rows[0], "name": "rank 2", "source_ref": "2",
                                                  "extra_data": {**extra, "rank": 2}}))
    first, second = int(s1.id), int(s2.id)

    assert delete_binding_sites(project_store, [first]) == 1
    assert directory.exists()  # rank 2 still reads these files

    assert delete_binding_sites(project_store, [second]) == 1
    assert not directory.exists()
    ProjectStore.clear_cached_stores()


def test_deleting_a_receptor_takes_the_predictions_it_produced(tmp_path):
    """The other way sites are deleted: the receptor itself goes, through the same cascade."""
    from amdockvs.project.deletion import delete_molecules

    project_store = ProjectStore.open_at(tmp_path / "project.db")
    output_root = tmp_path / "results" / "pockets"
    mine = [_prediction_outputs(output_root, run, 7) for run in ("first", "second")]
    theirs = _prediction_outputs(output_root, "first", 8)
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="mine", is_receptor=True, has_3d=True),
        MoleculeRecord(id=8, name="theirs", is_receptor=True, has_3d=True),
        *(
            BindingSite(**row)
            for receptor_id, runs in ((7, ("first", "second")), (8, ("first",)))
            for run in runs
            for row in parse_p2rank_outputs(
                output_dir=output_root / run / f"receptor_{receptor_id}",
                receptor_id=receptor_id, run_id=run, profile="default",
            )
        ),
    )

    assert delete_molecules(project_store, [7]) == 1

    assert not any(directory.exists() for directory in mine)  # every run it ever produced
    assert theirs.exists()  # the other receptor keeps its own, in a run they shared
    ProjectStore.clear_cached_stores()


def test_a_copied_project_does_not_delete_the_outputs_of_the_one_it_came_from(tmp_path):
    """A site stores the full path its outputs were written to, so the rows of a copied project
    still name the original's files. Pruning in the copy must stay inside the copy."""
    from amdockvs.project.deletion import delete_binding_sites

    original = _prediction_outputs(tmp_path / "original" / "pockets", "run", 7)
    copy_root = tmp_path / "copy"
    copy_root.mkdir()
    project_store = ProjectStore.open_at(copy_root / "project.db")
    rows = parse_p2rank_outputs(
        output_dir=original, receptor_id=7, run_id="run", profile="default")
    strata_add(project_store, MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True))
    site = strata_add(project_store, BindingSite(**rows[0]))
    site_id = int(site.id)

    assert delete_binding_sites(project_store, [site_id]) == 1
    assert original.exists() and (original / "run.log").exists()
    ProjectStore.clear_cached_stores()


def test_a_manual_site_that_kept_those_paths_keeps_the_outputs_alive(tmp_path):
    """RR-04: the scan for surviving references read P2Rank sites only, so a custom site that
    carries the same output paths — the public site API lets it — did not hold them. Deleting
    the last P2Rank site took the files that site still reads."""
    from amdockvs.project.deletion import delete_binding_sites

    project_store = ProjectStore.open_at(tmp_path / "project.db")
    directory = _prediction_outputs(tmp_path / "pockets", "run", 7)
    rows = parse_p2rank_outputs(
        output_dir=directory, receptor_id=7, run_id="run", profile="default")
    strata_add(project_store, MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True))
    s1 = strata_add(project_store, BindingSite(**rows[0]))
    # A site of the user's own, pointing at the same prediction: not "p2rank", same files.
    s2 = strata_add(project_store, BindingSite(**{**rows[0], "name": "my pocket", "source": "manual",
                                                  "source_ref": "", "extra_data": dict(rows[0]["extra_data"])}))
    predicted, manual = int(s1.id), int(s2.id)

    assert delete_binding_sites(project_store, [predicted]) == 1
    assert directory.exists() and (directory / "run.log").exists()

    # What makes a directory a candidate stays strict: only a P2Rank site in the stored layout
    # names one, so deleting the custom site that merely points there removes nothing.
    assert delete_binding_sites(project_store, [manual]) == 1
    assert directory.exists()
    ProjectStore.clear_cached_stores()


def test_pruning_a_copied_project_cleans_the_copy_and_leaves_the_original(tmp_path):
    """RR-04: a site names the folder its outputs were written to, so after the project folder
    is copied its rows still name the original's files. The root guard refused to delete those
    — correctly — but nothing then looked at the copy's own, so every native output a copied
    project holds was unreachable for good."""
    import shutil

    from amdockvs.project.deletion import delete_binding_sites

    source_root = tmp_path / "original"
    source_root.mkdir()
    original = _prediction_outputs(source_root / "pockets", "run", 7)
    project_store = ProjectStore.open_at(source_root / "project.db")
    rows = parse_p2rank_outputs(
        output_dir=original, receptor_id=7, run_id="run", profile="default")
    strata_add(
        project_store,
        MoleculeRecord(id=7, name="rec", is_receptor=True, has_3d=True),
        BindingSite(**rows[0]),
    )
    ProjectStore.clear_cached_stores()  # closed, so the copy is of a settled database

    copy_root = tmp_path / "copy"
    shutil.copytree(source_root, copy_root)
    copied = copy_root / "pockets" / "run" / "receptor_7"
    assert copied.exists()

    copy_store = ProjectStore.open_at(copy_root / "project.db")
    site = BindingSiteStore(copy_store).list_records()[0]
    site_id = int(site.id)
    # The copy's row still names the folder it was copied from.
    stored = str(dict(site.extra_data or {})["predictions_path"])
    assert str(source_root) in stored

    assert delete_binding_sites(copy_store, [site_id]) == 1

    assert not copied.exists()  # the copy's own outputs go with its last site
    assert not (copy_root / "pockets" / "run").exists()
    assert original.exists() and (original / "run.log").exists()  # the original is untouched
    ProjectStore.clear_cached_stores()
