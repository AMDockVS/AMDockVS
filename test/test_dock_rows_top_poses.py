"""A campaign too big to bring every pose home: its scores travel, its poses stay on the host, and
only those of its best ligands are fetched at the end (`docking.tasks.top_poses`)."""
from pathlib import Path

import amdockvs.docking.engines.registry as docking_registry
import amdockvs.docking.tasks as tasks

MOL = "pose{n}\n  RDKit          3D\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n" \
      "    {n}.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n$$$$\n"

SCORES = {1: -7.0, 2: -9.0, 3: -8.0}  # the best ligands are 2 and 3


def _runner(out: Path):
    def runner(payload):
        rows = []
        for pair in payload["pairs"]:
            sdf = out / f"lig_{pair['ligand_id']}.dock.sdf"
            sdf.write_text(MOL.format(n=1) + MOL.format(n=2))
            for rank in (1, 2):
                rows.append({"receptor_molecule_id": pair["receptor_id"], "ligand_molecule_id": pair["ligand_id"],
                             "pose_rank": rank, "score": SCORES[pair["ligand_id"]] + rank - 1,
                             "pose_path": str(sdf), "extra": {"pose_index": rank - 1}})
        return rows
    return runner


def _elements(out: Path) -> list[dict]:
    common = {"receptor_path": "/r/9.pdbqt", "receptor_id": 9, "receptor_payload_id": 41}
    return [{"engine": "test_top_poses", "output_dir": str(out), "docking_run_id": 5, "common": common,
             "pairs": [{"ligand_id": n, "ligand": b"REMARK ligand\n"}]}
            for n in (1, 2, 3)]


def test_only_the_poses_of_the_best_ligands_leave_the_host(monkeypatch, tmp_path):
    monkeypatch.setattr(docking_registry, "DOCK_RUNNERS", dict(docking_registry.DOCK_RUNNERS))
    out = tmp_path / "out"
    out.mkdir()
    docking_registry.register_dock_runner("test_top_poses", _runner(out), replace=True)

    results = [tasks.dock_rows_scores(element) for element in _elements(out)]
    rows = [row for result in results for row in result["docking_results"]]
    assert len(rows) == 6 and all(row["pose_payload_id"] is None for row in rows)  # no pose travels
    assert all("_pose" not in row for row in rows)  # the locator is not a column
    assert sorted(path.name for path in out.iterdir()) == [f"lig_{n}.dock.sdf" for n in (1, 2, 3)]  # kept there

    asked = list(tasks.top_poses(results, 2))
    poses = [pose for element in asked for pose in element["poses"]]
    assert [pose["ligand_molecule_id"] for pose in poses] == [2, 2, 3, 3]  # ligand 1 stays there, best first
    assert [pose["pose_rank"] for pose in poses] == [1, 2, 1, 2]  # every pose of a chosen ligand
    assert [pose["index"] for pose in poses] == [0, 1, 0, 1]
    assert all(pose["docking_run_id"] == 5 and pose["receptor_molecule_id"] == 9 for pose in poses)

    assert len(list(tasks.top_poses(results, 3, batch=2))) == 3  # 6 poses of 3 ligands, two at a time
    fetched = tasks.fetch_poses(asked[0])["docking_poses"]
    assert [row["pose_payload_id"].data.decode().split("\n")[0] for row in fetched] == ["pose1", "pose2"] * 2
    assert fetched[0]["pose_payload_id"].group.series == "poses"
    assert "score" not in fetched[0]  # a locator's score ranked it; the row's own is already home


def test_the_fetched_pose_lands_on_the_row_the_scores_stage_already_stored(monkeypatch, tmp_path):
    from ms_flow.core.database.project import ProjectStore

    from amdockvs.docking.jobs import DockingJobSpec
    from amdockvs.project.strata_store import DockingResultStore

    monkeypatch.setattr(docking_registry, "DOCK_RUNNERS", dict(docking_registry.DOCK_RUNNERS))
    out = tmp_path / "out"
    out.mkdir()
    docking_registry.register_dock_runner("test_top_poses", _runner(out), replace=True)
    results = [tasks.dock_rows_scores(element) for element in _elements(out)]

    store = ProjectStore.open_at(tmp_path / "project.db")
    try:
        handler = DockingJobSpec.result_handler_factory({}, {"project_db": store})
        handler.write(results)  # the scores stage, as it comes home
        handler.write([tasks.fetch_poses(element) for element in tasks.top_poses(results, 2)])
        rows = DockingResultStore(store).table().to_pylist()
    finally:
        store.dispose()

    assert len(rows) == 6  # the Top-N poses updated their rows, they did not add any
    poses = {(row["ligand_molecule_id"], row["pose_rank"]): row["pose_payload_id"] for row in rows}
    assert all(poses[(ligand, rank)] for ligand in (2, 3) for rank in (1, 2))
    assert not any(poses[(1, rank)] for rank in (1, 2))  # ligand 1 was not in the Top-N
    assert {(row["ligand_molecule_id"], row["score"]) for row in rows if row["pose_rank"] == 1} == \
           {(n, SCORES[n]) for n in (1, 2, 3)}  # nothing else was touched
    assert len({poses[(2, 1)], poses[(2, 2)], poses[(3, 1)], poses[(3, 2)]}) == 4  # a payload per pose


def test_a_campaign_asked_for_its_top_n_ranks_what_it_docked_there(tmp_path, monkeypatch):
    from ms_flow.campaign import From, _check
    from ms_flow.core.database.project import ProjectStore
    from ms_flow.engine import Dir, File

    import amdockvs.docking.campaign as campaign
    from test_dock_rows_campaign import _chunks

    store = ProjectStore.open_at(tmp_path / "project.db")
    project = type("Project", (), {})()
    monkeypatch.setitem(campaign.configs, project, {"project_db": store})
    manifest = campaign.pack_rows(_chunks(File(str(tmp_path / "r.pdbqt")), Dir(str(tmp_path / "out"))),
                                  tmp_path / "t", cpu=1)
    params = campaign.DockRowsCampaignParams(output_dir=str(tmp_path / "d"), engine="vina",
                                             preparation_engine="ad4", elements=str(manifest), top_n=25)
    stages = campaign.dock_rows_campaign(params, project)
    _check(stages)  # every stage is a task, and the second reads the first
    assert [stage.name for stage in stages] == ["vs", "top"]
    assert isinstance(stages[1].source, From) and stages[1].source.args == (25,)
    every = campaign.dock_rows_campaign(params.model_copy(update={"top_n": 0}), project)
    _check(every)
    assert [stage.name for stage in every] == ["vs"]  # every pose comes home
    store.dispose()
