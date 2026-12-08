"""Contract every robot package in ``darkmapper.cli.ROBOTS`` meets: ``build`` gives a navigator
whose ``frames()`` steps the simulator, with a ``Body`` and a ``GroundTruth``, and its first stop
maps one forward and one backward node."""

from pathlib import Path

import pytest

from darkmapper import cli
from darkmapper.config import RunConfig
from darkmapper.robot import Body, GroundTruth


@pytest.mark.slow
@pytest.mark.parametrize("robot", sorted(cli.ROBOTS))
def test_first_stop(robot: str, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    monkeypatch.chdir(tmp_path)  # the mapper writes state files into the cwd
    nav = cli.build(RunConfig(robot_type=robot, num_particles=4))
    assert isinstance(nav.body, Body) and isinstance(nav.truth, GroundTruth)
    assert nav.sim is not None and isinstance(nav.camera_body, int)
    frames = nav.frames()
    for _ in range(20000):
        next(frames)
        if nav.mapGraph is not None and nav.mapGraph.mapAlgorithm.poseData.stops:
            break
    assert nav.mapGraph is not None, "no stop within 20000 frames"
    pd = nav.mapGraph.mapAlgorithm.poseData
    assert pd.stops == [[0, 1]]
    assert [pd.nodes[0].faceDir, pd.nodes[1].faceDir] == [True, False]
    assert len(nav.truth.root_pose()) == 3 and nav.truth.walls()
