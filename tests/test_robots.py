"""Contract every robot package in ``darkmapper.cli.ROBOTS`` meets: ``build`` gives a navigator
whose ``frames()`` steps the simulator, with a ``Body`` and a ``GroundTruth``, and its first stop
maps one forward and one backward node."""

from pathlib import Path

import pytest

from darkmapper import cli
from darkmapper.config import RunConfig
from darkmapper.robot import Body, GroundTruth, Piece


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
    # the posture has the length of the body's own chain, estimated and simulated alike
    zero = [0.0, 0.0, 0.0]
    posture = nav.body.posture(zero)
    assert len(posture) >= 4 and all(len(p) == 3 for p in posture)
    assert len(nav.truth.posture()) == len(posture)
    est = nav.body.est_posture()
    assert est is None or len(est) == len(posture)
    # footprint pieces name their part; a face subset is part of the full footprint
    full = nav.body.footprint(zero)
    assert full and all(isinstance(p, Piece) and len(p.quad) == 4 for p in full)
    keys = {(p.part, p.item) for p in full}
    for face in (True, False):
        sub = nav.body.footprint(zero, face)
        assert sub and {(p.part, p.item) for p in sub} <= keys
