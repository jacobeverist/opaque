"""ArmBody frames, the sweep and drive motions, and a map node from a sweep in the dead-end
tube (walls at y = +-0.2, closed at x = 2.6)."""

import math
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

from darkmapper import config
from darkmapper.mapping.local_node import LocalNode
from darkmapper.robots.arm.behaviors import DriveTo, Sweep, fan
from darkmapper.robots.arm.body import ArmBody, ArmGroundTruth
from darkmapper.robots.arm.navigator import observe
from darkmapper.sim.mujoco_arm import MuJoCoArm

WALLS = config.load_walls(str(Path(config.__file__).parent / "data" / "short_dead_end.txt"))
START = (1.5, 0.0, 0.0)  # facing the closed end, 1.1 m ahead


def make(start=START) -> tuple[MuJoCoArm, ArmBody]:
    arm = MuJoCoArm(walls=WALLS, start=start)
    return arm, ArmBody(arm)


def finish(gen, arm, frames: int = 20000):
    """Run a frame generator to its end, stepping the simulator once per yield, as
    ``ArmNavigator.frames`` does; its return value."""
    for _ in range(frames):
        try:
            next(gen)
        except StopIteration as stop:
            return stop.value
        arm.step()
    raise AssertionError("generator did not finish")


def run(behavior, frames: int = 5000) -> None:
    finish(behavior.run(), behavior.arm, frames)


def test_frames_and_reset() -> None:
    arm, body = make()
    assert np.allclose(body.est_base_pose(), START)
    assert np.allclose(body.est_root_pose(), [1.5, 0.0, -math.pi]) or np.allclose(
        body.est_root_pose(), [1.5, 0.0, math.pi]
    )
    posture = body.posture([0.0, 0.0, 0.0])
    assert len(posture) == 2 * arm.params.num_links + 2
    assert posture[0][0] < 0 < posture[-1][0]  # front first, at -x of the root frame
    body.reset_pose([0.0, 0.0, 0.5])
    assert np.allclose(body.est_root_pose(), [0.0, 0.0, 0.5])
    # the estimate moves with the odometry from the reset pose
    run(DriveTo(arm, (1.8, 0.0), lambda: list(arm.odometry())))  # tip 1.02 ahead: blocked near 1.58
    # the estimate moved by the odometry displacement, turned into the reset frame
    moved = arm.odometry()[0] - 1.5
    x, y, a = body.est_root_pose()
    assert moved > 0.05
    ex, ey = moved * math.cos(0.5 + math.pi), moved * math.sin(0.5 + math.pi)
    assert math.hypot(x - ex, y - ey) < 0.01


def test_drive_reaches_goal_and_stops_at_dead_end() -> None:
    arm, body = make((1.0, 0.0, 0.0))
    d = DriveTo(arm, (1.3, 0.0), body.est_base_pose)
    run(d)
    assert d.reached and abs(arm.base_pose()[0] - 1.3) < 0.03
    # the straight front arm (1.02 m from the base centre to the tip) meets the end wall
    d = DriveTo(arm, (3.0, 0.0), body.est_base_pose)
    run(d)
    assert d.blocked and 2.6 - 1.02 - 0.05 < arm.base_pose()[0] < 2.6 - 1.02 + 0.01


def test_sweep_makes_a_node_inside_the_tube() -> None:
    arm, body = make()
    obs = finish(observe(arm, body, ArmGroundTruth(arm, body, WALLS), True, True), arm)
    node = LocalNode(body, 0, 0.05, useBloom=False, useBend=False, obs=obs)
    assert obs.contacts and obs.footprints
    # the node frame is the base (Body.stable_base), not a frame fitted to the posture
    assert node.getLocalGPACPose() == [0.0, 0.0, 0.0]
    assert np.allclose(node.getGlobalGPACPose(), node.getEstPose())
    # the stable posture is the base axis, front tip first, not the arms' measured chain
    axis = np.asarray(node.correctedPosture)
    assert len(axis) == len(obs.posture)
    assert np.allclose(axis[:, 1], 0.0) and np.all(np.diff(axis[:, 0]) > 0)
    # every link joint stayed inside the tube
    assert np.abs(arm.link_poses()[:, 1]).max() < 0.2
    hull = np.array(node.getBareHull())
    medial = np.array(node.getBestMedialAxis())
    assert len(hull) > 4 and len(medial) > 2
    # the hull spans the reach ahead of the base and the tube width
    span = hull.max(axis=0) - hull.min(axis=0)
    assert span.max() > 0.8 and span.min() < 0.6
    # one event per target end, in order, with the joint state at the end; the node keeps them
    assert len(obs.events) == len(fan(True, arm.params.num_links))
    outcomes = [e["outcome"] for e in obs.events]
    assert outcomes.count("contact") == len(obs.contacts)
    assert {o: outcomes.count(o) for o in set(outcomes)} == {
        o.value: c for o, c in node_ends(arm, body).items()
    }
    assert all(e["angles"].shape == (2 * arm.params.num_links,) for e in obs.events)
    assert node.events == obs.events
    times = [e["time"] for e in obs.events]
    assert times == sorted(times)


def node_ends(arm, body):
    """The target ends of the same sweep repeated from the same start, from ``Sweep.ends``."""
    arm2, _ = make()
    sweep = Sweep(arm2, fan(True, arm2.params.num_links), lambda: None, lambda: None)
    run(sweep, 20000)
    return sweep.ends


def sweep_stop(arm, mapper, faces=(True, False)) -> None:
    """Sweep nodes at one stop, loaded into the mapper."""
    for face in faces:
        mapper.add_observation(finish(observe(arm, mapper.body, mapper.truth, face, True), arm))
    mapper.pairDone()
    mapper.localizePose()


@pytest.mark.slow
def test_two_stops_use_odometry(tmp_path, monkeypatch) -> None:
    from darkmapper.config import RunConfig
    from darkmapper.mapping.map_user import MapUser

    monkeypatch.chdir(tmp_path)  # nodes are saved to the working directory
    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    arm, body = make((1.0, 0.0, 0.0))
    truth = ArmGroundTruth(arm, body, WALLS)
    mapper = MapUser(body, truth, args=RunConfig(num_particles=4))
    sweep_stop(arm, mapper)
    body.reset_pose(mapper.getMaxPose())
    # 0.3 m back, away from the closed end, in the frame of the estimate (the map's)
    x, y, _ = body.est_base_pose()
    run(DriveTo(arm, (x - 0.3, y), body.est_base_pose))
    sweep_stop(arm, mapper)

    pd = mapper.mapAlgorithm.poseData
    assert pd.numNodes == 4
    assert pd.stops == [[0, 1], [2, 3]]
    assert pd.odomDeltas[0] is None and np.hypot(*pd.odomDeltas[2][:2]) == pytest.approx(
        0.3, abs=0.02
    )
    hyp = mapper.mapAlgorithm.mapState
    poses = [np.array(hyp.getNodePose(i)) for i in range(4)]
    # the two sweeps of a stop share a pose
    assert np.allclose(poses[0], poses[1]) and np.allclose(poses[2], poses[3])
    # the second stop is placed back from the first. Localization fits the medial axes, which
    # in a straight tube do not fix the position along it, and pulls the stops together:
    # 0.18 m for 0.3 m of odometry with seed 0
    gap = np.hypot(*(poses[2] - poses[0])[:2])
    assert 0.1 < gap < 0.35


def test_back_arm_sweeps_behind() -> None:
    """The backward sweep moves only the back arm, behind the base, and ends with it straight."""
    arm, body = make()
    front = []

    def sample() -> None:
        front.append(np.abs(arm.arm_angles()[:6]).max())

    obs = finish(observe(arm, body, ArmGroundTruth(arm, body, WALLS), False, True), arm)
    node = LocalNode(body, 1, 0.05, useBloom=False, useBend=False, obs=obs)
    sweep = Sweep(arm, fan(False, arm.params.num_links), sample, lambda: None)
    for _ in sweep.run():
        arm.step()
    assert obs.contacts and max(front) < 0.1
    links = arm.link_poses()
    assert (links[6:, 0] < START[0]).all() and np.abs(links[:, 1]).max() < 0.2
    assert np.abs(arm.arm_angles()).max() < 0.05
    # the backward node's hull lies behind the base (the root frame's +x)
    hull = np.array(node.getBareHull())
    assert len(hull) > 4 and hull[:, 0].mean() > 0


def test_arms_stay_on_their_side() -> None:
    """While sweeping in the tube, neither arm crosses the base into the other arm's side
    (the back of the base for the front arm, and the reverse)."""
    for face in (True, False):
        arm, _body = make()
        sweep = Sweep(arm, fan(face, arm.params.num_links), lambda: None, lambda: None)
        deepest = 1.0
        for _ in sweep.run():
            arm.step()
            x = arm.link_poses()[:, 0] - START[0]
            deepest = min(deepest, x[:6].min() if face else -x[6:].max())
        assert deepest > -0.12  # within the base disk


@pytest.mark.slow
def test_repeated_sweep_adds_to_its_node(tmp_path, monkeypatch) -> None:
    from darkmapper.config import RunConfig
    from darkmapper.mapping.map_user import MapUser

    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    from darkmapper.mapping.local_node import LocalNode

    calls = []
    add_sweep = LocalNode.add_sweep

    def counting(node, obs):
        calls.append(node.nodeID)
        add_sweep(node, obs)

    monkeypatch.setattr(LocalNode, "add_sweep", counting)
    arm, body = make((1.0, 0.0, 0.0))
    mapper = MapUser(body, ArmGroundTruth(arm, body, WALLS), args=RunConfig(num_particles=4))
    sweep_stop(arm, mapper, faces=(True, False, True))
    assert mapper.mapAlgorithm.poseData.stops == [[0, 1]] and len(mapper.localNodes) == 2
    assert calls == [0, 1, 0]  # the second front sweep goes into node 0


def test_drive_to_ends_when_the_base_moves_without_closing_on_the_goal() -> None:
    """A base that keeps moving but never gets closer (sliding along a wall) is blocked."""
    arm: Any = SimpleNamespace(
        params=SimpleNamespace(num_joints=12),
        dt=1.0 / 60.0,
        set_arm_targets=lambda t: None,
        set_base_velocity=lambda vx, vy, wz: None,
        base_speed=lambda: 0.1,
    )
    d = DriveTo(arm, (0.3, 0.0), lambda: [0.0, 0.0, 0.0])
    frames = sum(1 for _ in d.run())
    assert d.blocked and not d.reached
    assert frames < 300
