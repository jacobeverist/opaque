"""ArmBody frames, the sweep and drive motions, and a map node from a sweep in the dead-end
tube (walls at y = +-0.2, closed at x = 2.6)."""

import math

import numpy as np

from darkmapper import config
from darkmapper.control.arm_behaviors import DriveTo, Sweep, fan
from darkmapper.control.arm_body import NUM_POSTURE, ArmBody
from darkmapper.mapping.local_node import LocalNode
from darkmapper.sim.mujoco_arm import MuJoCoArm

WALLS = config.load_walls("src/darkmapper/data/short_dead_end.txt")
START = (1.5, 0.0, 0.0)  # facing the closed end, 1.1 m ahead


def make(start=START) -> tuple[MuJoCoArm, ArmBody]:
    arm = MuJoCoArm(walls=WALLS, start=start)
    return arm, ArmBody(arm, WALLS)


def run(behavior, frames: int = 5000) -> None:
    for _ in range(frames):
        if behavior.step():
            return
    raise AssertionError("behavior did not finish")


def test_frames_and_reset() -> None:
    arm, body = make()
    assert np.allclose(body.est_base_pose(), START)
    assert np.allclose(body.est_root_pose(), [1.5, 0.0, -math.pi]) or np.allclose(
        body.est_root_pose(), [1.5, 0.0, math.pi]
    )
    posture = body.posture([0.0, 0.0, 0.0])
    assert len(posture) == NUM_POSTURE
    assert posture[0][0] < 0 < posture[-1][0]  # front first, at -x of the root frame
    body.reset_pose([0.0, 0.0, 0.5])
    assert np.allclose(body.est_root_pose(), [0.0, 0.0, 0.5])
    # the estimate moves with the odometry from the reset pose
    run(DriveTo(arm, (1.8, 0.0), lambda: list(arm.odometry())))  # tip at 2.7: blocked near 1.7
    # the estimate moved by the odometry displacement, turned into the reset frame
    moved = arm.odometry()[0] - 1.5
    x, y, a = body.est_root_pose()
    assert moved > 0.1
    ex, ey = moved * math.cos(0.5 + math.pi), moved * math.sin(0.5 + math.pi)
    assert math.hypot(x - ex, y - ey) < 0.01


def test_drive_reaches_goal_and_stops_at_dead_end() -> None:
    arm, body = make((1.0, 0.0, 0.0))
    d = DriveTo(arm, (1.3, 0.0), body.est_base_pose)
    run(d)
    assert d.reached and abs(arm.base_pose()[0] - 1.3) < 0.03
    # the straight arm ahead (0.9 m from the base centre to the tip) meets the end wall
    d = DriveTo(arm, (3.0, 0.0), body.est_base_pose)
    run(d)
    assert d.blocked and 2.6 - 0.9 - 0.05 < arm.base_pose()[0] < 2.6 - 0.9 + 0.01


def test_sweep_makes_a_node_inside_the_tube() -> None:
    arm, body = make()
    node = LocalNode(body, 0, 0.05, faceDir=True, useBloom=False, useBend=False)
    sweep = Sweep(arm, fan(True), node.update, lambda: node.obstCallBack(True))
    run(sweep, frames=20000)
    assert sweep.contacts > 0
    # every link joint stayed inside the tube
    assert np.abs(arm.link_poses()[:, 1]).max() < 0.2
    hull = np.array(node.getBareHull())
    medial = np.array(node.getBestMedialAxis())
    assert len(hull) > 4 and len(medial) > 2
    # the hull spans the reach ahead of the base and the tube width
    span = hull.max(axis=0) - hull.min(axis=0)
    assert span.max() > 0.8 and span.min() < 0.6
