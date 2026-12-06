"""Base motion, arm contact and odometry of the MuJoCo base + arm model."""

import math

import numpy as np

from darkmapper.sim.mujoco_arm import ArmParams, MuJoCoArm


def drive(arm: MuJoCoArm, target: np.ndarray, frames: int = 600) -> None:
    for _ in range(frames):
        x, y, yaw = arm.base_pose()
        dx, dy = target[0] - x, target[1] - y
        c, s = math.cos(yaw), math.sin(yaw)
        dyaw = (target[2] - yaw + math.pi) % (2 * math.pi) - math.pi
        arm.set_base_velocity(2.0 * (c * dx + s * dy), 2.0 * (-s * dx + c * dy), 2.0 * dyaw)
        arm.step()


def test_base_reaches_commanded_pose() -> None:
    arm = MuJoCoArm()
    target = np.array([0.5, -0.3, 0.8])
    drive(arm, target)
    x, y, yaw = arm.base_pose()
    assert math.hypot(x - target[0], y - target[1]) < 0.01
    assert abs(yaw - target[2]) < math.radians(1.0)


def test_arm_stops_at_wall_with_joint_error() -> None:
    # wall 0.5 m to the left of the base; the front arm (0.9 m) swings into it
    wall = [np.array([[-2.0, 0.5], [2.0, 0.5]])]
    arm = MuJoCoArm(walls=wall)
    free = MuJoCoArm()
    for a in (arm, free):
        a.set_arm_targets([math.pi / 2, 0, 0, 0, 0, 0] + [0.0] * 6)  # front arm, back straight
        for _ in range(300):
            a.step()
    assert free.arm_errors().max() < 0.05
    assert arm.arm_errors().max() > 0.3  # the outer joints yield and fold along the wall
    assert arm.link_poses()[:, 1].max() < 0.5


def test_odometry_noise() -> None:
    def run(noise: float) -> float:
        arm = MuJoCoArm(ArmParams(odom_noise=noise), seed=1)
        drive(arm, np.array([1.0, 0.0, 0.0]), frames=300)
        drive(arm, np.array([1.0, 0.5, 1.5]), frames=300)
        return float(np.hypot(*(arm.odometry()[:2] - arm.base_pose()[:2])))

    assert run(0.0) < 1e-6
    assert run(0.2) > 1e-3
