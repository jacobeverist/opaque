"""The arm's hardware boundary (``darkmapper.robots.arm.io``): the motions and the sweep
observation run on any ``ArmIO``, here a kinematic double with no physics, and the control
modules import nothing from the simulator."""

import ast
import math
from collections.abc import Sequence
from pathlib import Path

import numpy as np

import darkmapper.robots.arm as arm_pkg
from darkmapper.config import RunConfig
from darkmapper.robots.arm.behaviors import DriveTo, Sweep, fan
from darkmapper.robots.arm.body import ArmBody, ArmGroundTruth
from darkmapper.robots.arm.io import SimArm
from darkmapper.robots.arm.navigator import ArmNavigator, observe
from darkmapper.sim.mujoco_arm import ArmParams, MuJoCoArm
from darkmapper.skills import Outcome

MAX_TURN = 0.1  # rad per step


class KinematicArm:
    """Joints move toward their targets by at most ``MAX_TURN`` per step, the base moves by its
    velocity command; no walls, so nothing is ever touched. Odometry is exact."""

    dt = 1.0 / 60.0

    def __init__(self) -> None:
        self.params = ArmParams()
        self.time = 0.0
        self._angles = np.zeros(self.params.num_joints)
        self._targets = np.zeros(self.params.num_joints)
        self._cmd = np.zeros(3)
        self._pose = np.zeros(3)

    def joint_names(self) -> list[str]:
        return self.params.joint_names()

    def set_base_velocity(self, vx: float, vy: float, wz: float) -> None:
        self._cmd[:] = (vx, vy, wz)

    def set_arm_targets(self, angles: Sequence[float]) -> None:
        self._targets[:] = angles

    def step(self) -> None:
        self._angles += np.clip(self._targets - self._angles, -MAX_TURN, MAX_TURN)
        vx, vy, wz = self._cmd
        c, s = math.cos(self._pose[2]), math.sin(self._pose[2])
        self._pose += (self.dt * (c * vx - s * vy), self.dt * (s * vx + c * vy), self.dt * wz)
        self.time += self.dt

    def arm_angles(self) -> np.ndarray:
        return self._angles.copy()

    def arm_targets(self) -> np.ndarray:
        return self._targets.copy()

    def arm_errors(self) -> np.ndarray:
        return np.abs(self._targets - self._angles)

    def arm_efforts(self) -> np.ndarray:
        return np.zeros(self.params.num_joints)

    def odometry(self) -> np.ndarray:
        return self._pose.copy()

    def mount_force(self) -> np.ndarray | None:
        return None

    def base_speed(self) -> float:
        return float(math.hypot(*self._cmd[:2]))

    def base_pose(self) -> np.ndarray:
        return self._pose.copy()

    def link_poses(self) -> np.ndarray:
        return np.zeros((self.params.num_joints, 3))

    def link_wall_contacts(self) -> set[int]:
        return set()

    def wall_contacts(self) -> np.ndarray:
        return np.zeros((0, 3))


def finish(gen, arm: SimArm, steps: int = 20000):
    for _ in range(steps):
        try:
            next(gen)
        except StopIteration as stop:
            return stop.value
        arm.step()
    raise AssertionError("generator did not finish")


def test_simulator_and_double_are_sim_arms() -> None:
    arms: list[SimArm] = [MuJoCoArm(), KinematicArm()]  # pyright checks the protocol
    for arm in arms:
        assert len(arm.joint_names()) == arm.params.num_joints


def test_sweep_settles_every_target_in_free_space() -> None:
    arm = KinematicArm()
    sweep = Sweep(arm, fan(True, arm.params.num_links), lambda: None, lambda: None)
    finish(sweep.run(), arm)
    assert sweep.outcome is Outcome.DONE
    assert set(sweep.ends) == {Outcome.SETTLED}


def test_drive_reaches_goal_on_odometry() -> None:
    arm = KinematicArm()
    drive = DriveTo(arm, (0.3, 0.0), lambda: arm.odometry().tolist())
    finish(drive.run(), arm)
    assert drive.outcome is Outcome.REACHED


def test_reset_after_a_stop_keeps_the_base_motion_during_the_stop(monkeypatch) -> None:
    """The estimate after a stop is the stop's map pose moved by the odometry since the stop's
    first sweep, so a base turned by a braced arm keeps its heading."""
    monkeypatch.setenv("DARKMAPPER_STRICT", "0")
    arm = KinematicArm()
    nav = ArmNavigator(arm, [], RunConfig())
    gen = nav.observe(True, True)
    next(gen)  # the stop's first sweep records the odometry
    gen.close()
    arm._pose[:] = (0.0, 0.0, 1.1)  # the base turned 1.1 rad in place during the stop
    nav.reset_pose([2.0, 1.0, 0.5])  # the map's (root) pose of the stop
    x, y, yaw = nav.body.est_root_pose()
    assert math.hypot(x - 2.0, y - 1.0) < 1e-9
    assert abs(yaw - 1.6) < 1e-9


def test_observe_without_physics() -> None:
    arm = KinematicArm()
    body = ArmBody(arm)
    obs = finish(observe(arm, body, ArmGroundTruth(arm, body, []), True, True), arm)
    assert obs.footprints and not obs.contacts


def test_control_modules_do_not_import_the_simulator() -> None:
    """Only ``make_arm`` (``robots/arm/__init__.py``) builds the simulated arm."""
    root = Path(arm_pkg.__file__).parent
    for name in ("behaviors", "body", "detectors", "io", "navigator", "skills"):
        tree = ast.parse((root / f"{name}.py").read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module:
                assert not node.module.startswith("darkmapper.sim"), (name, node.module)
            if isinstance(node, ast.Import):
                assert all(not a.name.startswith(("mujoco", "darkmapper.sim")) for a in node.names)
