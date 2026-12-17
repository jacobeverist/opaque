"""The arm robot's hardware boundary: what the control code (``behaviors``, ``body``,
``skills``, ``navigator``) may read from and command on the robot. ``darkmapper.sim.mujoco_arm``
implements it in simulation; a hardware driver implements the same methods (``doc/ros2.md``).

- ``ArmSpec``: the robot's constants as the control and mapping code assume them.
- ``ArmIO``: commands, sensors and the control step, all available on a physical robot.
- ``ArmTruth``: simulator-only state (actual poses, contact labels) for evaluation, plots and
  ground truth; control code must not read it.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Protocol

import numpy as np


class ArmSpec(Protocol):
    @property
    def num_links(self) -> int: ...  # links per arm
    @property
    def num_joints(self) -> int: ...  # joints of both arms, the front arm's first
    @property
    def base_radius(self) -> float: ...
    @property
    def link_length(self) -> float: ...
    @property
    def link_width(self) -> float: ...
    @property
    def odom_noise(self) -> float: ...  # odometry noise the estimator assumes, per metre
    @property
    def latency(self) -> int: ...  # control steps before a command reaches the actuators


class ArmIO(Protocol):
    """Commands, sensors and the control step of the base + two-arm robot.

    ``step`` advances one control period of ``dt`` seconds: the commands set before it act
    during the period, and the sensors read after it describe its end. In simulation it steps
    the physics; on hardware it waits for the next control period and reads the sensors. The
    run is lockstep: mapping runs between control steps while the robot stands still between
    sweeps, as a physical stop-and-sweep robot also does.
    """

    @property
    def params(self) -> ArmSpec: ...
    @property
    def dt(self) -> float: ...  # control period (s)

    time: float  # seconds since start, advanced by ``step``

    def joint_names(self) -> list[str]: ...  # arm joints in command order

    def set_base_velocity(self, vx: float, vy: float, wz: float) -> None: ...  # base frame
    def set_arm_targets(self, angles: Sequence[float]) -> None: ...  # rad, per arm joint
    def step(self) -> None: ...

    def arm_angles(self) -> np.ndarray: ...  # measured joint angles (rad)
    def arm_targets(self) -> np.ndarray: ...  # the commanded angles
    def arm_errors(self) -> np.ndarray: ...  # |target - measured angle|
    def arm_efforts(self) -> np.ndarray: ...  # joint torque (N m)
    def odometry(self) -> np.ndarray: ...  # base (x, y, yaw) from wheel odometry
    # wall force on each arm at its mount, base frame (N): front (x, y), back (x, y); None
    # without the mount force sensors
    def mount_force(self) -> np.ndarray | None: ...
    def base_speed(self) -> float: ...  # base translational speed (m/s)


class ArmTruth(Protocol):
    """Simulator-only state: evaluation, plots and ground truth."""

    def base_pose(self) -> np.ndarray: ...  # actual base (x, y, yaw)
    def link_poses(self) -> np.ndarray: ...  # actual (x, y, heading) of each link's joint
    def link_wall_contacts(self) -> set[int]: ...  # links touching a wall
    def wall_contacts(self) -> np.ndarray: ...  # (link, x, y) per wall contact, -1 the base


class SimArm(ArmIO, ArmTruth, Protocol):
    """A simulated arm: the hardware interface plus ground truth."""
