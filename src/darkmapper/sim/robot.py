"""Robot description and the simulator interface used by control code."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Protocol

import numpy as np

FRAME_DT = 1.0 / 60.0
SUBSTEPS = 4


@dataclass(frozen=True)
class RobotParams:
    """Snake geometry and actuation, defaults from the legacy Bullet probe."""

    num_segs: int = 40
    seg_length: float = 0.15
    seg_height: float = 0.1
    seg_width: float = 0.15
    seg_mass: float = 1.0
    friction: float = 1.0
    linear_damping: float = 0.8  # Bullet convention: fraction of velocity lost per second
    joint_limit: float = math.pi / 2
    max_torque: float = 1000.0  # Bullet motor impulse per 1/240 s substep
    servo_time: float = 0.1  # target velocity = (target - angle) / servo_time

    @property
    def num_joints(self) -> int:
        return self.num_segs - 1


def impulse_to_torque(impulse: float | np.ndarray) -> float | np.ndarray:
    """Bullet hinge motor impulse per substep to an equivalent torque limit (N m)."""
    return impulse * SUBSTEPS / FRAME_DT


class SnakeRobot(Protocol):
    """Proprioceptive interface. Ground truth is only available through ``link_poses``."""

    params: RobotParams

    def step(self) -> None:
        """Advance one control frame (1/60 s)."""
        ...

    def set_joint_targets(self, targets: np.ndarray) -> None: ...

    def set_joint_force_limits(self, limits: np.ndarray) -> None:
        """Per-joint motor limits in Bullet impulse units (see ``impulse_to_torque``)."""
        ...

    def joint_angles(self) -> np.ndarray: ...

    def joint_angle(self, i: int) -> float: ...

    def joint_targets(self) -> np.ndarray: ...

    def joint_force_limits(self) -> np.ndarray: ...

    def link_poses(self) -> np.ndarray:
        """Ground-truth segment centres and headings, shape (num_segs, 3)."""
        ...
