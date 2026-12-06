"""The robot body as the mapper reads it.

``LocalNode``, ``MapUser`` and ``RerunLog`` take a ``Body`` instead of reading the probe and the
pose estimator. ``darkmapper.robots.snake.body.SnakeBody`` implements it for the snake.
Poses are ``[x, y, angle]``; node-frame values are relative to the body's root at ``origin``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Protocol, runtime_checkable

Pose = list[float]
Quad = list[list[float]]


@dataclass
class Observation:
    """One sweep of a stop, as the mapper reads it: the robot's state when the sweep started
    and what the sweep recorded, all in the node frame (root at the origin)."""

    face: bool  # front (True) or back sweep: the footprint subset, tip and branch direction
    travel_dir: bool
    est_pose: Pose  # estimated global root pose
    posture: list[Pose]  # body poses
    footprints: list[tuple[list, list]] = field(default_factory=list)  # (all, face subset)
    contacts: list[tuple[float, float, float]] = field(default_factory=list)  # tip (angle, x, y)
    # raw odometry root pose. With it the mapper places the stop by odometry (no step or
    # in-place guesses); None without odometry
    odom_pose: Pose | None = None
    gnd_pose: Pose | None = None  # simulator root pose; evaluation only


@runtime_checkable
class Body(Protocol):
    root_node: int  # recorded in the node state; the snake's insertion joint
    seg_length: float  # footprint and obstacle sizes
    seg_width: float
    map_size: float  # half width of a node's local map (m)
    odom_noise: float  # odometry noise, standard deviation per unit of displacement

    def est_root_pose(self) -> Pose:
        """Estimated global pose of the root."""
        ...

    def posture(self, origin: Pose) -> list[Pose]:
        """Body poses in the node frame with the root at ``origin``."""
        ...

    def footprint(self, origin: Pose, direction: bool | None = None) -> list[tuple[int, Quad]]:
        """Occupied rectangles in the node frame; ``direction`` True or False keeps the front
        or back sweep subset, None all of them."""
        ...

    def tip(self, front: bool) -> tuple[float, float, float]:
        """(angle, x, y) of the front or back tip relative to the root."""
        ...

    def tip_poses(self) -> tuple[Pose, Pose]:
        """Estimated global poses of the front and back tips."""
        ...

    def stable_pose(self) -> Any:
        """The posture stability monitor ``MapUser.update`` consults, or None."""
        ...

    def est_posture(self) -> list[list[float]] | None:
        """Estimated global (x, y) points of the body, None before an estimate exists."""
        ...


@runtime_checkable
class GroundTruth(Protocol):
    """What the simulator knows and the robot does not: the evaluation channel. Plots, rerun
    logging, saved state and the fixture recorder read it; the mapper's estimates never do."""

    def root_pose(self) -> Pose:
        """Simulator global pose of the root (the frame of ``Body.est_root_pose``)."""
        ...

    def posture(self) -> list[list[float]]:
        """Simulator (x, y) points of the body."""
        ...

    def walls(self) -> list:
        """The wall polylines."""
        ...


class RunFinished(Exception):
    """Raised when the map has more than max_poses nodes; ends the run (darkmapper.cli.run)."""
