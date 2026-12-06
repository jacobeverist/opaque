"""The robot body as the mapper reads it.

``LocalNode``, ``MapUser`` and ``RerunLog`` take a ``Body`` instead of reading the probe and the
pose estimator. ``darkmapper.control.snake_body.SnakeBody`` implements it for the snake.
Poses are ``[x, y, angle]``; node-frame values are relative to the body's root at ``origin``.
"""

from __future__ import annotations

from typing import Any, Protocol

Pose = list[float]
Quad = list[list[float]]


class Body(Protocol):
    root_node: int  # recorded in the node state; the snake's insertion joint
    seg_length: float  # footprint and obstacle sizes
    seg_width: float
    map_size: float  # half width of a node's local map (m)
    has_odometry: bool  # True: node poses come from odometry; no step or in-place guesses
    odom_noise: float  # odometry noise, standard deviation per unit of displacement

    def est_root_pose(self) -> Pose:
        """Estimated global pose of the root."""
        ...

    def odometry_root(self) -> Pose:
        """Raw odometry pose of the root (only with ``has_odometry``)."""
        ...

    def actual_root_pose(self) -> Pose:
        """Simulator pose of the root; evaluation only."""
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

    def walls(self) -> list:
        """The wall polylines, for plots and saved state."""
        ...

    def stable_pose(self) -> Any:
        """The posture stability monitor ``MapUser.update`` consults, or None."""
        ...

    def actual_posture(self) -> list[list[float]]:
        """Simulator (x, y) points of the body; visualization only."""
        ...

    def est_posture(self) -> list[list[float]] | None:
        """Estimated global (x, y) points of the body, None before an estimate exists."""
        ...
