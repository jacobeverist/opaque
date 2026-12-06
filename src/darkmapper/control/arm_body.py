"""``darkmapper.robot.Body`` for the base + arm robot (``darkmapper.sim.mujoco_arm``).

Frames follow the snake's so the mapper needs no changes:

- the root is the base centre with its x axis pointing backward (the snake's joint 19 frame has
  the front at -x), so root yaw = base yaw + pi;
- the posture is 39 points along the base axis from the front (index 0) to the back, spanning
  the arm's reach, with angle 0 in the root frame, as a straight snake's joint poses;
- the footprint is the base, as a square, plus one rectangle per arm link.

The estimated pose is the odometry, corrected by ``reset_pose``.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from darkmapper.geometry.pose import Pose
from darkmapper.perception.local_maps import Quad

NUM_POSTURE = 39


def _wrap(a: float) -> float:
    return (a + math.pi) % (2.0 * math.pi) - math.pi


def _rect(x0: float, y0: float, a: float, length: float, width: float) -> Quad:
    """Counter-clockwise rectangle from (x0, y0) along heading ``a``."""
    c, s = math.cos(a), math.sin(a)
    w = width / 2
    return [
        [x0 + w * s, y0 - w * c],
        [x0 + length * c + w * s, y0 + length * s - w * c],
        [x0 + length * c - w * s, y0 + length * s + w * c],
        [x0 - w * s, y0 + w * c],
    ]


class ArmBody:
    def __init__(self, arm: Any, walls: list):
        self.arm = arm
        p = arm.params
        self.root_node = 0
        self.seg_length = p.link_length
        self.seg_width = p.link_width
        self.reach = max(p.base_radius, p.num_links * p.link_length)  # arm mounted at the centre
        self.map_size = self.reach + 2.0
        self.has_odometry = True
        self.odom_noise = p.odom_noise
        self._walls = walls
        # estimate = correction composed with the odometry, both as root poses
        self._correction = [0.0, 0.0, 0.0]

    # poses ---------------------------------------------------------------------------------
    def odometry_root(self) -> list[float]:
        return self._odom_root()

    def _odom_root(self) -> list[float]:
        x, y, yaw = self.arm.odometry()
        return [float(x), float(y), _wrap(float(yaw) + math.pi)]

    def est_root_pose(self) -> list[float]:
        return Pose(self._correction).local_offset_to_global(self._odom_root())

    def est_base_pose(self) -> list[float]:
        """Estimated (x, y, yaw) of the base, yaw along its forward direction."""
        x, y, a = self.est_root_pose()
        return [x, y, _wrap(a + math.pi)]

    def reset_pose(self, pose: list[float]) -> None:
        """Make the estimate ``pose`` now; later odometry moves it from there."""
        odom = self._odom_root()
        frame = Pose(pose)
        # correction such that correction * odom = pose
        inv = Pose(odom).global_pose_to_local([0.0, 0.0, 0.0])
        self._correction = frame.local_offset_to_global(inv)

    def actual_root_pose(self) -> list[float]:
        x, y, yaw = self.arm.base_pose()
        return [float(x), float(y), _wrap(float(yaw) + math.pi)]

    # body in the node frame ----------------------------------------------------------------
    def posture(self, origin: list[float]) -> list[list[float]]:
        frame = Pose(origin)
        xs = np.linspace(-self.reach, self.reach, NUM_POSTURE)
        return [frame.local_offset_to_global([float(x), 0.0, 0.0]) for x in xs]

    def _links(self) -> list[tuple[float, float, float]]:
        """(x, y, heading) of each link's joint in the root frame at the origin."""
        heading = math.pi  # base forward is -x in the root frame
        out = []
        x = y = 0.0
        L = self.seg_length
        for a in self.arm.arm_angles():
            heading = _wrap(heading + float(a))
            out.append((x, y, heading))
            x, y = x + L * math.cos(heading), y + L * math.sin(heading)
        return out

    def footprint(self, origin: list[float], direction: bool | None = None) -> list:
        frame = Pose(origin)

        def to_node(q: Quad) -> Quad:
            return [list(frame.local_to_global(p)) for p in q]

        r = self.arm.params.base_radius
        quads: list[tuple[int, Quad]] = []
        if direction is None:
            quads.append((-1, to_node(_rect(-r, 0.0, 0.0, 2 * r, 2 * r))))
        for i, (x, y, h) in enumerate(self._links()):
            quads.append((i, to_node(_rect(x, y, h, self.seg_length, self.seg_width))))
        return quads

    def tip(self, front: bool) -> tuple[float, float, float]:
        """(angle, x, y) of the arm tip in the root frame; the arm has one tip."""
        x, y, h = self._links()[-1]
        L = self.seg_length
        return h, x + L * math.cos(h), y + L * math.sin(h)

    def tip_poses(self) -> tuple[list[float], list[float]]:
        est = Pose(self.est_root_pose())
        front = est.local_offset_to_global([-self.reach, 0.0, 0.0])
        back = est.local_offset_to_global([self.reach, 0.0, 0.0])
        return front, back

    def walls(self) -> list:
        return self._walls

    def stable_pose(self) -> None:
        return None

    # visualization -------------------------------------------------------------------------
    def _chain(self, root: list[float]) -> list[list[float]]:
        frame = Pose(root)
        pts = [frame.local_to_global([x, y]) for x, y, _ in self._links()]
        pts.append(frame.local_to_global(list(self.tip(True)[1:])))
        return [[float(p[0]), float(p[1])] for p in pts]

    def actual_posture(self) -> list[list[float]]:
        return self._chain(self.actual_root_pose())

    def est_posture(self) -> list[list[float]] | None:
        return self._chain(self.est_root_pose())
