"""``darkmapper.robot.Body`` for the base + two-arm robot (``darkmapper.sim.mujoco_arm``).

Frames follow the snake's so the mapper needs no changes:

- the root is the base centre with its x axis pointing backward (the snake's joint 19 frame has
  the front at -x), so root yaw = base yaw + pi;
- the posture is the arms' chain from the front tip (index 0) to the back tip: 2 * num_links + 2
  points, the front arm's tip and link starts (reversed), then the back arm's link starts and
  tip. A pose's angle is the direction of the body toward the back (0 for straight arms), as a
  snake's joint poses;
- the front arm plays the snake's front half and the back arm its back half: the forward sweep
  footprint is the front arm's links, the backward one the back arm's, and the tips are the
  arms' tips;
- the footprint is the base, as a square, plus one rectangle per arm link;
- a node's frame is the root itself (``stable_base``): the mapper's node pose is the estimated
  base pose, and the two nodes of a stop share it. The snake's GPAC frame, fitted to the
  posture, is for a body without a stable base.

The estimated pose is the odometry, corrected by ``reset_pose``.
"""

from __future__ import annotations

import math

from darkmapper.geometry.pose import Pose
from darkmapper.robot import Piece, Quad
from darkmapper.robots.arm.io import ArmIO, ArmTruth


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
    def __init__(self, arm: ArmIO):
        self.arm = arm
        p = arm.params
        self.seg_length = p.link_length
        self.seg_width = p.link_width
        self.reach = p.base_radius + p.num_links * p.link_length  # centre to a straight arm's tip
        self.map_size = self.reach + 2.0
        self.odom_noise = p.odom_noise
        self.stable_base = True  # node frame = the base (root) frame, not a posture fit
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

    # body in the node frame ----------------------------------------------------------------
    def posture(self, origin: list[float]) -> list[list[float]]:
        """Poses of the arm chain in the node frame with the root at ``origin``, front tip
        first."""
        front, back = self._links(True), self._links(False)
        tf, tb = self.tip(True), self.tip(False)
        # (x, y, direction toward the back): the front arm's headings point away from the base
        pts = [(tf[1], tf[2], _wrap(tf[0] + math.pi))]
        pts += [(x, y, _wrap(h + math.pi)) for x, y, h in front[::-1]]
        pts += [(x, y, h) for x, y, h in back]
        pts.append((tb[1], tb[2], tb[0]))
        return [Pose(origin).local_offset_to_global(list(q)) for q in pts]

    def axis_posture(self, origin: list[float]) -> list[list[float]]:
        """The base axis as a posture: the chain of ``posture`` with both arms straight, front
        tip first, in the node frame with the root at ``origin``. A node's stable posture
        (``Observation.corrected_posture``): it orients the node's medial axes front to back and
        stands in for a hull that gives no skeleton, which with the arms' measured chain would
        depend on how the arms are bent when the sweep starts."""
        p = self.arm.params
        r, n, L = p.base_radius, p.num_links, self.seg_length
        xs = [-(r + k * L) for k in range(n, -1, -1)] + [r + k * L for k in range(n + 1)]
        return [Pose(origin).local_offset_to_global([x, 0.0, 0.0]) for x in xs]

    def _links(self, front: bool) -> list[tuple[float, float, float]]:
        """(x, y, heading) of each link's joint of the front or back arm in the root frame at
        the origin (base forward is -x)."""
        p = self.arm.params
        n = p.num_links
        angles = self.arm.arm_angles()
        angles = angles[:n] if front else angles[n:]
        r = p.base_radius
        x, y, heading = (-r, 0.0, math.pi) if front else (r, 0.0, 0.0)
        out = []
        L = self.seg_length
        for a in angles:
            heading = _wrap(heading + float(a))
            out.append((x, y, heading))
            x, y = x + L * math.cos(heading), y + L * math.sin(heading)
        return out

    def footprint(self, origin: list[float], direction: bool | None = None) -> list:
        r = self.arm.params.base_radius
        pieces: list[Piece] = []
        if direction is None:
            pieces.append(Piece("base", 0, _rect(-r, 0.0, 0.0, 2 * r, 2 * r)))
        for part, front in (("front", True), ("back", False)):
            if direction is not None and direction != front:
                continue
            for j, (x, y, h) in enumerate(self._links(front)):
                pieces.append(Piece(part, j, _rect(x, y, h, self.seg_length, self.seg_width)))
        pts = Pose(origin).local_points_to_global([p for piece in pieces for p in piece.quad])
        return [Piece(pc.part, pc.item, pts[4 * k : 4 * k + 4]) for k, pc in enumerate(pieces)]

    def tip(self, front: bool) -> tuple[float, float, float]:
        """(angle, x, y) of the front or back arm's tip in the root frame."""
        x, y, h = self._links(front)[-1]
        L = self.seg_length
        return h, x + L * math.cos(h), y + L * math.sin(h)

    def tip_poses(self) -> tuple[list[float], list[float]]:
        est = Pose(self.est_root_pose())
        front = est.local_offset_to_global([-self.reach, 0.0, 0.0])
        back = est.local_offset_to_global([self.reach, 0.0, 0.0])
        return front, back

    def est_posture(self) -> list[list[float]] | None:
        return [p[:2] for p in self.posture(self.est_root_pose())]


class ArmGroundTruth:
    """``darkmapper.robot.GroundTruth`` for the arm robot, read from the simulator."""

    def __init__(self, arm: ArmTruth, body: ArmBody, walls: list):
        self.arm = arm
        self.body = body
        self._walls = walls

    def root_pose(self) -> list[float]:
        x, y, yaw = self.arm.base_pose()
        return [float(x), float(y), _wrap(float(yaw) + math.pi)]

    def posture(self) -> list[list[float]]:
        return [p[:2] for p in self.body.posture(self.root_pose())]

    def walls(self) -> list:
        return self._walls

    def footprint(self) -> list[Piece]:
        """The robot's footprint in the world from the simulator's true base and link poses
        (``ArmBody.footprint`` places the measured joint angles instead), the same pieces in
        the same order."""
        p = self.body.arm.params
        r, n = p.base_radius, p.num_links
        L, W = self.body.seg_length, self.body.seg_width
        base = Pose(self.root_pose()).local_points_to_global(_rect(-r, 0.0, 0.0, 2 * r, 2 * r))
        pieces = [Piece("base", 0, base)]
        links = self.arm.link_poses()
        for part, rows in (("front", links[:n]), ("back", links[n:])):
            for j, (x, y, h) in enumerate(rows):
                pieces.append(Piece(part, j, _rect(float(x), float(y), float(h), L, W)))
        return pieces
