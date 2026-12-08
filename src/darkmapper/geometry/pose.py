"""Pose frame with the arithmetic of the legacy ``maps/Pose.py``, vectorized over points.

The legacy class reaches a point's local coordinates in three steps: rotate onto the direction
of the pose origin (``vec``), subtract the origin distance, rotate back, then rotate by the
pose heading. The result equals ``se2.to_local`` up to rounding; this class keeps the legacy
steps and its per-point arithmetic, so results are bitwise equal to the legacy class.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from numpy.typing import ArrayLike, NDArray

Array = NDArray[np.float64]


def legacy_normalize(angle: float) -> float:
    """Angle in (-pi, pi] by repeated 2 pi steps, as the legacy ``normalizeAngle``; inf and nan
    give nan."""
    if not abs(angle) < 100.0:  # inf, nan, large: modulo (the loop never ends on inf)
        return math.pi - (math.pi - angle) % (2 * math.pi)
    while angle > math.pi:
        angle = angle - 2 * math.pi
    while angle <= -math.pi:
        angle = angle + 2 * math.pi
    return angle


def _apply(m: Array, x: Array, y: Array) -> tuple[Array, Array]:
    # elementwise, not matmul: matches the legacy per-point dot() to the last bit
    return m[0, 0] * x + m[0, 1] * y, m[1, 0] * x + m[1, 1] * y


def _rot(c: float, s: float) -> Array:
    return np.array([[c, s], [-s, c]])


class Pose:
    def __init__(self, pose: Sequence[float] = (0.0, 0.0, 0.0)) -> None:
        self.est_pose = [float(pose[0]), float(pose[1]), float(pose[2])]
        x, y, a = self.est_pose
        dist = math.sqrt(x * x + y * y)
        # avoid numerical errors
        if math.fabs(x) > dist:
            dist = math.fabs(x)
        elif math.fabs(y) > dist:
            dist = math.fabs(y)
        self.dist = dist
        vec = 0.0
        if dist > 0.0:
            vec = math.acos(x / dist)
            if math.asin(y / dist) < 0:
                vec = -vec
        self.vec_ang = vec
        cv, sv = math.cos(vec), math.sin(vec)
        self.back_r = _rot(cv, sv)
        self.fore_r = np.array([[cv, -sv], [sv, cv]])
        self.r = _rot(math.cos(a), math.sin(a))

    def global_to_local(self, pts: ArrayLike) -> Array:
        """Points (N, 2) or (2,) from the global frame into this pose's frame."""
        p = np.asarray(pts, dtype=float)
        x, y = p.reshape(-1, 2).T
        tx, ty = _apply(self.back_r, x, y)
        tx = tx - self.dist
        ux, uy = _apply(self.fore_r, tx, ty)
        return np.stack(_apply(self.r, ux, uy), axis=-1).reshape(p.shape)

    def local_to_global(self, pts: ArrayLike) -> Array:
        p = np.asarray(pts, dtype=float)
        x, y = p.reshape(-1, 2).T
        tx, ty = _apply(self.r.T, x, y)
        ux, uy = _apply(self.back_r, tx, ty)
        ux = ux + self.dist
        return np.stack(_apply(self.fore_r, ux, uy), axis=-1).reshape(p.shape)

    def local_points_to_global(self, pts: Sequence[Sequence[float]]) -> list[list[float]]:
        """``local_to_global`` of a list of (x, y) points, on floats: the same operations in the
        same order, faster than numpy for a few dozen points."""
        (a, b), (c, d) = self.r.T.tolist()
        (e, f), (g, h) = self.back_r.tolist()
        (i, j), (k, m) = self.fore_r.tolist()
        dist = self.dist
        out = []
        for x, y in pts:
            tx, ty = a * x + b * y, c * x + d * y
            ux, uy = e * tx + f * ty, g * tx + h * ty
            ux = ux + dist
            out.append([i * ux + j * uy, k * ux + m * uy])
        return out

    def global_pose_to_local(self, pose: Sequence[float]) -> list[float]:
        x, y = self.global_to_local([pose[0], pose[1]])
        return [float(x), float(y), legacy_normalize(pose[2] - self.est_pose[2])]

    def global_poses_to_local(self, poses: Sequence[Sequence[float]]) -> list[list[float]]:
        """``global_pose_to_local`` of each pose, converting the positions in one batch."""
        if len(poses) == 0:
            return []
        p = np.asarray(poses, dtype=float)
        xy = self.global_to_local(p[:, :2]).tolist()
        a0 = self.est_pose[2]
        return [
            [x, y, legacy_normalize(a - a0)] for (x, y), a in zip(xy, p[:, 2].tolist(), strict=True)
        ]

    def local_offset_to_global(self, offset: Sequence[float]) -> list[float]:
        x, y = self.local_to_global([offset[0], offset[1]])
        return [float(x), float(y), legacy_normalize(self.est_pose[2] + offset[2])]
