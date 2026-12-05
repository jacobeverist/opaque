"""Planar joint-chain kinematics of the snake (replaces the Cython ``transform.Transform``).

Frames are indexed by joint + 1: frame 0 is joint -1 (the tail end of segment 0), frame k is joint
k - 1, and frame n is the head end. Walking forward from frame k - 1 to k moves ``seg_length``
along the current heading and then turns by ``-joints[k - 1]``; the last frame does not turn.
"""

from __future__ import annotations

import math

import numpy as np
from numba import njit
from numpy.typing import ArrayLike, NDArray

Array = NDArray[np.float64]


@njit(cache=True)
def _frames(q: Array, seg_length: float) -> tuple[Array, Array]:
    n = q.shape[0] + 1
    pos = np.zeros((n + 1, 2))
    heading = np.zeros(n + 1)
    h = 0.0
    for k in range(1, n + 1):
        pos[k, 0] = pos[k - 1, 0] + seg_length * math.cos(h)
        pos[k, 1] = pos[k - 1, 1] + seg_length * math.sin(h)
        if k < n:
            h -= q[k - 1]
        heading[k] = h
    return pos, heading


@njit(cache=True)
def _poses(pos: Array, heading: Array, ox: float, oy: float, oth: float, o: int) -> Array:
    m = pos.shape[0]
    out = np.empty((m, 3))
    a = oth - heading[o]
    c = math.cos(a)
    s = math.sin(a)
    for k in range(m):
        dx = pos[k, 0] - pos[o, 0]
        dy = pos[k, 1] - pos[o, 1]
        out[k, 0] = ox + c * dx - s * dy
        out[k, 1] = oy + s * dx + c * dy
        out[k, 2] = math.pi - (math.pi - (oth + heading[k] - heading[o])) % (2.0 * math.pi)
    out[o, 0] = ox
    out[o, 1] = oy
    out[o, 2] = oth
    return out


class ChainFrames:
    """Joint frames of one posture, relative to frame 0, computed once per posture."""

    __slots__ = ("pos", "heading")

    def __init__(self, joints: ArrayLike, seg_length: float) -> None:
        self.pos, self.heading = _frames(np.asarray(joints, dtype=float), float(seg_length))

    def joint_pose(
        self, origin_pose: list[float], origin_joint: int, target_joint: int
    ) -> list[float]:
        """Pose of ``target_joint`` given the pose of ``origin_joint`` (legacy ``getJointPose``)."""
        if origin_joint == target_joint:
            return [origin_pose[0], origin_pose[1], origin_pose[2]]
        o, t = origin_joint + 1, target_joint + 1
        dx = float(self.pos[t, 0] - self.pos[o, 0])
        dy = float(self.pos[t, 1] - self.pos[o, 1])
        ho = float(self.heading[o])
        a = origin_pose[2] - ho
        c, s = math.cos(a), math.sin(a)
        ang = origin_pose[2] + float(self.heading[t]) - ho
        ang = math.pi - (math.pi - ang) % (2.0 * math.pi)
        return [origin_pose[0] + c * dx - s * dy, origin_pose[1] + s * dx + c * dy, ang]

    def joint_poses(self, origin_pose: ArrayLike, origin_joint: int) -> Array:
        """Poses of all joints -1..n-1 (rows 0..n) given the pose of ``origin_joint``."""
        ox, oy, oth = (float(v) for v in origin_pose)  # type: ignore[union-attr]
        return _poses(self.pos, self.heading, ox, oy, oth, origin_joint + 1)
