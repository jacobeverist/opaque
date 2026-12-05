"""SE(2) poses as arrays (..., 3) of (x, y, theta)."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

Array = NDArray[np.float64]
TWO_PI = 2.0 * np.pi


def normalize_angle(a: ArrayLike) -> Array:
    """Angle(s) in (-pi, pi], as the legacy ``normalizeAngle``."""
    r = np.pi - np.mod(np.pi - np.asarray(a, dtype=float), TWO_PI)
    return r


def rot(theta: float) -> Array:
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s], [s, c]])


def compose(a: ArrayLike, b: ArrayLike) -> Array:
    """Pose ``b`` (expressed in frame ``a``) in the frame of ``a``'s parent."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    c, s = np.cos(a[..., 2]), np.sin(a[..., 2])
    x = a[..., 0] + c * b[..., 0] - s * b[..., 1]
    y = a[..., 1] + s * b[..., 0] + c * b[..., 1]
    return np.stack([x, y, normalize_angle(a[..., 2] + b[..., 2])], axis=-1)


def inverse(p: ArrayLike) -> Array:
    p = np.asarray(p, dtype=float)
    c, s = np.cos(p[..., 2]), np.sin(p[..., 2])
    x = -c * p[..., 0] - s * p[..., 1]
    y = s * p[..., 0] - c * p[..., 1]
    return np.stack([x, y, normalize_angle(-p[..., 2])], axis=-1)


def relative(a: ArrayLike, b: ArrayLike) -> Array:
    """Pose ``b`` expressed in frame ``a`` (legacy ``Pose(a).convertGlobalPoseToLocal(b)``)."""
    return compose(inverse(a), b)


def to_global(pose: ArrayLike, pts: ArrayLike) -> Array:
    """Points (N, 2) in frame ``pose`` to the parent frame."""
    pose = np.asarray(pose, dtype=float)
    return np.asarray(pts, dtype=float) @ rot(pose[2]).T + pose[:2]


def to_local(pose: ArrayLike, pts: ArrayLike) -> Array:
    """Points (N, 2) in the parent frame to frame ``pose``."""
    pose = np.asarray(pose, dtype=float)
    return (np.asarray(pts, dtype=float) - pose[:2]) @ rot(pose[2])
