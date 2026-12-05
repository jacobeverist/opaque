"""Polygon tests on point arrays."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def in_convex_quad(quad: ArrayLike, pts: ArrayLike) -> NDArray[np.bool_]:
    """True where a point lies left of or on every edge of the quad (legacy ``IsContained``).

    ``quad`` is (4, 2) in counter-clockwise order; ``pts`` is (..., 2).
    """
    q = np.asarray(quad, dtype=float)
    p = np.asarray(pts, dtype=float)
    inside = np.ones(p.shape[:-1], dtype=bool)
    for i in range(4):
        ax, ay = q[i]
        bx, by = q[(i + 1) % 4]
        inside &= (bx - ax) * (p[..., 1] - ay) - (p[..., 0] - ax) * (by - ay) >= 0
    return inside
