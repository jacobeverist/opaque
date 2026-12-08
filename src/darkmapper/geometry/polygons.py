"""Polygon tests on point arrays."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.spatial import Delaunay, QhullError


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


def alpha_shape(alpha_sq: float, points: ArrayLike) -> NDArray[np.float64]:
    """Boundary of the 2D alpha shape of ``points`` as a closed (M + 1, 2) loop, or (0, 2) when
    no triangle is kept (fewer than 3 points, collinear or coincident points).

    Replaces the CGAL ``alpha2.cpp`` extension. ``alpha_sq`` is CGAL's alpha, a squared radius,
    and the shape is CGAL's default regularized mode: a Delaunay triangle is kept when its squared
    circumradius is at most ``alpha_sq``, and the boundary is the set of edges owned by exactly one
    kept triangle, walked counter-clockwise.
    """
    pts = np.asarray(points, dtype=float)
    if len(pts) < 3:
        return np.zeros((0, 2))
    try:
        tri = Delaunay(pts)
    except QhullError:  # collinear or coincident points: no triangle
        return np.zeros((0, 2))
    a, b, c = (pts[tri.simplices[:, k]] for k in range(3))
    la = np.sum((b - c) ** 2, axis=1)
    lb = np.sum((a - c) ** 2, axis=1)
    lc = np.sum((a - b) ** 2, axis=1)
    area2 = np.abs(
        (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        r2 = la * lb * lc / (4.0 * area2**2)  # R^2 = (abc)^2 / (4 Area)^2 with area2 = 2 Area
    kept = tri.simplices[r2 <= alpha_sq]

    # directed boundary edges, oriented counter-clockwise around the kept region
    owner: dict[tuple[int, int], tuple[int, int] | None] = {}
    for t in kept.tolist():
        i, j, k = t
        u, v = pts[j] - pts[i], pts[k] - pts[i]
        if u[0] * v[1] - u[1] * v[0] < 0:
            j, k = k, j
        for e in ((i, j), (j, k), (k, i)):
            key = (min(e), max(e))
            owner[key] = None if key in owner else e
    nxt: dict[int, list[int]] = {}
    for e in owner.values():
        if e is not None:
            nxt.setdefault(e[0], []).append(e[1])

    # ponytail: alpha2.cpp traces only the loop through its first vertex; with several loops
    # (holes, split components) this returns the one enclosing the largest area. Not the one
    # with the most vertices: a thin, densely sampled strip (an arm held straight beside a
    # separate swept region) has more vertices than the region and no area.
    loops: list[list[int]] = []
    while nxt:
        start = next(iter(nxt))
        loop = [start]
        cur = start
        while True:
            outs = nxt.get(cur)
            if not outs:
                break
            n = outs.pop()
            if not outs:
                del nxt[cur]
            if n == start:
                break
            loop.append(n)
            cur = n
        loops.append(loop)
    if not loops:
        return np.zeros((0, 2))

    def area(loop: list[int]) -> float:
        x, y = pts[loop, 0], pts[loop, 1]
        return abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))

    best = max(loops, key=area)
    return pts[best + best[:1]]
