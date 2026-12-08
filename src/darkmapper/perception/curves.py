"""Curve fits used by perception (ports of the parts of ``SplineFit`` and ``StableCurve`` that
the medial axis and pose stabilization use).

``MedialSpline`` is a parametric smoothing spline over u in [0, 1] with arc length tabulated at
1001 samples; queries take arrays of u so callers can evaluate many points in one ``splev``.
"""

from __future__ import annotations

import math
import random
from collections.abc import Sequence

import numpy as np
import scipy.interpolate
from numpy.typing import ArrayLike, NDArray

from darkmapper.errors import DegenerateInputError
from darkmapper.perception.posture import horizontal_frame, unit_angle

Array = NDArray[np.float64]


def _densify(points: Sequence[Sequence[float]]) -> list[list[float]]:
    """Subdivide a path of 5 or fewer points until it has more than 5 distinct points."""
    max_spacing = 0.08
    path: list[list[float]] = []
    while len(path) <= 5:
        max_spacing /= 2
        if max_spacing < 1e-6:
            raise DegenerateInputError(f"points too close to densify: {points}")
        path = [list(points[0])]
        for i in range(len(points) - 1):
            p0, p1 = points[i], points[i + 1]
            dist = math.sqrt((p0[0] - p1[0]) ** 2 + (p0[1] - p1[1]) ** 2)
            vec = [p1[0] - p0[0], p1[1] - p0[1]]
            if dist > 0.0:
                vec[0] /= dist
                vec[1] /= dist
            if dist > max_spacing:
                for j in range(1, int(math.floor(dist / max_spacing)) + 1):
                    step = j * max_spacing
                    path.append([step * vec[0] + p0[0], step * vec[1] + p0[1]])
            path.append(list(p1))
        unique: list[list[float]] = []
        for p in path:
            if p not in unique:
                unique.append(p)
        path = unique
    return path


def uniform_path(points: Sequence[Sequence[float]], max_spacing: float) -> list[list[float]]:
    """Points of a polyline with edges longer than ``max_spacing`` subdivided, plus the last
    point (``functions.makePointsUniform`` keeps every vertex but the last)."""
    out: list[list[float]] = []
    for p0, p1 in zip(points[:-1], points[1:], strict=True):
        dist = math.sqrt((p0[0] - p1[0]) ** 2 + (p0[1] - p1[1]) ** 2)
        out.append([p0[0], p0[1]])
        if dist > max_spacing:
            vx = (p1[0] - p0[0]) / dist
            vy = (p1[1] - p0[1]) / dist
            for j in range(1, int(math.floor(dist / max_spacing)) + 1):
                out.append([j * max_spacing * vx + p0[0], j * max_spacing * vy + p0[1]])
    if points:
        out.append([points[-1][0], points[-1][1]])
    return out


class MedialSpline:
    """``SplineFit(points, smooth, kp)``: duplicate points dropped, coordinates jittered by
    gauss(0, 1e-4) from a generator seeded with 0, then ``splprep``. Fewer than 2 distinct points
    raise ``DegenerateInputError``."""

    def __init__(self, points: Sequence[Sequence[float]], smooth: float = 0.1, kp: int = 5) -> None:
        distinct: list[list[float]] = []
        for p in points:
            if list(p[:2]) not in distinct:
                distinct.append(list(p[:2]))
        if len(distinct) < 2:
            raise DegenerateInputError(f"need 2 distinct points, got {len(distinct)}")
        if len(points) <= 5:
            points = _densify(points)
        unique: list[Sequence[float]] = []
        for p in points:
            if list(p) not in unique:
                unique.append(list(p))
        rng = random.Random(0)
        xs: list[float] = []
        ys: list[float] = []
        for p in unique:
            xs.append(p[0] + rng.gauss(0.0, 0.0001))
            ys.append(p[1] + rng.gauss(0.0, 0.0001))
        try:
            self.tck, _ = scipy.interpolate.splprep([xs, ys], s=smooth, k=kp)
        except (ValueError, TypeError) as err:
            raise DegenerateInputError(f"spline fit failed on {len(xs)} points: {err}") from err
        x, y = np.asarray(scipy.interpolate.splev(np.arange(0.0, 1.0 + 0.001, 0.001), self.tck))
        seg = np.sqrt((x[1:] - x[:-1]) ** 2 + (y[1:] - y[:-1]) ** 2)
        # cumsum adds left to right like the legacy loop
        self.arc = np.concatenate([[0.0], np.cumsum(seg)])

    def points(self, u: ArrayLike) -> Array:
        """(N, 2) points at parameters ``u``."""
        x, y = np.asarray(scipy.interpolate.splev(np.asarray(u, dtype=float), self.tck))
        return np.stack([x, y], axis=-1)

    def unit_vectors(self, u: ArrayLike, step: float = 0.01) -> Array:
        """(N, 2) unit chords from u to u + step (u - step to u near the end), as ``getUVector``."""
        u = np.asarray(u, dtype=float)
        u = np.where(u >= 1.0 - step, u - step, u)
        d = self.points(u + step) - self.points(u)
        mag = np.sqrt(d[:, 0] ** 2 + d[:, 1] ** 2)
        return d / mag[:, None]

    def dist_u(self, u: float) -> float:
        """Arc length from u = 0, read from the 0.001 table (``dist_u``)."""
        if u <= 0.0:
            return float(self.arc[0])
        if u >= 1.0:
            return float(self.arc[-1])
        return float(self.arc[int(u * 1000.0)])

    def dist(self, u1: float, u2: float) -> float:
        lo, hi = (u2, u1) if u1 >= u2 else (u1, u2)
        return self.dist_u(hi) - self.dist_u(lo)

    def u_of_dist(self, start: float, dist: float) -> float:
        """Parameter at arc length ``dist`` from ``start`` (``getUOfDist``): bisection to within
        0.01, then a table scan after 30 steps."""
        mag = abs(dist)
        if dist >= 0:
            high, low = 1.0, start
            if self.dist(start, high) <= mag:
                return high
        else:
            high, low = start, 0.0
            if self.dist(start, low) <= mag:
                return low
        for _ in range(31):
            mid = (high - low) / 2.0 + low
            mid_dist = self.dist(start, mid)
            if (dist >= 0) == (mid_dist > mag):
                high = mid
            else:
                low = mid
            if abs(mag - mid_dist) < 0.01:
                return mid
        best_diff = 1e100
        best = int(start * 1000.0)
        init = float(self.arc[best])
        indices = range(best, 1000) if dist >= 0 else range(best, -1, -1)
        for k in indices:
            curr = self.arc[k] - init if dist >= 0 else init - self.arc[k]
            diff = abs(mag - curr)
            if diff < best_diff:
                best_diff = diff
                best = k
        return best * 0.001

    def uniform_points(self, spacing: float = 0.04) -> list[list[float]]:
        """Points about ``spacing`` apart along the curve, without the end point
        (``getUniformSamples``, x and y only)."""
        approx = math.ceil(float(self.arc[-1]) / spacing) + 1.0
        us = np.append(np.arange(0.0, 1.0, 1.0 / float(approx)), [1.0])
        return uniform_path(self.points(us).tolist(), spacing)[:-1] if len(us) > 1 else []

    def u_steps(self, spacing: float) -> list[float]:
        """Parameters from 0 to 1 spaced ``spacing`` apart in arc length."""
        out = [0.0]
        while out[-1] < 1.0:
            u = self.u_of_dist(out[-1], spacing)
            if u <= out[-1]:
                raise DegenerateInputError(f"arc length table does not advance at u = {u}")
            out.append(u)
        return out


class StableCurve:
    """``StableCurve(posture)``: smoothing splines through the front half and the back half of the
    poses (the snake's 20 and 19) in the posture's principal frame, after a gauss(0, 1e-4)
    jitter seeded with 0."""

    def __init__(self, posture: Sequence[Sequence[float]]) -> None:
        self.frame = horizontal_frame(posture, tip_first=True)
        rotated = self.frame.global_to_local(np.asarray(posture, dtype=float)[:, :2])
        rng = random.Random(0)
        xs: list[float] = []
        ys: list[float] = []
        for x, y in rotated.tolist():
            xs.append(x + rng.gauss(0.0, 0.0001))
            ys.append(y + rng.gauss(0.0, 0.0001))

        def fit(lo: int, hi: int) -> scipy.interpolate.UnivariateSpline:
            sx, sy = zip(*sorted(zip(xs[lo:hi], ys[lo:hi], strict=True)), strict=True)
            # a half with fewer than 4 poses (short arms) gets a lower degree
            return scipy.interpolate.UnivariateSpline(sx, sy, k=min(3, len(sx) - 1), s=2.5)

        mid = (len(xs) + 1) // 2
        self.fore = fit(0, mid)
        self.back = fit(mid, len(xs))

    def plot(self) -> list[list[float]]:
        """Both splines sampled at 100 points each, extended 3 units past both tips
        (``getPlot``)."""

        def sampled(spline: scipy.interpolate.UnivariateSpline) -> list[list[float]]:
            knots = spline.get_knots()
            x = np.linspace(knots[0], knots[-1], 100)
            return self.frame.local_to_global(np.stack([x, spline(x)], axis=-1)).tolist()

        fore = sampled(self.fore)
        back = sampled(self.back)
        v1 = _unit(fore[1][0] - fore[2][0], fore[1][1] - fore[2][1])
        v2 = _unit(back[-2][0] - back[-3][0], back[-2][1] - back[-3][1])
        head = [fore[0][0] + 3 * v1[0], fore[0][1] + 3 * v1[1]]
        tail = [back[-1][0] + 3 * v2[0], back[-1][1] + 3 * v2[1]]
        return [head, *fore, *back, tail]

    def poses(self) -> tuple[list[float], list[float]]:
        """Pose near the outer end of each spline, heading along x + 0.3 (``getPoses``)."""

        def pose(spline: scipy.interpolate.UnivariateSpline) -> list[float]:
            knots = spline.get_knots()
            x0 = (knots[0] + knots[1]) / 2.0
            x1 = x0 + 0.3
            p0, p1 = self.frame.local_to_global([[x0, spline(x0)], [x1, spline(x1)]]).tolist()
            vx, vy = _unit(p1[0] - p0[0], p1[1] - p0[1])
            return [p0[0], p0[1], unit_angle(vx, vy)]

        return pose(self.fore), pose(self.back)


def _unit(vx: float, vy: float) -> tuple[float, float]:
    mag = math.sqrt(vx**2 + vy**2)
    if not mag > 0.0:
        raise DegenerateInputError("zero-length direction")
    return vx / mag, vy / mag
