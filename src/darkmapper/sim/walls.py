"""Wall polylines as MuJoCo box geoms, shared by the robot models."""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
import shapely

WALL_THICKNESS = 0.1  # Bullet walls are zero-thickness meshes; thin boxes let segments tunnel
WALL_HALF_HEIGHT = 0.1  # the models are planar, so height only affects rendering


def wall_geoms(walls: Sequence[np.ndarray], extra: str = "") -> list[str]:
    """Box geoms along each polyline edge, shifted outward so the inner face lies on the edge;
    "outward" is the side away from the free space enclosed by the first polyline. ``extra`` is
    added to each geom's attributes."""
    free = shapely.Polygon(walls[0]) if len(walls) and len(walls[0]) >= 3 else None
    half_t = WALL_THICKNESS / 2
    geoms = []
    for k, poly in enumerate(walls):
        pts = np.asarray(poly, dtype=float)
        for e, (a, b) in enumerate(zip(pts[:-1], pts[1:], strict=True)):
            d = b - a
            length = float(np.hypot(*d))
            if length < 1e-9:
                continue
            n = np.array([d[1], -d[0]]) / length
            mid = (a + b) / 2
            if free is not None and free.contains(shapely.Point(*(mid + 0.01 * n))):
                n = -n
            c = mid + n * (WALL_THICKNESS / 2 if free is not None else 0.0)
            yaw = math.degrees(math.atan2(d[1], d[0]))
            geoms.append(
                f'<geom name="wall{k}_{e}" type="box" pos="{c[0]} {c[1]} 0" euler="0 0 {yaw}" '
                f'size="{length / 2 + half_t} {half_t} {WALL_HALF_HEIGHT}" rgba="0.55 0.6 0.7 1"'
                f"{extra}/>"
            )
    return geoms
