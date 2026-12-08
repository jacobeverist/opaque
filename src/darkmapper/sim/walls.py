"""Wall polylines as MuJoCo box geoms, shared by the robot models."""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
import shapely

WALL_THICKNESS = 0.1  # Bullet walls are zero-thickness meshes; thin boxes let segments tunnel
WALL_HALF_HEIGHT = 0.1  # the models are planar, so height only affects rendering


def _box_extensions(edges: list[tuple[np.ndarray, np.ndarray, np.ndarray]]) -> list[list[float]]:
    """How far each edge's box runs past its start and end vertex. Where two edges meet, the
    box reaches t * tan(phi / 2) past the vertex at an outside corner (phi the turn angle), so
    the outer faces meet in a miter, and stops at the vertex at an inside corner, where the
    neighbour's box covers the corner. A free end keeps half a thickness."""
    t = WALL_THICKNESS
    ext = [[t / 2, t / 2] for _ in edges]
    if not edges:
        return ext
    starts = np.array([a for a, _, _ in edges])
    ends = np.array([b for _, b, _ in edges])

    def at(points: np.ndarray, v: np.ndarray) -> np.ndarray:
        # np.allclose(point, v, atol=1e-9) for every row at once; a pairwise allclose loop
        # took 2.3 s on the 202-edge curve_junction map
        return (np.abs(points - v) <= 1e-9 + 1e-5 * np.abs(v)).all(axis=1)

    for i, (a, b, n) in enumerate(edges):
        for end, v, other in ((0, a, b), (1, b, a)):
            at_start, at_end = at(starts, v), at(ends, v)
            meets = at_start | at_end
            meets[i] = False
            if not meets.any():
                continue
            j = int(np.argmax(meets))  # the first neighbour, its start checked before its end
            far = ends[j] if at_start[j] else starts[j]
            u1 = (v - other) / np.linalg.norm(v - other)  # along edge i into the vertex
            u2 = (far - v) / np.linalg.norm(far - v)  # along the neighbour out of it
            c = float(np.clip(u1 @ u2, -1.0, 1.0))
            outside = float(u2 @ n) < 0  # the neighbour turns toward the free side
            # ponytail: capped at 10 t; a hairpin corner (phi near pi) would need a longer
            # miter, none of the maps has one
            ext[i][end] = min(t * math.sqrt((1 - c) / (1 + c)), 10 * t) if outside else 0.0
    return ext


def wall_geoms(walls: Sequence[np.ndarray], extra: str = "") -> list[str]:
    """Box geoms along each polyline edge, shifted outward so the inner face lies on the edge;
    "outward" is the side away from the free space enclosed by the first polyline. Corners
    between edges are joined cleanly (``_box_extensions``). ``extra`` is added to each geom's
    attributes."""
    free = shapely.Polygon(walls[0]) if len(walls) and len(walls[0]) >= 3 else None
    half_t = WALL_THICKNESS / 2
    edges, names = [], []
    for k, poly in enumerate(walls):
        pts = np.asarray(poly, dtype=float)
        for e, (a, b) in enumerate(zip(pts[:-1], pts[1:], strict=True)):
            d = b - a
            length = float(np.hypot(*d))
            if length < 1e-9:
                continue
            n = np.array([d[1], -d[0]]) / length
            if free is not None and free.contains(shapely.Point(*((a + b) / 2 + 0.01 * n))):
                n = -n
            edges.append((a, b, n))
            names.append(f"wall{k}_{e}")
    # without a free side the boxes are centred on the line and keep the half-thickness ends
    ext = _box_extensions(edges) if free is not None else [[half_t, half_t] for _ in edges]
    geoms = []
    for (a, b, n), name, (ea, eb) in zip(edges, names, ext, strict=True):
        d = b - a
        length = float(np.hypot(*d))
        u = d / length
        c = (a + b) / 2 + u * (eb - ea) / 2 + n * (half_t if free is not None else 0.0)
        yaw = math.degrees(math.atan2(d[1], d[0]))
        geoms.append(
            f'<geom name="{name}" type="box" pos="{c[0]} {c[1]} 0" euler="0 0 {yaw}" '
            f'size="{(length + ea + eb) / 2} {half_t} {WALL_HALF_HEIGHT}" rgba="0.55 0.6 0.7 1"'
            f"{extra}/>"
        )
    return geoms
