"""Alpha hull of a pose node (ports of ``LocalNode.computeAlpha2``, ``computeAlphaBoundary``,
``computeStaticAlphaBoundary``, ``convertAlphaUniform``, ``computeBareHull``).

Hull vertices are lists of [x, y] in the node's local frame; ``gpac_hull`` moves them into the
GPAC frame the mapper uses.
"""

from __future__ import annotations

import math
import random
from collections.abc import Sequence

from darkmapper.errors import DegenerateInputError
from darkmapper.geometry.polygons import alpha_shape
from darkmapper.geometry.pose import Pose
from darkmapper.perception.curves import uniform_path
from darkmapper.perception.local_maps import Grid, Image

Points = list[list[float]]
OCC_RADIUS = 0.2
SWEEP_RADIUS = 0.001
STATIC_RADIUS = 0.12


def alpha_hull(points: Sequence[Sequence[float]], radius: float) -> Points:
    """Closed alpha boundary of ``points`` after a 1e-6 jitter against degenerate input.

    The jitter is ``random.gauss`` from a generator seeded with 0, drawn per point in order; a
    boundary with fewer than 3 vertices is retried with the next draws, as the legacy code did,
    up to 10 times; then ``DegenerateInputError``.
    """
    rng = random.Random(0)
    for _ in range(10):
        jittered = [
            [p[0] + rng.gauss(0.0, 0.000001), p[1] + rng.gauss(0.0, 0.000001)] for p in points
        ]
        vertices = alpha_shape(radius, jittered).tolist()
        if len(vertices) > 2:
            return vertices
    raise DegenerateInputError(f"no alpha hull of {len(points)} points")


def uniform_loop(vertices: Sequence[Sequence[float]], max_spacing: float = 0.04) -> Points:
    """Insert points along each edge of a closed loop so no gap exceeds ``max_spacing``."""
    return uniform_path([*vertices, vertices[0]], max_spacing)[:-1] if vertices else []


def map_hull(image: Image, grid: Grid, radius: float = OCC_RADIUS) -> Points:
    """Hull of the free pixels of an occupancy or sweep map (``a_vert``/``b_vert``)."""
    points = grid.points(image).tolist()
    if not points:
        return []
    return uniform_loop(alpha_hull(points, radius)[:-1])


def static_hull(posture: Sequence[Sequence[float]], seg_length: float, seg_width: float) -> Points:
    """Hull of the segment footprints of a corrected posture (``c_vert``)."""
    w = 0.5 * seg_width
    points: Points = []
    for x, z, a in posture:
        c, s = math.cos(a), math.sin(a)
        points.append([x - seg_length * c - w * s, z - seg_length * s + w * c])
        points.append([x - seg_length * c + w * s, z - seg_length * s - w * c])
        points.append([x + w * s, z - w * c])
        points.append([x - w * s, z + w * c])
    if not points:
        return []
    return uniform_loop(alpha_hull(points, STATIC_RADIUS)[:-1])


def gpac_hull(hull: Sequence[Sequence[float]], gpac_pose: Sequence[float]) -> Points:
    """Every fourth hull vertex in the GPAC frame, closed (``computeBareHull`` plus closing)."""
    kept = [p for i, p in enumerate(hull) if i % 4 == 0]
    if not kept:
        return []
    out = Pose(gpac_pose).global_to_local(kept).tolist()
    return out + [out[0]]
