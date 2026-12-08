"""The ideal arm sensor: every free point an arm could reach, as a proprioceptive sweep's best
case.

A point is reachable when a path through free space from the arm's mount to it is no longer
than the arm and stays on the arm's side of the base (the half-plane ahead of the mount, the
side a sweep fans over). The arm is treated as a curve of zero width that bends anywhere, so
this bounds what any sweep of that arm could record. The region is sampled on a square grid of
``res`` cells; the path length is the shortest 16-connected grid path between cell centres (at
most about 3% longer than the true geodesic, so the region can fall short of the reach by up to
one cell). Cells reached that border a wall cell give wall contacts.

The sensor reads the simulator's walls and base pose, as a physical sensor would sense them;
what it returns is relative to the robot (the node frame of ``darkmapper.robot.Observation``),
so the mapper still sees only robot-relative data.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import shapely
from numpy.typing import NDArray
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from shapely import affinity

RES = 0.025  # m, grid cell size: the local maps' pixel (``Grid.div_pix``; ``PIXELSIZE`` is 0.05)
CONTACT_SPACING = 0.05  # m between reported wall contacts
WALL_EPS = 1e-6  # m, buffer of open wall polylines (zero-width walls inside the free polygon)

# 16-connected grid moves: the 8 neighbours and the knight moves
_MOVES = [(dx, dy) for dx in (-2, -1, 0, 1, 2) for dy in (-2, -1, 0, 1, 2)]
_MOVES = [(dx, dy) for dx, dy in _MOVES if (dx, dy) != (0, 0) and math.gcd(dx, dy) == 1]


def free_region(walls: list) -> shapely.Geometry:
    """The free space of a wall map: the inside of the first (closed) polyline, less the other
    polylines (``darkmapper.sim.walls`` puts the inner face of every wall on its polyline)."""
    free = shapely.make_valid(shapely.Polygon(np.asarray(walls[0], dtype=float)[:, :2]))
    for poly in walls[1:]:
        pts = np.asarray(poly, dtype=float)[:, :2]
        if len(pts) >= 2:
            free = free.difference(shapely.LineString(pts).buffer(WALL_EPS))
    return free


@dataclass
class Reach:
    """What one ideal sweep senses, in the node frame (root at the origin)."""

    cells: NDArray[np.float64]  # (n, 2) centres of the reachable free cells
    dist: NDArray[np.float64]  # (n,) path length from the mount to each
    contacts: list[tuple[float, float, float]]  # wall points as (angle into the wall, x, y)
    res: float

    def quads(self) -> list[list[list[float]]]:
        """Each cell as a counter-clockwise square, a hair larger than the cell so adjacent
        squares leave no gaps when rasterized."""
        h = self.res / 2 + 1e-4
        c = self.cells
        corners = np.array([[-h, -h], [h, -h], [h, h], [-h, h]])
        return (c[:, None, :] + corners[None, :, :]).tolist()


def sense(
    free: shapely.Geometry,
    root_pose: list[float],
    mount: tuple[float, float],
    heading: float,
    reach: float,
    res: float = RES,
) -> Reach:
    """The free space reachable from ``mount`` (node frame) within ``reach`` metres, on the side
    of the line through ``mount`` that ``heading`` (the arm's straight direction) points to.
    ``free`` is the world free region (``free_region``), ``root_pose`` the root's world pose."""
    x0, y0, a = root_pose
    # world to node frame: translate the root to the origin, then rotate by -a
    local = affinity.rotate(
        affinity.translate(free, -x0, -y0), -a, origin=(0.0, 0.0), use_radians=True
    )
    mx, my = mount
    window = shapely.Point(mx, my).buffer(reach + 2 * res)
    local = shapely.intersection(local, window)
    shapely.prepare(local)

    n = int(math.ceil((reach + 2 * res) / res))
    ax = np.arange(-n, n + 1)
    gx, gy = np.meshgrid(mx + ax * res, my + ax * res, indexing="ij")
    dx, dy = math.cos(heading), math.sin(heading)
    side = (gx - mx) * dx + (gy - my) * dy >= -1e-9
    inside = shapely.contains_xy(local, gx, gy)
    ok = inside & side
    empty = Reach(np.zeros((0, 2)), np.zeros(0), [], res)
    if not ok.any():
        return empty

    size = ok.shape[0]
    index = np.full(ok.shape, -1)
    index[ok] = np.arange(int(ok.sum()))
    rows, cols, costs = [], [], []
    for mvx, mvy in _MOVES:
        # cells (i, j) and (i + mvx, j + mvy) both in the grid
        si = slice(max(0, -mvx), size - max(0, mvx))
        sj = slice(max(0, -mvy), size - max(0, mvy))
        ti = slice(max(0, mvx), size - max(0, -mvx))
        tj = slice(max(0, mvy), size - max(0, -mvy))
        valid = ok[si, sj] & ok[ti, tj]
        # a move must not cut a corner: the cells it passes beside are free too
        if abs(mvx) + abs(mvy) > 1:
            for px, py in _between(mvx, mvy):
                pi = slice(max(0, -mvx) + px, size - max(0, mvx) + px)
                pj = slice(max(0, -mvy) + py, size - max(0, mvy) + py)
                valid &= ok[pi, pj]
        rows.append(index[si, sj][valid])
        cols.append(index[ti, tj][valid])
        costs.append(np.full(int(valid.sum()), math.hypot(mvx, mvy) * res))
    count = int(ok.sum())
    graph = coo_matrix(
        (np.concatenate(costs), (np.concatenate(rows), np.concatenate(cols))), shape=(count, count)
    ).tocsr()

    # start from the free cell nearest the mount; it may sit a fraction of a cell off it
    cand = np.argwhere(ok)
    d0 = np.hypot(gx[ok] - mx, gy[ok] - my)
    start = int(np.argmin(d0))
    if d0[start] > 2 * res:
        return empty
    dist = dijkstra(graph, indices=start) + d0[start]
    reached = dist <= reach
    cells = np.column_stack([gx[ok][reached], gy[ok][reached]]).astype(np.float64)

    # wall contacts: reached cells with a 4-neighbour outside the free space (not merely
    # outside the reach or behind the mount)
    ii, jj = cand[reached].T
    wall_next = np.zeros(len(ii), dtype=bool)
    for ox, oy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        ni, nj = np.clip(ii + ox, 0, size - 1), np.clip(jj + oy, 0, size - 1)
        wall_next |= ~inside[ni, nj] & side[ni, nj]
    contacts = _contacts(local, cells[wall_next])
    return Reach(cells, dist[reached], contacts, res)


def _between(mvx: int, mvy: int) -> list[tuple[int, int]]:
    """Offsets from a move's start of the cells the move passes beside."""
    if abs(mvx) == 1 and abs(mvy) == 1:
        return [(mvx, 0), (0, mvy)]
    # knight move: the two cells it crosses
    sx, sy = int(np.sign(mvx)), int(np.sign(mvy))
    if abs(mvx) == 2:
        return [(sx, 0), (sx, sy)]
    return [(0, sy), (sx, sy)]


def _contacts(
    local: shapely.Geometry, pts: NDArray[np.float64]
) -> list[tuple[float, float, float]]:
    """The wall point nearest each of ``pts``, thinned to ``CONTACT_SPACING``, with the angle
    from the cell into the wall."""
    if len(pts) == 0:
        return []
    boundary = shapely.boundary(local)
    lines = shapely.shortest_line(shapely.points(pts), boundary)
    coords = shapely.get_coordinates(lines).reshape(-1, 2, 2)
    out: list[tuple[float, float, float]] = []
    kept: list[NDArray[np.float64]] = []
    for (cx, cy), (wx, wy) in coords:
        w = np.array([wx, wy])
        if any(np.hypot(*(w - k)) < CONTACT_SPACING for k in kept):
            continue
        kept.append(w)
        out.append((math.atan2(wy - cy, wx - cx), float(wx), float(wy)))
    return out
