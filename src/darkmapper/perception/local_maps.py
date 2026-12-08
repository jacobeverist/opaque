"""Per-node raster maps: occupancy, sweep, boundary and obstacle (ports of ``LocalOccMap``,
``LocalBoundaryMap``, ``LocalObstacleMap`` and ``Map``).

Images are uint8 arrays indexed [y, x] (the layout of ``numpy.asarray`` of the legacy PIL images):
127 unknown, 255 free space (occupancy) or set (boundary, obstacle), 0 empty (boundary, obstacle).
Pixel (i, j) has its centre at ``Grid.grid_to_real``; a point maps to a pixel with
``Grid.real_to_grid``. Both keep the legacy formulas, including the half-pixel offset.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
from numba import njit
from numpy.typing import NDArray

from darkmapper.geometry.polygons import in_convex_quad
from darkmapper.geometry.pose import legacy_normalize
from darkmapper.robot import Piece

UNKNOWN = 127
FREE = 255
SWEEP_SEGS = 13
Image = NDArray[np.uint8]
Quad = list[list[float]]


@dataclass(frozen=True)
class Grid:
    pixel_size: float
    map_size: float
    num_pixel: int = field(init=False)
    div_pix: float = field(init=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "num_pixel", int(2.0 * self.map_size / self.pixel_size + 1.0))
        div = math.floor((2.0 * self.map_size / self.pixel_size) / self.map_size)
        object.__setattr__(self, "div_pix", div)

    def real_to_grid(self, x: float, y: float) -> tuple[int, int]:
        half = self.num_pixel // 2 + 1
        return int(math.floor(x * self.div_pix)) + half, int(math.floor(y * self.div_pix)) + half

    def grid_to_real(self, idx: NDArray[np.intp]) -> NDArray[np.float64]:
        """Centres of pixels ``idx`` (N, 2) of (i, j) = (x, y) indices."""
        half = self.pixel_size / 2.0
        return ((np.asarray(idx) - self.num_pixel // 2 - 1) * half + half).astype(np.float64)

    def blank(self, value: int) -> Image:
        return np.full((self.num_pixel, self.num_pixel), value, dtype=np.uint8)

    def points(self, image: Image, value: int = FREE) -> NDArray[np.float64]:
        """Centres of pixels equal to ``value``, ordered by x index then y index (legacy scan)."""
        ij = np.argwhere(image.T == value)
        return self.grid_to_real(ij)


def fill_quad(
    image: Image,
    quad: Sequence[Sequence[float]],
    grid: Grid,
    value: int = FREE,
    where: Image | None = None,
) -> None:
    """Set pixels whose centres lie inside the convex quad (counter-clockwise) to ``value``;
    with ``where``, only pixels where ``where == value``. Pixels outside the image are ignored."""
    xs = [p[0] for p in quad[:4]]
    ys = [p[1] for p in quad[:4]]
    low_x, low_y = grid.real_to_grid(min(xs), min(ys))
    high_x, high_y = grid.real_to_grid(max(xs), max(ys))
    if high_x < low_x or high_y < low_y:
        return
    gx = grid.grid_to_real(np.arange(low_x, high_x + 1))
    gy = grid.grid_to_real(np.arange(low_y, high_y + 1))
    px, py = np.meshgrid(gx, gy)
    mask = in_convex_quad(quad[:4], np.stack([px, py], axis=-1))
    # clip the box to the image, as PIL crop/paste did
    n = grid.num_pixel
    x0, y0 = max(low_x, 0), max(low_y, 0)
    x1, y1 = min(high_x + 1, n), min(high_y + 1, n)
    if x1 <= x0 or y1 <= y0:
        return
    mask = mask[y0 - low_y : y1 - low_y, x0 - low_x : x1 - low_x]
    if where is not None:
        mask &= where[y0:y1, x0:x1] == value
    image[y0:y1, x0:x1][mask] = value


@njit(cache=True)
def _fill_quads(
    image: Image, quads: NDArray[np.float64], div_pix: float, pixel_size: float, value: int
) -> None:
    """``fill_quad`` without ``where`` for each quad of ``quads`` (K, 4, 2), same arithmetic."""
    n = image.shape[0]
    centre = n // 2 + 1
    half = pixel_size / 2.0
    for k in range(quads.shape[0]):
        q = quads[k]
        low_x = int(math.floor(q[:, 0].min() * div_pix)) + centre
        low_y = int(math.floor(q[:, 1].min() * div_pix)) + centre
        high_x = int(math.floor(q[:, 0].max() * div_pix)) + centre
        high_y = int(math.floor(q[:, 1].max() * div_pix)) + centre
        for j in range(max(low_y, 0), min(high_y + 1, n)):
            py = (j - n // 2 - 1) * half + half
            for i in range(max(low_x, 0), min(high_x + 1, n)):
                px = (i - n // 2 - 1) * half + half
                inside = True
                for e in range(4):
                    ax, ay = q[e, 0], q[e, 1]
                    bx, by = q[(e + 1) % 4, 0], q[(e + 1) % 4, 1]
                    if (bx - ax) * (py - ay) - (px - ax) * (by - ay) < 0:
                        inside = False
                        break
                if inside:
                    image[j, i] = value


def free_space_quads(
    servos: Sequence[float],
    root_node: int,
    root_pose: Sequence[float],
    seg_length: float,
    seg_width: float,
    direction: bool | None = None,
    sweep_segs: int = SWEEP_SEGS,
) -> list[Piece]:
    """Footprint of each segment in the node's local frame (``computeStabilizedFreeSpace``).

    ``servos`` are the joint angles; segments are walked out from ``root_node`` at ``root_pose``.
    Returns (segment index -1..n-2, quad) sorted by index; ``direction`` True keeps the first
    ``sweep_segs`` segments, False the last ones, None all of them.
    """
    num_segs = len(servos) + 1
    w = 0.5 * seg_width
    out: list[Piece] = []

    def quad(x: float, z: float, a: float) -> Quad:
        c, s = math.cos(a), math.sin(a)
        p1 = [x - w * s, z + w * c]
        p2 = [x + w * s, z - w * c]
        p3 = [x - seg_length * c + w * s, z - seg_length * s - w * c]
        p4 = [x - seg_length * c - w * s, z - seg_length * s + w * c]
        return [p4, p3, p2, p1]

    x, z, a = root_pose[0], root_pose[1], root_pose[2]
    for i in range(root_node - 1, -2, -1):
        a = legacy_normalize(a + servos[i + 1])
        out.append(Piece("segment", i, quad(x, z, a)))
        x = x - seg_length * math.cos(a)
        z = z - seg_length * math.sin(a)

    x, z, a = root_pose[0], root_pose[1], root_pose[2]
    for i in range(root_node, num_segs - 1):
        x = x + seg_length * math.cos(a)
        z = z + seg_length * math.sin(a)
        out.append(Piece("segment", i, quad(x, z, a)))
        if i < num_segs - 2:
            a = legacy_normalize(a - servos[i + 1])

    out.sort(key=lambda r: r.item)
    if direction is True:
        out = out[:sweep_segs]
    elif direction is False:
        out = out[-sweep_segs:]
    return out


def probe_tip(
    servos: Sequence[float], root_node: int, seg_length: float, front: bool
) -> tuple[float, float, float]:
    """(angle, x, y) of the front or back tip relative to the root (``getProbeProfile``)."""
    num_segs = len(servos) + 1
    x = z = a = 0.0
    if front:
        for i in range(root_node - 1, -2, -1):
            a = legacy_normalize(a + servos[i + 1])
            x = x - seg_length * math.cos(a)
            z = z - seg_length * math.sin(a)
        return legacy_normalize(a + math.pi), x, z
    for i in range(root_node, num_segs - 1):
        x = x + seg_length * math.cos(a)
        z = z + seg_length * math.sin(a)
        if i < num_segs - 2:
            a = legacy_normalize(a - servos[i + 1])
    return legacy_normalize(a), x, z


def obstacle_quad(x: float, y: float, angle: float, seg_length: float, seg_width: float) -> Quad:
    """Two widths by one length ahead of a tip at (x, y, angle) (``markObstacle``)."""
    c, s = math.cos(angle), math.sin(angle)
    w = 2.0 * seg_width
    return [
        [x - w * s, y + w * c],
        [x + w * s, y - w * c],
        [x + seg_length * c + w * s, y + seg_length * s - w * c],
        [x + seg_length * c - w * s, y + seg_length * s + w * c],
    ]


def boundary_image(occ: Image) -> Image:
    """255 on unknown pixels next to free space, 127 on free pixels, 0 elsewhere; the 1-pixel
    border stays 0 (``LocalBoundaryMap.computeBoundary``)."""
    out = np.zeros_like(occ)
    free = occ == FREE
    near = np.zeros_like(free[1:-1, 1:-1])
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            near |= free[1 + dy : occ.shape[0] - 1 + dy, 1 + dx : occ.shape[1] - 1 + dx]
    inner = occ[1:-1, 1:-1]
    out[1:-1, 1:-1] = np.where((inner <= UNKNOWN) & near, FREE, np.where(inner == FREE, UNKNOWN, 0))
    return out


@dataclass
class LocalMaps:
    """The maps of one pose node, updated as the legacy node did.

    ``update`` queues the current footprint, ``contact`` queues an obstacle at a probe tip,
    ``synch`` draws queued footprints and recomputes the boundary, and ``plot_obstacles`` draws
    queued obstacles where the boundary is set.
    """

    grid: Grid
    seg_length: float
    seg_width: float
    face_dir: bool
    occ: Image = field(init=False)
    sweep: Image = field(init=False)
    boundary: Image = field(init=False)
    obstacle: Image = field(init=False)
    _occ_rects: list[list[Piece]] = field(default_factory=list, init=False)
    _sweep_rects: list[list[Piece]] = field(default_factory=list, init=False)
    _obstacles: list[Quad] = field(default_factory=list, init=False)

    def __post_init__(self) -> None:
        self.occ = self.grid.blank(UNKNOWN)
        self.sweep = self.grid.blank(UNKNOWN)
        self.boundary = self.grid.blank(0)
        self.obstacle = self.grid.blank(0)

    def update(self, servos: Sequence[float], root_node: int, root_pose: Sequence[float]) -> None:
        """Queue the snake footprint for joint angles ``servos`` (recorded map events)."""
        args = (servos, root_node, root_pose, self.seg_length, self.seg_width)
        self.add_footprint(
            free_space_quads(*args), free_space_quads(*args, direction=self.face_dir)
        )

    def add_footprint(self, occ: list[Piece], sweep: list[Piece]) -> None:
        """Queue occupied rectangles for the occupancy map and the sweep map."""
        self._occ_rects.append(occ)
        self._sweep_rects.append(sweep)

    def contact(self, servos: Sequence[float], root_node: int, front: bool) -> None:
        """Queue an obstacle at the snake tip for ``servos`` (recorded map events)."""
        self.add_contact(*probe_tip(servos, root_node, self.seg_length, front))

    def add_contact(self, angle: float, x: float, y: float) -> None:
        """Queue an obstacle ahead of a tip at (x, y) pointing along ``angle``."""
        self._obstacles.append(obstacle_quad(x, y, angle, self.seg_length, self.seg_width))

    def build(self) -> None:
        for image, rects in ((self.occ, self._occ_rects), (self.sweep, self._sweep_rects)):
            # every quad sets the same value, so order does not matter and repeats (the base and
            # the held arm, unchanged across a stop's samples) are drawn once
            unique = {tuple(map(tuple, piece.quad[:4])) for snapshot in rects for piece in snapshot}
            if unique:
                g = self.grid
                _fill_quads(image, np.array(list(unique)), g.div_pix, g.pixel_size, FREE)
            rects.clear()

    def synch(self) -> None:
        self.build()
        self.boundary = boundary_image(self.occ)
        self.plot_obstacles()

    def plot_obstacles(self) -> None:
        # rasterizes the recorded obstacle quads into the obstacle map (legacy name)
        for quad in self._obstacles:
            fill_quad(self.obstacle, quad, self.grid, where=self.boundary)
        self._obstacles.clear()
