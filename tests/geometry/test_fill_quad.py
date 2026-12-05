"""fill_quad against the legacy per-pixel loop (Map.gridToReal + IsContained)."""

from math import floor
from typing import Any

import numpy as np
from PIL import Image

from darkmapper.perception.local_maps import Grid, fill_quad

NUM_PIXEL, PIXEL_SIZE = 401, 0.05
DIV_PIX = 2.0 / PIXEL_SIZE  # LocalOccMap: floor(x * divPix) for cells of pixelSize / 2


def legacy_fill(polygon: Any, image: Any, where: Any = None) -> None:
    xs = [p[0] for p in polygon[:4]]
    ys = [p[1] for p in polygon[:4]]
    lo_x = int(floor(min(xs) * DIV_PIX)) + NUM_PIXEL // 2 + 1
    hi_x = int(floor(max(xs) * DIV_PIX)) + NUM_PIXEL // 2 + 1
    lo_y = int(floor(min(ys) * DIV_PIX)) + NUM_PIXEL // 2 + 1
    hi_y = int(floor(max(ys) * DIV_PIX)) + NUM_PIXEL // 2 + 1
    for i in range(lo_x, hi_x + 1):
        for j in range(lo_y, hi_y + 1):
            x = (i - NUM_PIXEL // 2 - 1) * (PIXEL_SIZE / 2.0) + PIXEL_SIZE / 2.0
            y = (j - NUM_PIXEL // 2 - 1) * (PIXEL_SIZE / 2.0) + PIXEL_SIZE / 2.0
            inside = True
            for k in range(4):
                ax, ay = polygon[k]
                bx, by = polygon[(k + 1) % 4]
                if (bx - ax) * (y - ay) - (x - ax) * (by - ay) < 0:
                    inside = False
            if inside and (where is None or where[i, j] == 255):
                image[i, j] = 255


def test_fill_matches_legacy_loop(parity: dict[str, Any]) -> None:
    quads = {tuple(map(tuple, q)) for (q, _), _ in parity["samples"]["IsContained"]}
    assert len(quads) > 5
    bound = Image.new("L", (NUM_PIXEL, NUM_PIXEL), 0)
    bound.paste(255, (150, 150, 260, 230))  # partial boundary mask for the `where` case
    grid = Grid(PIXEL_SIZE, 10.0)
    assert grid.num_pixel == NUM_PIXEL and grid.div_pix == DIV_PIX
    for where in (None, bound):
        new = grid.blank(127)
        old = Image.new("L", (NUM_PIXEL, NUM_PIXEL), 127)
        old_px = old.load()
        where_px = where.load() if where is not None else None
        where_arr = np.asarray(where) if where is not None else None
        for q in quads:
            fill_quad(new, list(q), grid, where=where_arr)
            legacy_fill(list(q), old_px, where_px)
        a, b = new, np.asarray(old)
        assert (b == 255).sum() > 100
        np.testing.assert_array_equal(a, b)
