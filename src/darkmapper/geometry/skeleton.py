"""Medial axis of a polygon by image thinning (numpy port of the OpenCV ``skeletonizeCV.cpp``).

``skeleton_image`` scanline-fills the polygon into a size_x x size_y image indexed [x, y], grows
it ``thick`` times with a 3x3 neighbourhood (interior pixels only), thins it with the C++'s
two-subiteration thinning and staircase removal, and returns skeleton pixels as 0 and background
as 255. Each thinning pass marks pixels from the current image and deletes them after the pass,
as ``deleteCB()`` does, so the passes vectorize without changing the result.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from numpy.typing import NDArray

Mask = NDArray[np.bool_]


def _fill(size_x: int, size_y: int, px: list[float], py: list[float]) -> Mask:
    img = np.zeros((size_x, size_y), dtype=bool)
    n = len(px)
    for y in range(size_y):
        nodes: list[int] = []
        j = n - 1
        for i in range(n):
            if (py[i] < y <= py[j]) or (py[j] < y <= py[i]):
                x = px[i] + (y - py[i]) / (py[j] - py[i]) * (px[j] - px[i])
                nodes.append(int(math.floor(x + 0.5)))
            j = i
        nodes.sort()
        for i in range(0, len(nodes) - 1, 2):
            a, b = nodes[i], nodes[i + 1]
            if a >= size_x:
                break
            if b > 0:
                img[max(a, 0) : min(b, size_x - 1) + 1, y] = True
    return img


def _nb(im: Mask) -> dict[str, Mask]:
    """8 neighbours of every interior pixel, as arrays the shape of im[1:-1, 1:-1]."""
    return {
        "N": im[:-2, 1:-1],
        "S": im[2:, 1:-1],
        "W": im[1:-1, :-2],
        "E": im[1:-1, 2:],
        "NW": im[:-2, :-2],
        "NE": im[:-2, 2:],
        "SW": im[2:, :-2],
        "SE": im[2:, 2:],
    }


def _thin_pass(im: Mask, first: bool) -> bool:
    d = _nb(im)
    k = sum(v.astype(int) for v in d.values())
    ring = [d["E"], d["NE"], d["N"], d["NW"], d["W"], d["SW"], d["S"], d["SE"], d["E"]]
    conn = sum((ring[i] & ~ring[i + 1]).astype(int) for i in range(8))
    n, s, w, e = d["N"], d["S"], d["W"], d["E"]
    if first:
        cond = ~(e & n & w) & ~(n & w & s)
    else:
        cond = ~(n & e & s) & ~(e & s & w)
    mark = im[1:-1, 1:-1] & (k >= 2) & (k <= 6) & (conn == 1) & cond
    im[1:-1, 1:-1] &= ~mark
    return bool(mark.any())


def _stair(im: Mask, north: bool) -> None:
    d = _nb(im)
    n, s, e, w = d["N"], d["S"], d["E"], d["W"]
    ne, nw, se, sw = d["NE"], d["NW"], d["SE"], d["SW"]
    if north:
        cond = n & ((e & ~ne & ~sw & (~w | ~s)) | (w & ~nw & ~se & (~e | ~s)))
    else:
        cond = s & ((e & ~se & ~nw & (~w | ~n)) | (w & ~sw & ~ne & (~e | ~n)))
    im[1:-1, 1:-1] = im[1:-1, 1:-1] & ~cond


def skeleton_image(
    size_x: int, size_y: int, thick: int, points: Sequence[Sequence[float]]
) -> NDArray[np.uint8]:
    """Skeleton of the polygon ``points`` (pixel coordinates) as a [x, y] image, 0 on the skeleton.

    The 1-pixel border keeps the C++'s 0/1 values; callers skip it.
    """
    px = [float(p[0]) for p in points]
    py = [float(p[1]) for p in points]
    im = _fill(size_x, size_y, px, py)
    for _ in range(thick):
        grow = im[1:-1, 1:-1].copy()
        for v in _nb(im).values():
            grow |= v
        im[1:-1, 1:-1] = grow
    while _thin_pass(im, True):
        _thin_pass(im, False)
    _stair(im, True)
    _stair(im, False)
    out = im.astype(np.uint8)
    out[1:-1, 1:-1] = np.where(im[1:-1, 1:-1], 0, 255)
    return out
