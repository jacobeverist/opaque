"""alpha_shape and skeleton_image on shapes with known results."""

import numpy as np

from darkmapper.geometry.polygons import alpha_shape
from darkmapper.geometry.skeleton import skeleton_image


def test_alpha_shape_square_and_hull() -> None:
    # filled unit square sampled on a grid: the boundary is the square outline
    grid = [[x * 0.1, y * 0.1] for x in range(11) for y in range(11)]
    loop = alpha_shape(0.01, grid)
    assert (loop[0] == loop[-1]).all()
    assert len(loop) - 1 == 40
    assert loop[:, 0].min() == 0.0 and abs(loop[:, 0].max() - 1.0) < 1e-9
    # a large alpha gives the convex hull
    assert len(alpha_shape(1e9, [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]])) == 5
    assert alpha_shape(1.0, [[0, 0], [1, 0]]).shape == (0, 2)


def test_skeleton_of_thin_rectangle() -> None:
    out = skeleton_image(60, 60, 0, [[10, 25], [50, 25], [50, 35], [10, 35]])
    xs, ys = np.nonzero(out[1:-1, 1:-1] == 0)
    assert len(xs) > 20
    assert ys.max() - ys.min() <= 2
    assert 28 <= ys.mean() + 1 <= 32
    # one pixel thick: no 2x2 block of skeleton pixels
    s = out == 0
    assert not (s[:-1, :-1] & s[1:, :-1] & s[:-1, 1:] & s[1:, 1:])[1:-1, 1:-1].any()
