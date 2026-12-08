"""alpha_shape and skeleton_image on shapes with known results."""

import numpy as np

from darkmapper.geometry.polygons import alpha_shape
from darkmapper.geometry.skeleton import _thin, skeleton_image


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


def test_alpha_shape_keeps_the_largest_area_of_split_components() -> None:
    # a thin strip sampled densely (more boundary vertices) beside a sparse square that does not
    # touch it: the square is the shape (an arm held straight next to a separate swept region)
    strip = [[-2.0 + x * 0.01, y * 0.01] for x in range(150) for y in range(2)]
    square = [[x * 0.1, y * 0.1] for x in range(11) for y in range(11)]
    loop = alpha_shape(0.01, strip + square)
    assert loop[:, 0].min() == 0.0 and abs(loop[:, 0].max() - 1.0) < 1e-9


def test_skeleton_of_thin_rectangle() -> None:
    out = skeleton_image(60, 60, 0, [[10, 25], [50, 25], [50, 35], [10, 35]])
    xs, ys = np.nonzero(out[1:-1, 1:-1] == 0)
    assert len(xs) > 20
    assert ys.max() - ys.min() <= 2
    assert 28 <= ys.mean() + 1 <= 32
    # one pixel thick: no 2x2 block of skeleton pixels
    s = out == 0
    assert not (s[:-1, :-1] & s[1:, :-1] & s[:-1, 1:] & s[1:, 1:])[1:-1, 1:-1].any()


def _thin_pass_numpy(im: np.ndarray, first: bool) -> bool:
    """The vectorized thinning pass skeleton_image used before the numba kernel."""
    d = {
        "N": im[:-2, 1:-1],
        "S": im[2:, 1:-1],
        "W": im[1:-1, :-2],
        "E": im[1:-1, 2:],
        "NW": im[:-2, :-2],
        "NE": im[:-2, 2:],
        "SW": im[2:, :-2],
        "SE": im[2:, 2:],
    }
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


def test_thin_matches_the_numpy_passes() -> None:
    rng = np.random.default_rng(0)
    for _ in range(20):
        im = rng.random((40, 50)) < 0.6
        im[[0, -1], :] = False
        im[:, [0, -1]] = False
        expected = im.copy()
        while _thin_pass_numpy(expected, True):
            _thin_pass_numpy(expected, False)
        got = im.copy()
        _thin(got)
        np.testing.assert_array_equal(got, expected)
