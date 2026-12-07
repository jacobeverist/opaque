"""The batched numba fill in LocalMaps.build against fill_quad, quad by quad."""

import numpy as np

from darkmapper.perception.local_maps import FREE, UNKNOWN, Grid, _fill_quads, fill_quad


def test_fill_quads_matches_fill_quad() -> None:
    grid = Grid(pixel_size=0.05, map_size=2.0)
    rng = np.random.default_rng(0)
    quads = []
    for _ in range(200):
        c = rng.uniform(-2.5, 2.5, 2)  # some past the image edge
        a, length, width = rng.uniform(-np.pi, np.pi), rng.uniform(0.0, 0.6), rng.uniform(0.0, 0.2)
        d, n = np.array([np.cos(a), np.sin(a)]), np.array([-np.sin(a), np.cos(a)])
        w = width / 2
        quads.append([c - w * n, c + length * d - w * n, c + length * d + w * n, c + w * n])
    expected = grid.blank(UNKNOWN)
    for q in quads:
        fill_quad(expected, [list(p) for p in q], grid)
    got = grid.blank(UNKNOWN)
    _fill_quads(got, np.array(quads), grid.div_pix, grid.pixel_size, FREE)
    assert (got == FREE).any()
    np.testing.assert_array_equal(got, expected)
