"""Edge-case properties of perception: each function returns finite output of its documented
shape or raises DegenerateInputError, and never hangs (pytest-timeout)."""

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from darkmapper.errors import DegenerateInputError
from darkmapper.perception.curves import MedialSpline, StableCurve, uniform_path
from darkmapper.perception.hull import alpha_hull
from darkmapper.perception.posture import gpac_pose
from darkmapper.perception.skeleton import (
    _clip_to_hull,
    _extend,
    _tail_cut,
    compute_skeleton,
    is_featureless,
    posture_skeleton,
)

coord = st.floats(-3.0, 3.0, allow_nan=False)
point = st.tuples(coord, coord)
# duplicates and short lists are the cases that broke long runs
points = st.lists(st.one_of(point, st.just((0.0, 0.0))), min_size=0, max_size=8)
pixel = st.tuples(st.integers(0, 6), st.integers(0, 6))


def finite(x) -> bool:
    return bool(np.isfinite(np.asarray(x, dtype=float)).all())


@given(points)
def test_alpha_hull(pts):
    try:
        out = alpha_hull(pts, 0.2)
    except DegenerateInputError:
        return
    assert len(out) > 2 and finite(out)


@given(points, st.floats(0.01, 1.0))
def test_uniform_path(pts, spacing):
    out = uniform_path(pts, spacing)
    assert finite(out) if out else not pts


@given(points)
def test_medial_spline(pts):
    try:
        s = MedialSpline(pts)
        us = s.u_steps(0.04)
    except DegenerateInputError:
        return
    assert us[0] == 0.0 and us[-1] == 1.0 and finite(s.points(us))


@given(st.lists(st.tuples(coord, coord, coord), min_size=39, max_size=39), st.booleans())
def test_posture_curves(posture, flat):
    if flat:
        posture = [(0.0, 0.0, 0.0)] * 39
    try:
        pose = gpac_pose(posture)
        fore, back = StableCurve(posture).poses()
    except DegenerateInputError:
        return
    assert finite(pose) and finite(fore) and finite(back)


@given(st.lists(pixel, min_size=1, max_size=8))
def test_extend(path):
    try:
        front, back = _extend(path, 3.0)
    except DegenerateInputError:
        return
    assert finite(front) and finite(back)


@given(st.lists(point, min_size=0, max_size=6))
def test_clip_to_hull(path):
    p = np.array([[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0]])
    q = np.roll(p, -1, axis=0)
    try:
        out = _clip_to_hull(path, p, q)
    except DegenerateInputError:
        return
    assert finite(out) if out else True


@given(points, st.booleans())
def test_tail_cut(pts, from_end):
    out = _tail_cut(pts, from_end)
    assert len(out) <= len(pts)


@given(points)
def test_is_featureless(pts):
    try:
        assert is_featureless(pts) in (True, False)
    except DegenerateInputError:
        pass


def test_is_featureless_on_a_line():
    assert is_featureless([[x * 0.1, 0.0] for x in range(20)])


def test_degenerate_hull_falls_back_to_posture():
    posture = [[0.05 * i - 1.0, 0.0, 0.0] for i in range(39)]
    tiny = [[0.0, 0.0], [0.001, 0.0], [0.0, 0.001], [0.0, 0.0]]
    with pytest.raises(DegenerateInputError):
        compute_skeleton(tiny, posture, 0, True, False)
    sk = posture_skeleton(posture)
    assert len(sk.medial_long_paths[0]) == 39 and not sk.is_bowtie
    assert sk.spatial_features[0]["bloomPoint"] is None


def test_a_long_path_without_widths_is_dropped(monkeypatch):
    # a T-shaped hull has several leaf-to-leaf paths; the second one's widths fail, so it is
    # dropped and the first is kept, with the per-path lists still in step
    from darkmapper import fallbacks
    from darkmapper.perception import skeleton

    monkeypatch.setenv(fallbacks.ENV, "0")
    posture = [[0.05 * i - 1.0, 0.0, 0.0] for i in range(39)]
    tee = [[-1.0, -0.1], [1.0, -0.1], [1.0, 0.1], [0.1, 0.1], [0.1, 0.8], [-0.1, 0.8]]
    tee += [[-0.1, 0.1], [-1.0, 0.1]]
    full = compute_skeleton(tee, posture, 0, True, False)
    assert len(full.long_paths) >= 2

    real, calls = skeleton.medial_widths, []

    def second_fails(medial, p, q):
        calls.append(1)
        if len(calls) == 2:
            raise DegenerateInputError("arc length table does not advance")
        return real(medial, p, q)

    monkeypatch.setattr(skeleton, "medial_widths", second_fails)
    sk = compute_skeleton(tee, posture, 0, True, False)
    assert len(sk.long_paths) == len(full.long_paths) - 1
    assert sk.long_paths[0] == full.long_paths[0]
    n = len(sk.long_paths)
    assert n == len(sk.leaf_pairs) == len(sk.medial_long_paths) == len(sk.medial_widths)
    assert n == len(sk.spatial_features) == len(sk.bowtie_values) == len(sk.medial_tail_cuts)
