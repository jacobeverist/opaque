"""Edge-case properties of the geometry kernels: finite output or DegenerateInputError, no hang."""

import math

import numpy as np
from hypothesis import given
from hypothesis import strategies as st

from darkmapper.errors import DegenerateInputError
from darkmapper.geometry.icp import _normalize
from darkmapper.geometry.pca import principal_axes
from darkmapper.geometry.polygons import alpha_shape
from darkmapper.geometry.pose import legacy_normalize
from darkmapper.geometry.se2 import normalize_angle

coord = st.floats(-50.0, 50.0, allow_nan=False)
points = st.lists(st.tuples(coord, coord), min_size=0, max_size=8)


@given(st.floats(allow_nan=False))
def test_angle_wrap_in_range(a):
    for wrap in (legacy_normalize, _normalize):
        r = wrap(a)
        assert math.isnan(r) or -math.pi <= r <= math.pi
    r = float(normalize_angle(a))
    assert math.isnan(r) or -math.pi <= r <= math.pi


@given(points)
def test_alpha_shape(pts):
    out = alpha_shape(0.04, pts)
    assert out.ndim == 2 and out.shape[1] == 2 and np.isfinite(out).all()


@given(points, st.booleans())
def test_principal_axes(pts, collinear):
    if collinear:
        pts = [(x, 2.0 * x + 1.0) for x, _ in pts]
    if len(pts) < 2:
        return
    a = np.asarray(pts)
    try:
        axes = principal_axes(np.cov(a[:, 0], a[:, 1]))
    except DegenerateInputError:
        return
    assert axes.shape == (2, 2) and np.isfinite(axes).all()
    assert math.isclose(float(np.hypot(*axes[0])), 1.0, abs_tol=1e-9)
