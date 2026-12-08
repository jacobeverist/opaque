"""Property tests for the mapping functions that take raw geometry: for any input they return a
usable answer or raise ``DegenerateInputError`` (or ``NoSolutionError``), never another exception
and never a hang (pytest-timeout)."""

import math

from hypothesis import given, settings
from hypothesis import strategies as st

from darkmapper.errors import DegenerateInputError, NoSolutionError
from darkmapper.mapping import icp_geometry
from darkmapper.mapping.functions import closestSegPoint
from darkmapper.mapping.origins import selectCommonOrigin, selectLocalCommonOrigin
from darkmapper.mapping.skeleton_paths import ensureEnoughPoints
from darkmapper.mapping.splices import getCurveOverlap, orientPath, orientPathLean
from darkmapper.mapping.spline_fit import SplineFit
from darkmapper.mapping.stable_curve import GlobalRandomStableCurve

# coordinates on a 1 cm grid, so that repeated and collinear points are common
coord = st.integers(-300, 300).map(lambda v: v / 100.0)
point = st.lists(coord, min_size=2, max_size=2)
points = st.lists(point, min_size=0, max_size=12)
WORLD = (DegenerateInputError, NoSolutionError)
# path samples as the mapper passes them: x, y, tangent angle
pose_pt = st.tuples(coord, coord, st.floats(-math.pi, math.pi)).map(list)
poses = st.lists(pose_pt, min_size=0, max_size=12)


@given(seg=st.lists(point, min_size=2, max_size=2), p=point)
def test_closest_segment_point(seg, p):
    try:
        dist, q = closestSegPoint(seg, p)
    except DegenerateInputError:
        assert seg[0] == seg[1]
        return
    # the distance to the segment's interior comes from acos and sin: about 1e-9 off
    assert dist >= 0.0 and math.isclose(dist, math.dist(q, p), abs_tol=1e-6)
    assert dist <= min(math.dist(seg[0], p), math.dist(seg[1], p)) + 1e-6


@given(path=points)
def test_ensure_enough_points(path):
    try:
        out = ensureEnoughPoints(path, minPoints=5)
    except DegenerateInputError:
        return
    assert len(out) > 5
    assert out[0][:2] == path[0][:2] and out[-1][:2] == path[-1][:2]
    steps = [math.dist(a, b) for a, b in zip(out, out[1:], strict=False)]
    assert all(0.0 < d <= 0.08 + 1e-9 for d in steps)


@given(pts=points)
def test_spline_fit(pts):
    try:
        curve = SplineFit(pts, smooth=0.1)
        samples = curve.getUniformSamples()
    except DegenerateInputError:
        return
    assert all(math.isfinite(v) for s in samples for v in s)


# a posture is 39 poses (x, y, angle); few distinct values, so coincident poses are common
posture = st.lists(
    st.tuples(st.sampled_from([0.0, 0.01, 0.3]), st.sampled_from([0.0, 0.02]), coord).map(list),
    min_size=39,
    max_size=39,
)


@given(p=posture)
def test_stable_curve(p):
    try:
        curve = GlobalRandomStableCurve(p)
        poses = curve.getPoses()
    except DegenerateInputError:
        return
    assert all(math.isfinite(v) for pose in poses for v in pose)


@given(pts=st.lists(point, min_size=1, max_size=12), p=point, ang=st.floats(0.0, math.pi))
def test_closest_point_with_angle(pts, p, ang):
    pts3 = [[x, y, 0.0] for x, y in pts]
    pnt = [p[0], p[1], 0.0]
    q, i, dist = icp_geometry.findClosestPointWithAngle(pts3, pnt, ang)
    if q is None:  # no point within the angle
        assert dist == math.inf
        return
    assert 0 <= i < len(pts3) and q == pts3[i]
    assert math.isclose(dist, math.dist(q[:2], p), abs_tol=1e-9)


@settings(max_examples=30)  # each example fits two splines: about 0.7 s
@given(path1=points, path2=points)
def test_common_origin(path1, path2):
    try:
        selectCommonOrigin(path1, path2)
    except WORLD:
        return


@settings(max_examples=30)  # fits two splines per example
@given(path=points, medial=points, pose=pose_pt)
def test_local_common_origin(path, medial, pose):
    try:
        selectLocalCommonOrigin(path, medial, pose)
    except WORLD:
        return


@given(curve1=poses, curve2=poses)
def test_curve_overlap(curve1, curve2):
    try:
        overlap = getCurveOverlap(curve1, curve2)
    except WORLD:
        return
    assert overlap >= 0.0


@settings(max_examples=30)
@given(path=poses, ref=poses)
def test_orient_path(path, ref):
    try:
        orientPath(path, ref)  # uniform spline samples of the path or its reverse
    except WORLD:
        pass
    # the path or its reverse, point for point
    out = orientPathLean(path, ref)
    assert [p[:2] for p in out] in ([p[:2] for p in path], [p[:2] for p in path[::-1]])


@given(pts=st.lists(point, min_size=0, max_size=12))
def test_enclosing_circle(pts):
    try:
        radius, center = icp_geometry.computeEnclosingCircle(pts)
    except WORLD:
        return
    assert radius >= 0.0
    assert all(math.dist(p, center) <= radius + 1e-9 for p in pts) or len(pts) > 2
