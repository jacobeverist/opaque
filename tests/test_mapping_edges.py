"""Degenerate inputs to mapping helpers end in a defined result or DegenerateInputError."""

import math

import pytest

from darkmapper.errors import DegenerateInputError
from darkmapper.estimation.particle_filter import _displace_job
from darkmapper.mapping import icp_geometry
from darkmapper.mapping.skeletons import computeSkeletonFromImage


def test_no_point_within_angle_is_rejected_by_distance():
    p, i, dist = icp_geometry.findClosestPointWithAngle([[0.0, 0.0, 0.0]], [0.1, 0.0, 1.5], 0.3)
    assert p is None and i == 0 and dist == math.inf


def test_closest_point_of_nothing_raises():
    with pytest.raises(DegenerateInputError):
        icp_geometry.findClosestPointInA([], [0.0, 0.0])


def test_collinear_medial_points_raise_instead_of_retrying_forever():
    with pytest.raises(DegenerateInputError):
        computeSkeletonFromImage([[0.0, 0.0], [0.5, 0.0], [1.0, 0.0]])


def test_job_with_a_misnamed_field_fails_at_the_call():
    with pytest.raises(TypeError):
        _displace_job({"particleIndex": 0, "nodeID": 3})
