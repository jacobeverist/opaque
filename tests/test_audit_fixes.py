"""Regression tests for bugs found in the December 2026 code audit."""

import random
from types import SimpleNamespace
from typing import Any

import pytest

from darkmapper.errors import DegenerateInputError
from darkmapper.mapping.navigation import computeNavigationPath
from darkmapper.mapping.spline_fit import SplineFit
from darkmapper.robots.arm.behaviors import fan


def test_navigation_path_leaves_the_cached_splice_unchanged():
    """A path read end to start is returned reversed without reversing the cached splice."""
    skel = [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]
    mapState = SimpleNamespace(getAllSplices2=lambda: [{"skelPath": skel}])
    assert computeNavigationPath(mapState, [2.0, 0.0], [0.0, 0.0]) == skel[::-1]
    assert skel == [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]


def test_degenerate_spline_fit_leaves_the_global_rng_alone():
    random.seed(123)
    state = random.getstate()
    with pytest.raises(DegenerateInputError):
        SplineFit([[1.0, 1.0], [1.0, 1.0], [1.0, 1.0]])
    assert random.getstate() == state


def test_fan_targets_follow_the_link_count():
    for n in (4, 6):
        targets = fan(True, n)
        assert {len(t) for t in targets} == {2 * n}


def test_seed_defaults_to_zero(monkeypatch):
    from darkmapper import config

    monkeypatch.delenv("DARKMAPPER_SEED", raising=False)
    assert config.seed() == 0
    monkeypatch.setenv("DARKMAPPER_SEED", "7")
    assert config.seed() == 7


def test_no_departure_point_is_not_a_unique_branch():
    from darkmapper.mapping import junctions

    result = junctions.checkUniqueBranch2(
        SimpleNamespace(), parentPathID=0, nodeID1=0, depAngle=0.0, depPoint=None
    )
    assert result == (False, -1)


def test_a_visited_path_end_stays_visited_when_the_paths_are_regenerated():
    """pathTermVisited marks pathTermsData too: generatePaths rebuilds pathTermsVisited from it.
    Marking only pathTermsVisited made the explorer choose a blocked end at every stop."""
    from darkmapper.mapping.map_state import MapState

    ms = MapState.__new__(MapState)
    ms.pathTermsVisited = {2: False}
    ms.pathTermsData = {2: {"isVisited": False}}
    ms.pathTermVisited(2)
    assert ms.pathTermsData[2]["isVisited"] is True


def test_an_odometry_estimate_is_reset_to_the_map_pose_before_a_destination_is_chosen():
    """With odometry the robot's estimate takes the map frame from the first stop on; it took
    the estimator's own pose until a destination was selected, so the first drives along map
    paths aimed at map-frame points from an estimate in the odometry frame."""
    from darkmapper.mapping.map_user import MapUser

    mu: Any = MapUser.__new__(MapUser)
    mu.destSelected = False
    mu.mapAlgorithm = SimpleNamespace(
        numNodes=2, mapState=SimpleNamespace(getNodeRawPose=lambda n: [1.36, 0.05, 3.1])
    )
    mu.currNode = SimpleNamespace(odomPose=[1.65, 0.0, 3.1], getEstPose=lambda: [1.65, 0.0, 3.1])
    assert mu.getMaxPose() == [1.36, 0.05, 3.1]
    mu.currNode.odomPose = None  # the snake: the estimator's pose until a destination
    assert mu.getMaxPose() == [1.65, 0.0, 3.1]
