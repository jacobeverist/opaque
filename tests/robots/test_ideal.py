"""The ideal arm sensor (``darkmapper.robots.ideal.sensor``) on the T-junction map."""

import math
from pathlib import Path

import numpy as np
import pytest
import shapely

from darkmapper import config
from darkmapper.robots.ideal.sensor import free_region, sense

JUNCTION = Path(config.__file__).parent / "data" / "short_junction.txt"
R = 0.12  # base radius
REACH = 0.9


@pytest.fixture(scope="module")
def free():
    return free_region(config.load_walls(str(JUNCTION)))


def to_world(pose, pts):
    x, y, a = pose
    c, s = math.cos(a), math.sin(a)
    return np.column_stack([x + c * pts[:, 0] - s * pts[:, 1], y + s * pts[:, 0] + c * pts[:, 1]])


@pytest.mark.parametrize("front", [True, False])
def test_cells_are_free_reachable_and_on_the_arm_side(free, front: bool) -> None:
    # base at x 1.65 facing +x: root yaw = base yaw + pi
    pose = [1.65, 0.0, math.pi]
    mount, heading = ((-R, 0.0), math.pi) if front else ((R, 0.0), 0.0)
    r = sense(free, pose, mount, heading, REACH)
    assert len(r.cells) > 100
    assert r.dist.max() <= REACH
    # straight-line distance never exceeds the path length
    assert np.all(np.hypot(*(r.cells - mount).T) <= r.dist + 1e-9)
    # on the arm's side of the mount
    side = (r.cells[:, 0] - mount[0]) * math.cos(heading)
    assert np.all(side >= -1e-9)
    world = to_world(pose, r.cells)
    assert shapely.contains_xy(free, world[:, 0], world[:, 1]).all()
    # every contact lies on a wall
    for _, x, y in r.contacts:
        ((wx, wy),) = to_world(pose, np.array([[x, y]]))
        assert free.boundary.distance(shapely.Point(wx, wy)) < 1e-6


def test_front_arm_reaches_round_the_corner(free) -> None:
    """From x 1.65 the front mount is 0.63 m from the side branch opening (x 2.4 to 2.8): the
    region goes up the branch, less far than a straight line would allow."""
    pose = [1.65, 0.0, math.pi]
    r = sense(free, pose, (-R, 0.0), math.pi, REACH)
    world = to_world(pose, r.cells)
    up = world[world[:, 1] > 0.2]
    assert len(up) > 0
    assert 0.3 < up[:, 1].max() < 0.2 + REACH - 0.63 + 0.2
    # the reach stops short of the end wall at x 3.6
    assert world[:, 0].max() < 1.77 + REACH + 0.03


def test_mount_in_a_wall_senses_nothing(free) -> None:
    r = sense(free, [0.0, 5.0, 0.0], (-R, 0.0), math.pi, REACH)
    assert len(r.cells) == 0 and r.contacts == []
    assert r.quads() == []
