"""The snake's event detectors and skills (``robots/snake/detectors.py``,
``robots/snake/skills.py``)."""

import pytest
from py_trees.common import Status

from darkmapper import cli, skills
from darkmapper.config import RunConfig
from darkmapper.errors import InvariantError
from darkmapper.robot import Observation
from darkmapper.robots.snake import skills as snake_skills
from darkmapper.robots.snake.detectors import Ahead, WallAheadDetector, diverged
from darkmapper.skills import Outcome


def test_wall_ahead_needs_two_hits_in_a_row() -> None:
    d = WallAheadDetector(error=1.0)
    high, low = [1.2, 1.0], [0.2, 0.1]
    assert d.update(high) is Ahead.FIRST_HIT
    assert d.update(low) is Ahead.CLEAR  # a clear sweep resets the count
    assert d.update(high) is Ahead.FIRST_HIT
    assert d.update(high) is Ahead.BLOCKED
    assert d.update(high) is Ahead.FIRST_HIT  # the count starts again after BLOCKED


def test_diverged() -> None:
    path = [[float(x), 0.0] for x in range(6)]
    assert not diverged(path, [[1.0, 0.5, 0.0], [3.0, -0.5, 0.0]])
    assert diverged(path, [[1.0, 0.5, 0.0], [3.0, 1.5, 0.0]])


@pytest.fixture(scope="module")
def nav():
    return cli.build(RunConfig(robot_type="snake"))


def finish(skill) -> int:
    return sum(1 for _ in skills.tick(skill))


def test_path_step_needs_a_path(nav) -> None:
    skill = snake_skills.path_step(nav, [[0.0, 0.0]], False)
    assert finish(skill) == 0
    assert skill.status == Status.FAILURE and skill.outcome is Outcome.PRECONDITION_FAILED
    assert skill.motion is None


def test_poke_needs_a_rest_posture(nav) -> None:
    assert nav.restState is None  # start has not run
    obs = Observation(face=True, travel_dir=True, est_pose=[0.0] * 3, posture=[])
    with pytest.raises(InvariantError, match="rest posture"):
        next(skills.run(snake_skills.poke(nav, True, obs)))
