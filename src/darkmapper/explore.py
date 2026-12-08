"""The exploration loop shared by the robots, as a ``py_trees`` tree (``tree``).

A stop is one sweep per entry of ``robot.faces`` in place; the sweeps become the stop's nodes,
which are localized together and the estimate reset to the map's pose. The robot first steps
forward, a stop after each step, until a step or the sweep facing the travel direction is
blocked. Then it steps along map paths toward unvisited path ends
(``MapUser.selectNextDestination``); an end counts as visited once a step toward it, or the
sweep after it, is blocked. The run ends with ``RunFinished`` once the map has more than
``cfg.max_poses`` nodes.

The tree::

    explore (sequence)
        start
        make map
        forward (sequence)
            forward steps (failure is success)
                loop
                    forward step (sequence): stop, ahead clear?, move forward, move clear?
            move clear? or stop (selector)
        path steps (loop)
            path step (sequence)
                select destination, move to end,
                move clear? or mark end visited (selector),
                stop,
                end open? or mark end visited (selector)

Leaves that move the robot are skills (``darkmapper.skills.Skill``) over the robot's
generators; the others (``Check``) take no simulator step. One tick is one simulator step and
``Loop`` restarts its child in the same tick, so the tree runs the same frames as the loop it
replaced. The leaves share an ``ExploreState``.
"""

from __future__ import annotations

import logging
from collections.abc import Callable, Generator, Iterator
from dataclasses import dataclass
from typing import Any

import py_trees
from py_trees.common import Status

from darkmapper import fallbacks
from darkmapper.mapping.map_user import MapUser
from darkmapper.robot import MoveResult, Observation, Robot, RunFinished
from darkmapper.skills import Motion, Outcome, Skill, tick

logger = logging.getLogger(__name__)


def stop(robot: Robot, cfg: Any, travel: bool) -> Generator[None, None, Observation]:
    """Sweep, map the stop and reset the estimate; returns the first sweep facing ``travel``."""
    m = robot.mapGraph
    ahead = None
    for face in robot.faces:
        obs = yield from robot.observe(face, travel)
        m.add_observation(obs)
        if ahead is None and face == travel:
            ahead = obs
    m.pairDone()
    m.localizePose()
    robot.reset_pose(m.getMaxPose())
    m.saveLocalMap()
    m.saveState()
    # so far, so a run that hangs or is killed still leaves its fallbacks
    fallbacks.write("fallbacks.json")
    logger.info("stop: %d nodes, %d paths", m.numNodes, len(m.mapAlgorithm.mapState.paths))
    if m.numNodes > cfg.max_poses:
        raise RunFinished()
    assert ahead is not None, "a stop sweeps both faces"
    return ahead


@dataclass
class ExploreState:
    """What the leaves of the tree pass to each other."""

    travel: bool = True  # the next stop's travel direction
    ahead: Observation | None = None  # the last stop's sweep facing the travel direction
    moved: MoveResult | None = None  # the last move
    term_id: Any = None  # the path end the robot is heading for
    way_point: Any = None
    way_path: Any = None


class Check(py_trees.behaviour.Behaviour):
    """A leaf that takes no simulator step: ``SUCCESS`` unless ``fn()`` returns False."""

    def __init__(self, name: str, fn: Callable[[], bool | None]):
        super().__init__(name)
        self.fn = fn

    def update(self) -> Status:
        return Status.FAILURE if self.fn() is False else Status.SUCCESS


class Loop(py_trees.decorators.Decorator):
    """Run the child again each time it succeeds, in the same tick; fails when it fails.
    ``py_trees.decorators.Repeat`` spends a tick between runs, which would be a simulator
    step."""

    def tick(self) -> Iterator[py_trees.behaviour.Behaviour]:
        if self.status != Status.RUNNING:
            self.initialise()
        while True:
            yield from self.decorated.tick()
            if self.decorated.status != Status.SUCCESS:
                break
        self.status = self.update()
        if self.status != Status.RUNNING:
            self.stop(self.status)
        yield self

    def update(self) -> Status:
        return self.decorated.status


def _step(name: str, gen: Callable[[], Generator[None, None, None]]) -> Skill:
    """A leaf that moves the robot: the generator's steps, always ``SUCCESS``."""
    return Skill(name, lambda: Motion(gen), success=[Outcome.DONE])


def tree(robot: Robot, cfg: Any) -> py_trees.behaviour.Behaviour:
    """The exploration tree of ``robot``; see the module doc."""
    s = ExploreState()

    def start() -> Generator[None, None, None]:
        yield from robot.start()

    def make_map() -> None:
        robot.mapGraph = MapUser(robot.body, robot.truth, args=cfg)

    def do_stop() -> Generator[None, None, None]:
        s.ahead = yield from stop(robot, cfg, s.travel)

    def move_forward() -> Generator[None, None, None]:
        s.moved = yield from robot.move_along(None, None)
        s.travel = s.moved.travel_dir

    def select_destination() -> None:
        m = robot.mapGraph
        termPoint, s.term_id = m.selectNextDestination()
        wayPoints, wayPaths = m.recomputePath(s.term_id, termPoint)
        s.way_point, s.way_path = wayPoints[0], wayPaths[0]

    def move_to_end() -> Generator[None, None, None]:
        s.moved = yield from robot.move_along(s.way_path, s.way_point)
        s.travel = s.moved.travel_dir
        logger.info("toward end %s at %s: blocked %s", s.term_id, s.way_point[:2], s.moved.blocked)

    def ahead_clear() -> bool:
        return s.ahead is not None and not s.ahead.blocked

    def move_clear() -> bool:
        return s.moved is None or not s.moved.blocked

    def end_open() -> bool:
        # fails when the move toward the end was clear but the sweep after it found it closed
        return move_clear() is False or ahead_clear()

    def mark_visited() -> None:
        robot.mapGraph.pathTermVisited(s.term_id)

    def or_mark(name: str, check: Callable[[], bool]) -> py_trees.composites.Selector:
        return py_trees.composites.Selector(
            f"{name} or mark end visited",
            memory=True,
            children=[Check(name, check), Check("mark end visited", mark_visited)],
        )

    forward_step = py_trees.composites.Sequence(
        "forward step",
        memory=True,
        children=[
            _step("stop", do_stop),
            Check("ahead clear?", ahead_clear),
            _step("move forward", move_forward),
            Check("move clear?", move_clear),
        ],
    )
    forward = py_trees.composites.Sequence(
        "forward",
        memory=True,
        children=[
            py_trees.decorators.FailureIsSuccess("forward steps", Loop("loop", forward_step)),
            py_trees.composites.Selector(
                "move clear? or stop",
                memory=True,
                children=[Check("move clear?", move_clear), _step("stop", do_stop)],
            ),
        ],
    )
    path_step = py_trees.composites.Sequence(
        "path step",
        memory=True,
        children=[
            Check("select destination", select_destination),
            _step("move to end", move_to_end),
            or_mark("move clear?", move_clear),
            _step("stop", do_stop),
            or_mark("end open?", end_open),
        ],
    )
    return py_trees.composites.Sequence(
        "explore",
        memory=True,
        children=[
            _step("start", start),
            Check("make map", make_map),
            forward,
            Loop("path steps", path_step),
        ],
    )


def explore(robot: Robot, cfg: Any) -> Iterator[None]:
    """One simulator step per yield, until ``RunFinished``. The tree is ``robot.tree``."""
    robot.tree = tree(robot, cfg)
    yield from tick(robot.tree)
