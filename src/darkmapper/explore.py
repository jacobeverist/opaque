"""The exploration loop shared by the robots, as a ``py_trees`` tree (``tree``).

A stop is one sweep per entry of ``robot.faces`` in place; the sweeps become the stop's nodes,
which are localized together and the estimate reset to the map's pose. The robot first steps
forward, a stop after each step, until a step or the sweep facing the travel direction is
blocked. Then it steps along map paths toward unvisited path ends
(``MapUser.selectNextDestination``); an end counts as visited once a step toward it, or the
sweep after it, is blocked. The run ends with ``RunFinished`` once the map has more than
``cfg.max_poses`` nodes.

The tree is ``darkmapper/data/explore.xml``, in BehaviorTree.CPP v4 XML, so Groot2 can open
and edit it; ``darkmapper run --tree FILE`` (``RunConfig.tree_file``) runs another file. ``load``
builds the ``py_trees`` tree from it: ``Sequence`` and ``Fallback`` are ``py_trees`` sequences and
selectors with memory, ``ForceSuccess`` is ``FailureIsSuccess``, ``KeepRunningUntilFailure`` is
``Loop``, and every other element is a leaf named by its tag (or by ``ID`` in the
``<Action ID=...>`` form), made by ``leaves``. The XML's ``TreeNodesModel`` lists the leaves for
Groot2's palette.

Leaves that move the robot are skills (``darkmapper.skills.Skill``) over the robot's
generators; the others (``Check``) take no simulator step. One tick is one simulator step and
``Loop`` restarts its child in the same tick, so the tree runs the same frames as the loop it
replaced. The leaves share an ``ExploreState``.
"""

from __future__ import annotations

import logging
import xml.etree.ElementTree as ET
from collections.abc import Callable, Generator, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import py_trees
from py_trees.common import Status

from darkmapper import fallbacks
from darkmapper.mapping.map_user import MapUser
from darkmapper.robot import MoveResult, Observation, Robot, RunFinished
from darkmapper.skills import Motion, Outcome, Skill, tick

logger = logging.getLogger(__name__)

DEFAULT_TREE = Path(__file__).parent / "data" / "explore.xml"


def stop(robot: Robot, cfg: Any, travel: bool) -> Generator[None, None, Observation]:
    """Sweep, map the stop and reset the estimate; returns the first sweep facing ``travel``."""
    m = robot.mapGraph
    ahead = None
    sweeps = []
    for face in robot.faces:
        obs = yield from robot.observe(face, travel)
        m.add_observation(obs)
        sweeps.append(obs)
        if ahead is None and face == travel:
            ahead = obs
    m.pairDone()
    m.localizePose()
    robot.reset_pose(m.getMaxPose())
    m.saveLocalMap()
    m.saveState()
    if robot.cortex is not None:  # output only: nothing here reads it
        robot.cortex.add_stop(sweeps)
        robot.cortex.save("cortex.npz")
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


Leaves = dict[str, Callable[[str], py_trees.behaviour.Behaviour]]


def leaves(robot: Robot, cfg: Any) -> Leaves:
    """The leaves a tree file can use: XML tag to a constructor taking the node's name. The
    leaves of one call share an ``ExploreState``."""
    s = ExploreState()

    def start() -> Generator[None, None, None]:
        yield from robot.start()

    def make_map() -> None:
        robot.mapGraph = MapUser(robot.body, robot.truth, args=cfg)
        if cfg.cortex.enabled:
            from darkmapper.cortex import Cortex

            robot.cortex = Cortex(cfg.cortex)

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

    def step(gen: Callable[[], Generator[None, None, None]]) -> Callable[[str], Skill]:
        return lambda name: _step(name, gen)

    def check(fn: Callable[[], bool | None]) -> Callable[[str], Check]:
        return lambda name: Check(name, fn)

    return {
        "Start": step(start),
        "MakeMap": check(make_map),
        "Stop": step(do_stop),
        "MoveForward": step(move_forward),
        "SelectDestination": check(select_destination),
        "MoveToEnd": step(move_to_end),
        "MarkEndVisited": check(mark_visited),
        "AheadClear": check(ahead_clear),
        "MoveClear": check(move_clear),
        "EndOpen": check(end_open),
    }


COMPOSITES = {"Sequence": py_trees.composites.Sequence, "Fallback": py_trees.composites.Selector}
DECORATORS = {"ForceSuccess": py_trees.decorators.FailureIsSuccess, "KeepRunningUntilFailure": Loop}


def load(text: str, leaves: Leaves) -> py_trees.behaviour.Behaviour:
    """The ``py_trees`` tree of the BehaviorTree.CPP v4 XML ``text`` (the tree named by
    ``main_tree_to_execute``, or the only one); see the module doc. Raises ``ValueError`` for an
    element it does not know or a decorator without exactly one child."""
    root = ET.fromstring(text)
    trees = root.findall("BehaviorTree")
    main = root.get("main_tree_to_execute")
    found = [b for b in trees if b.get("ID") == main] if main else trees
    if len(found) != 1 or len(found[0]) != 1:
        raise ValueError(f"tree file: no single BehaviorTree with one root node (main {main!r})")
    return _build(found[0][0], leaves)


def _build(e: ET.Element, leaves: Leaves) -> py_trees.behaviour.Behaviour:
    tag = e.get("ID", e.tag) if e.tag in ("Action", "Condition") else e.tag
    name = e.get("name", tag)
    kids = list(e)
    if tag in COMPOSITES:
        return COMPOSITES[tag](name, memory=True, children=[_build(k, leaves) for k in kids])
    if tag in DECORATORS:
        if len(kids) != 1:
            raise ValueError(f"tree file: {tag} {name!r} has {len(kids)} children, not 1")
        return DECORATORS[tag](name, _build(kids[0], leaves))
    if tag in leaves:
        if kids:
            raise ValueError(f"tree file: leaf {tag} {name!r} has children")
        return leaves[tag](name)
    known = sorted([*COMPOSITES, *DECORATORS, *leaves])
    raise ValueError(f"tree file: unknown node {tag!r}; known: {', '.join(known)}")


def tree(robot: Robot, cfg: Any, path: str | Path = "") -> py_trees.behaviour.Behaviour:
    """The exploration tree of ``robot`` from the tree file ``path`` (default
    ``DEFAULT_TREE``)."""
    return load(Path(path or DEFAULT_TREE).read_text(), leaves(robot, cfg))


def explore(robot: Robot, cfg: Any) -> Iterator[None]:
    """One simulator step per yield, until ``RunFinished``. The tree is ``robot.tree``."""
    robot.tree = tree(robot, cfg, cfg.tree_file)
    yield from tick(robot.tree)
