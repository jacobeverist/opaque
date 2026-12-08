"""The exploration loop shared by the robots.

A stop is one sweep per entry of ``robot.faces`` in place; the sweeps become the stop's nodes,
which are localized together and the estimate reset to the map's pose. The robot first steps
forward, a stop after each step, until a step or the sweep facing the travel direction is
blocked. Then it steps along map paths toward unvisited path ends
(``MapUser.selectNextDestination``); an end counts as visited once a step toward it, or the
sweep after it, is blocked. The run ends with ``RunFinished`` once the map has more than
``cfg.max_poses`` nodes.
"""

from __future__ import annotations

import logging
from collections.abc import Generator, Iterator
from typing import Any

from darkmapper import fallbacks
from darkmapper.mapping.map_user import MapUser
from darkmapper.robot import Observation, Robot, RunFinished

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


def explore(robot: Robot, cfg: Any) -> Iterator[None]:
    """One simulator step per yield, until ``RunFinished``."""
    yield from robot.start()
    robot.mapGraph = MapUser(robot.body, robot.truth, args=cfg)
    travel = True
    while True:
        ahead = yield from stop(robot, cfg, travel)
        if ahead.blocked:
            break
        moved = yield from robot.move_along(None, None)
        travel = moved.travel_dir
        if moved.blocked:
            yield from stop(robot, cfg, travel)
            break
    m = robot.mapGraph
    while True:
        termPoint, termID = m.selectNextDestination()
        wayPoints, wayPaths = m.recomputePath(termID, termPoint)
        moved = yield from robot.move_along(wayPaths[0], wayPoints[0])
        travel = moved.travel_dir
        logger.info("toward end %s at %s: blocked %s", termID, wayPoints[0][:2], moved.blocked)
        if moved.blocked:
            m.pathTermVisited(termID)
        ahead = yield from stop(robot, cfg, travel)
        if ahead.blocked and not moved.blocked:
            m.pathTermVisited(termID)
