"""Exploration loop of the base + arm robot.

At each stop the arm sweeps the front half into a forward node and the back half into a
backward node; the pair is localized and the estimate reset to the map's pose. The robot first
drives forward ``STEP`` metres per stop until the arm ahead meets a wall, then steps ``STEP``
metres per stop along map paths toward unvisited path ends (``MapUser.selectNextDestination``);
an end counts as visited once a drive toward it is blocked. The run ends with ``RunFinished``
once the map has more than ``max_poses`` nodes.

``frames`` runs the control up to each simulator step, steps the simulator and yields the joint
errors; ``darkmapper.cli.run`` iterates it. The behaviors only set commands and read sensors.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Generator, Iterator
from typing import Any

import numpy as np

from darkmapper.mapping.map_user import MapUser
from darkmapper.robot import GroundTruth, Observation, RunFinished
from darkmapper.robots.arm.behaviors import DriveTo, Sweep, fan
from darkmapper.robots.arm.body import ArmBody, ArmGroundTruth

logger = logging.getLogger(__name__)

STEP = 0.3  # m of travel between stops


def point_along(path: np.ndarray, start: np.ndarray, dist: float) -> tuple[np.ndarray, float]:
    """The point ``dist`` along ``path`` from its point nearest ``start``, toward the path's
    end, and the path heading there. Past the end it continues along the last segment: the end
    of an arm map path is the edge of what the arm has swept, not of the tube."""
    i = int(np.argmin(np.hypot(*(path - start).T)))
    left = dist
    for j in range(i, len(path) - 1):
        seg = path[j + 1] - path[j]
        n = float(np.hypot(*seg))
        if n > 0 and left <= n:
            return path[j] + seg * (left / n), math.atan2(seg[1], seg[0])
        left -= n
    seg = path[-1] - path[max(len(path) - 2, 0)]
    a = math.atan2(seg[1], seg[0])
    return path[-1] + max(left, 0.0) * np.array([math.cos(a), math.sin(a)]), a


def observe(
    arm: Any, body: ArmBody, truth: GroundTruth, face: bool, travel_dir: bool
) -> Generator[None, None, Observation]:
    """Sweep the front (``face`` True) or back arm, one frame per yield. Returns the
    ``Observation``: the state at the start, a footprint every few frames and one at the end,
    and the tip at each contact."""
    zero = [0.0, 0.0, 0.0]
    obs = Observation(
        face=face,
        travel_dir=travel_dir,
        est_pose=body.est_root_pose(),
        posture=body.posture(zero),
        odom_pose=body.odometry_root(),
        gnd_pose=truth.root_pose(),
    )

    def sample() -> None:
        obs.footprints.append((body.footprint(zero), body.footprint(zero, face)))

    def contact() -> None:
        obs.contacts.append(body.tip(face))

    yield from Sweep(arm, fan(face), sample, contact).run()
    sample()
    return obs


class ArmNavigator:
    def __init__(self, arm: Any, walls: list, cfg: Any):
        self.arm = arm
        self.sim = arm  # the MuJoCo model the viewer and recorder show
        self.camera_body = 0  # the base
        self.body = ArmBody(arm)
        self.truth = ArmGroundTruth(arm, self.body, walls)
        self.cfg = cfg
        self.max_poses = cfg.max_poses
        self.mapGraph: Any = None

    def frames(self) -> Iterator[np.ndarray]:
        """One simulator step per item: the control up to the step, the step, then the joint
        errors. Ends with ``RunFinished``."""
        for _ in self._run():
            self.arm.step()
            yield self.arm.arm_errors()

    # one simulator step per yield ----------------------------------------------------------
    def _do(self, behavior: Any) -> Iterator[None]:
        yield from behavior.run()

    def _stop(self, travel_dir: bool) -> Iterator[None]:
        """Sweep the arms in ``cfg.arm.faces`` order into the forward and backward nodes,
        localize the pair, reset the estimate."""
        m = self.mapGraph
        for face in self.cfg.arm.faces:
            obs = yield from observe(self.arm, self.body, self.truth, face, travel_dir)
            m.add_observation(obs)
        m.pairDone()
        m.localizePose()
        self.body.reset_pose(m.getMaxPose())
        m.saveLocalMap()
        m.saveState()
        logger.info("stop: %d nodes, %d paths", m.numNodes, len(m.getMaxHyp().paths))
        if m.numNodes > self.max_poses:
            raise RunFinished()

    def _run(self) -> Iterator[None]:
        self.mapGraph = MapUser(self.body, self.truth, isStable=False, args=self.cfg)
        # explore forward until the arm ahead meets a wall
        while True:
            yield from self._stop(True)
            x, y, yaw = self.body.est_base_pose()
            goal = (x + STEP * math.cos(yaw), y + STEP * math.sin(yaw))
            drive = DriveTo(self.arm, goal, self.body.est_base_pose)
            yield from self._do(drive)
            if drive.blocked:
                break
        # step toward unvisited path ends, a stop after each drive. A path end moves outward as
        # the map grows; it is visited once a drive toward it is blocked
        yield from self._stop(True)
        while True:
            m = self.mapGraph
            termPoint, termID = m.selectNextDestination()
            wayPoints, wayPaths = m.recomputePath(termID, termPoint)
            dest, path = wayPoints[0], np.asarray(wayPaths[0], dtype=float)[:, :2]
            x, y, yaw = self.body.est_base_pose()
            if np.hypot(*(path[0] - dest[:2])) < np.hypot(*(path[-1] - dest[:2])):
                path = path[::-1]  # walk toward the destination
            goal, tangent = point_along(path, np.array([x, y]), STEP)
            # face along the path or against it, whichever is the smaller turn
            back = (tangent + math.pi + math.pi) % (2 * math.pi) - math.pi
            heading = min(
                (tangent, back), key=lambda h: abs((h - yaw + math.pi) % (2 * math.pi) - math.pi)
            )
            goal_xy = (float(goal[0]), float(goal[1]))
            drive = DriveTo(self.arm, goal_xy, self.body.est_base_pose, heading=heading)
            yield from self._do(drive)
            logger.info(
                "toward end %s at %s: drive to %s, blocked %s",
                termID,
                dest[:2],
                goal_xy,
                drive.blocked,
            )
            if drive.blocked:
                m.pathTermVisited(termID)
            yield from self._stop(True)
