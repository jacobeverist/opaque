"""The snake probe as a ``darkmapper.robot.Robot``: a poke of the front or back half against the
walls is an observation, a concertina step (or a step along a map path) a move.
``darkmapper.explore`` runs the exploration.

Each generator sets joint targets for one frame per yield; ``frames`` then applies the anchor
flag and torques, steps the simulator and yields the joint errors.
"""

from __future__ import annotations

import logging
import random
from collections.abc import Generator, Iterator
from copy import deepcopy
from typing import Any

import numpy as np

from darkmapper.estimation.contacts import AverageContacts
from darkmapper.explore import explore
from darkmapper.mapping.spline_fit import SplineFit
from darkmapper.mapping.stable_pose import StablePose
from darkmapper.perception.posture import stabilized_root_pose
from darkmapper.robot import MoveResult, Observation
from darkmapper.robots.snake.behaviors.adaptive_step import AdaptiveStep
from darkmapper.robots.snake.behaviors.anchor_transition import AnchorTransition
from darkmapper.robots.snake.behaviors.front_extend import FrontExtend
from darkmapper.robots.snake.behaviors.hold_position import HoldPosition
from darkmapper.robots.snake.behaviors.hold_transition import HoldTransition
from darkmapper.robots.snake.behaviors.path_step import PathStep
from darkmapper.robots.snake.behaviors.poke_walls import PokeWalls
from darkmapper.robots.snake.body import SnakeBody, SnakeGroundTruth

logger = logging.getLogger(__name__)

random.seed(0)

BLOCKED_ERROR = 1.1  # mean probe error of the travel face that counts as a wall ahead
DIVERGE_DIST = 1.0  # tip distance from the path (m) that starts a backtrack
BACKTRACK_STEPS = 2  # path steps taken in reverse after a divergence
STABLE_EVERY = 20  # frames between footprints while the posture is stable


class SnakeNavigator:
    """``darkmapper.robot.Robot`` for the snake probe (``probe.MuJoCoProbe``)."""

    camera_body = 9  # snake segment the viewer follows

    def __init__(self, probe: Any, cfg: Any):
        self.probe = probe
        self.cfg = cfg
        self.robotParam = probe.robotParam
        self.numJoints = self.robotParam["numJoints"]
        self.faces = [True, False]
        self.mapGraph: Any = None

        # the probe has not moved yet: its placement defines the estimator's frame
        self.insertionPose = probe.getActualJointPose(19)
        self.body = SnakeBody(probe, None)
        self.truth = SnakeGroundTruth(probe)
        self.contacts = AverageContacts(probe, self.insertionPose)
        self.body.contacts = self.contacts
        self.contacts.setTimerAliasing(5)

        self.torques = [probe.getProbeState()["torques"][i] for i in range(self.numJoints)]
        self.isAnchored = False
        self.inversion = 1  # sign of the gait's curves; flipped to get past a wall
        self.collisionCount = 0  # consecutive blocked sweeps ahead
        self.backtrack = 0  # path steps left to take in reverse
        self.restState: Any = None  # the posture the pokes return to
        self.frame = 0

    @property
    def sim(self) -> Any:
        """The MuJoCo model the viewer and recorder show (rebuilt when the walls are set)."""
        return self.probe.sim_snake.sim

    def frames(self) -> Iterator[Any]:
        """One frame per item: the control, the anchor flag and torques, the simulator step,
        then the joint errors. Ends with ``RunFinished``."""
        for _ in explore(self, self.cfg):
            self.probe.setAnchor(self.isAnchored)
            for i in range(self.numJoints):
                self.probe.setJointTorque(i, self.torques[i])
            self.probe.frameStarted()
            self.frame += 1
            yield self.probe.errors

    # helpers -------------------------------------------------------------------------------
    def _state(self) -> Any:
        return self.probe.getProbeState()

    def _merge(self, *jointLists: list) -> None:
        """Set each joint from the first list that gives it a value."""
        for i in range(self.numJoints):
            for joints in jointLists:
                if i < len(joints) and joints[i] is not None:
                    self.probe.setServo(i, joints[i])
                    break

    def _take_torques(self, behavior: Any) -> None:
        self.torques = [
            t if t is not None else self.probe.maxTorque for t in behavior.torques[: self.numJoints]
        ]

    def _run(self, behavior: Any, *, hold: Any = None, estimate: bool = False) -> Iterator[None]:
        """Step ``behavior`` once per frame until done; ``hold`` fills the joints it leaves.
        With ``estimate`` the pose estimator follows the behavior's mask."""
        while True:
            isDone = behavior.step(self._state())
            self._merge(behavior.getJoints(), *([hold.getJoints()] if hold else []))
            if estimate:
                self.contacts.setMask(behavior.getMask())
                self.contacts.step(self._state())
            if isDone:
                return
            yield

    # Robot ---------------------------------------------------------------------------------
    def start(self) -> Iterator[None]:
        """Anchor, then settle the estimator on stable reference joints; the estimate of joint
        19 becomes its pose."""
        yield
        yield  # the initial anchoring waits two frames
        yield from self._run(AnchorTransition(self.robotParam, self.inversion))
        self.isAnchored = True
        yield
        self.contacts = AverageContacts(self.probe, self.insertionPose)
        self.body.contacts = self.contacts
        while True:
            yield
            self.contacts.setMask([1.0] * self.numJoints)
            self.contacts.step(self._state())
            if self.contacts.isStable():
                break
        self.contacts.resetPose(self.contacts.getAveragePose(self.body.root_node))
        self.restState = deepcopy(self._state())

    def reset_pose(self, pose: list[float]) -> None:
        self.contacts.resetPose(pose)

    def observe(self, face: bool, travel_dir: bool) -> Generator[None, None, Observation]:
        """Poke the front (``face`` True) or back half against the walls with the other half
        anchored, then return to the rest posture. Footprints are taken at rest and, while the
        posture is stable, every ``STABLE_EVERY`` frames with the root stabilized; contacts are
        the tip at each contact. Blocked when the travel face's mean probe error reaches
        ``BLOCKED_ERROR`` twice in a row; the first time the gait's curves are inverted."""
        zero = [0.0, 0.0, 0.0]
        obs = Observation(
            face=face,
            travel_dir=travel_dir,
            est_pose=self.body.est_root_pose(),
            posture=self.body.posture(zero),
            gnd_pose=self.truth.root_pose(),
        )
        root = zero

        def footprint() -> None:
            nonlocal root
            root = stabilized_root_pose(obs.posture, self.body.posture(zero))
            obs.footprints.append((self.body.footprint(root), self.body.footprint(root, face)))

        footprint()
        stable = StablePose(self.probe, self.body.root_node)
        poke = PokeWalls(
            self.robotParam,
            self.contacts,
            face,
            lambda direction: obs.contacts.append(self.body.tip(direction)),
        )
        self.isAnchored = True
        while True:
            isDone = poke.step(self._state())
            self._merge(poke.getJoints())
            self._take_torques(poke)
            if poke.hasInitialized():
                stable.update()
                if self.frame % STABLE_EVERY == 0 and stable.isStable():
                    footprint()
            if isDone:
                break
            yield
        obs.probe_error = list(poke.curlErrors)

        rest = HoldTransition(self.robotParam)
        rest.reset(self.restState)
        self.torques = [self.probe.maxTorque] * self.numJoints
        yield
        yield from self._run(rest)
        obs.corrected_posture = self.body.posture(root)

        if face == travel_dir:
            if np.mean(obs.probe_error) >= BLOCKED_ERROR:
                if self.collisionCount >= 1:
                    obs.blocked = True
                    self.collisionCount = 0
                else:
                    self.inversion *= -1
                    self.collisionCount += 1
            else:
                self.collisionCount = 0
        logger.debug("sweep face %s: blocked %s", face, obs.blocked)
        return obs

    def move_along(self, path: list | None, dest: list | None) -> Generator[None, None, MoveResult]:
        """A concertina step forward (``path`` None): extend the front with the back held,
        then an adaptive step. Along ``path``: one path step, in reverse for
        ``BACKTRACK_STEPS`` steps after a tip diverged more than ``DIVERGE_DIST`` from it."""
        state = self._state()
        if path is None:
            self.contacts.setCautious(False)
            extend = FrontExtend(self.robotParam, self.contacts, True)
            extend.reset(state, True)
            hold = HoldPosition(self.robotParam)
            hold.reset(state)
            self.isAnchored = False
            yield
            yield from self._run(extend, hold=hold, estimate=True)
            step = AdaptiveStep(self.robotParam, self._state(), self.contacts, True, self.inversion)
            step.reset(self._state())
            step.setTopJoint(extend.getTopJoint())
            yield
            while True:
                isDone = step.step(self._state())
                self._merge(step.getJoints())
                self.contacts.setMask(step.getMask())
                self._take_torques(step)
                self.contacts.step(self._state())
                if isDone:
                    break
                yield
            travel = True
        else:
            self.contacts.setCautious(True)
            reverse = self.backtrack > 0
            self.backtrack = max(self.backtrack - 1, 0)
            step = PathStep(self.robotParam, state, self.contacts, self.inversion)
            step.setPath(list(reversed(path)) if reverse else deepcopy(path))
            step.computeCurve()
            travel = step.getDirection()
            self.isAnchored = False
            yield
            while True:
                isDone = step.step(self._state())
                self._merge(step.getJoints())
                self._take_torques(step)
                self.contacts.setMask(step.getMask())
                self.contacts.step(self._state())
                if isDone:
                    break
                yield
            self.isAnchored = True
            if not reverse:
                curve = SplineFit(path)
                div = max(curve.findClosestPoint(p)[0] for p in self.body.tip_poses())
                if div > DIVERGE_DIST:
                    logger.debug("backtracking: tip %.2f m off the path", div)
                    self.backtrack = BACKTRACK_STEPS
        self.restState = deepcopy(self._state())
        return MoveResult(blocked=False, travel_dir=travel)
