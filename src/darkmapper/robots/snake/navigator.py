"""The snake probe as a ``darkmapper.robot.Robot``: a poke of the front or back half against the
walls is an observation, a concertina step (or a step along a map path) a move.
``darkmapper.explore`` runs the exploration.

Each motion is a skill (``darkmapper.robots.snake.skills``) over a generator here that sets joint
targets for one frame per yield; ``frames`` then applies the anchor flag and torques, steps the
simulator and yields the joint errors.
"""

from __future__ import annotations

import logging
import random
from collections.abc import Generator, Iterator
from copy import deepcopy
from typing import Any

from darkmapper.estimation.contacts import AverageContacts
from darkmapper.explore import explore
from darkmapper.mapping.stable_pose import StablePose
from darkmapper.perception.posture import stabilized_root_pose
from darkmapper.robot import MoveResult, Observation
from darkmapper.robots.snake import skills
from darkmapper.robots.snake.behaviors.adaptive_step import AdaptiveStep
from darkmapper.robots.snake.behaviors.anchor_transition import AnchorTransition
from darkmapper.robots.snake.behaviors.front_extend import FrontExtend
from darkmapper.robots.snake.behaviors.hold_position import HoldPosition
from darkmapper.robots.snake.behaviors.hold_transition import HoldTransition
from darkmapper.robots.snake.behaviors.path_step import PathStep
from darkmapper.robots.snake.behaviors.poke_walls import PokeWalls
from darkmapper.robots.snake.body import SnakeBody, SnakeGroundTruth
from darkmapper.robots.snake.detectors import Ahead, WallAheadDetector, diverged
from darkmapper.skills import run

logger = logging.getLogger(__name__)

random.seed(0)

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
        self.cortex: Any = None
        self.tree: Any = None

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
        self.wall_ahead = WallAheadDetector()
        self.backtrack = 0  # path steps left to take in reverse
        self.restState: Any = None  # the posture the pokes return to
        self.frame = 0
        self._root = [0.0, 0.0, 0.0]  # the stabilized root pose of the last poke footprint
        self._travel = True  # the direction of the last path step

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
        yield from run(skills.anchor(self))
        yield from run(skills.settle(self))

    def reset_pose(self, pose: list[float]) -> None:
        self.contacts.resetPose(pose)

    def observe(self, face: bool, travel_dir: bool) -> Generator[None, None, Observation]:
        """Poke the front (``face`` True) or back half against the walls with the other half
        anchored, then return to the rest posture. Footprints are taken at rest and, while the
        posture is stable, every ``STABLE_EVERY`` frames with the root stabilized; contacts are
        the tip at each contact. Whether the way ahead is closed comes from the travel face's
        probe errors (``WallAheadDetector``); the first hit inverts the gait's curves."""
        zero = [0.0, 0.0, 0.0]
        obs = Observation(
            face=face,
            travel_dir=travel_dir,
            est_pose=self.body.est_root_pose(),
            posture=self.body.posture(zero),
            gnd_pose=self.truth.root_pose(),
        )
        yield from run(skills.poke(self, face, obs))
        yield from run(skills.rest(self))
        obs.corrected_posture = self.body.posture(self._root)

        if face == travel_dir:
            ahead = self.wall_ahead.update(obs.probe_error)
            if ahead is Ahead.FIRST_HIT:
                self.inversion *= -1
            obs.blocked = ahead is Ahead.BLOCKED
        logger.debug("sweep face %s: blocked %s", face, obs.blocked)
        return obs

    def move_along(self, path: list | None, dest: list | None) -> Generator[None, None, MoveResult]:
        """A concertina step forward (``path`` None): extend the front with the back held,
        then an adaptive step. Along ``path``: one path step, in reverse for
        ``BACKTRACK_STEPS`` steps after a tip left the path (``detectors.diverged``)."""
        if path is None:
            yield from run(skills.concertina_step(self))
            travel = True
        else:
            reverse = self.backtrack > 0
            self.backtrack = max(self.backtrack - 1, 0)
            yield from run(skills.path_step(self, path, reverse))
            travel = self._travel
            if not reverse and diverged(path, self.body.tip_poses()):
                logger.debug("backtracking: a tip left the path")
                self.backtrack = BACKTRACK_STEPS
        self.restState = deepcopy(self._state())
        return MoveResult(blocked=False, travel_dir=travel)

    # motions (darkmapper.robots.snake.skills): one frame per yield ---------------------------
    def _anchor(self) -> Iterator[None]:
        yield
        yield  # the initial anchoring waits two frames
        yield from self._run(AnchorTransition(self.robotParam, self.inversion))

    def _settle(self) -> Iterator[None]:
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

    def _poke(self, face: bool, obs: Observation) -> Iterator[None]:
        zero = [0.0, 0.0, 0.0]
        self._root = zero

        obs.evidence.add_sweep(obs)
        obs.truth.add("sweeps", root_world=self.truth.root_pose())

        def footprint() -> None:
            self._root = stabilized_root_pose(obs.posture, self.body.posture(zero))
            pieces = self.body.footprint(self._root)
            obs.footprints.append((pieces, self.body.footprint(self._root, face)))
            obs.evidence.add_sample(
                pieces, root_node=self._root, posture_node=self.body.posture(self._root)
            )
            # the snake's truth has no footprints table (its true footprint is not modelled)
            obs.truth.add(
                "samples",
                sweep=0,
                root_world=self.truth.root_pose(),
                posture_world=self.truth.posture(),
            )

        def contact(tip: tuple[float, float, float]) -> None:
            obs.contacts.append(tip)
            obs.evidence.add_points("m0", [tip[1:]])

        footprint()
        stable = StablePose(self.probe, self.body.root_node)
        poke = PokeWalls(
            self.robotParam,
            self.contacts,
            face,
            lambda direction: contact(self.body.tip(direction)),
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

    def _rest(self) -> Iterator[None]:
        rest = HoldTransition(self.robotParam)
        rest.reset(self.restState)
        self.torques = [self.probe.maxTorque] * self.numJoints
        yield
        yield from self._run(rest)

    def _concertina_step(self) -> Iterator[None]:
        state = self._state()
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

    def _path_step(self, path: list, reverse: bool) -> Iterator[None]:
        state = self._state()
        self.contacts.setCautious(True)
        step = PathStep(self.robotParam, state, self.contacts, self.inversion)
        step.setPath(list(reversed(path)) if reverse else deepcopy(path))
        step.computeCurve()
        self._travel = step.getDirection()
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
