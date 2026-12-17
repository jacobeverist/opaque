"""Motions of the base + arm robot. Each ``run()`` is a generator: it sets the commands for a
simulator step, yields, and reads the sensors after the caller has stepped the simulator. It
returns when the motion is done.

They command an ``darkmapper.robots.arm.io.ArmIO`` (``darkmapper.sim.mujoco_arm.MuJoCoArm`` in
simulation); the
snake's ``Behavior`` base class describes a joint chain the arm does not have.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Callable, Iterator

import numpy as np

from darkmapper.robots.arm.detectors import BaseStallDetector, JointContactDetector, frames_at
from darkmapper.robots.arm.io import ArmIO
from darkmapper.skills import Outcome

SETTLE_ERROR = 0.02  # rad; a target is reached when every joint is within this
# frame counts at the detectors' reference period (60 Hz), scaled to ``ArmIO.dt``
MAX_FRAMES = 120  # frames per sweep target before moving on
SAMPLE_EVERY = 4  # frames between footprint samples
DRIVE_SLACK = 3.0  # a drive taking this many times its straight-line time at full speed is blocked


FOLD = 2.5  # rad (143 degrees); joint bend of the folded arm, alternating in sign


def _reach(a: float, num_links: int) -> list[list[float]]:
    """Fold, turn joint 0 to heading ``a``, then straighten one joint at a time from the base, so
    the rest of the arm stays folded while it turns: a straight arm cannot turn in a tube
    narrower than its length. The fold is an accordion, the joints after the first bending by
    ``FOLD`` alternately one way and the other, the first toward the arm's straight direction.
    It retracts the 6-link arm to within about 0.30 m of its mount, and at every heading and
    stage of straightening its links stay clear of each other and of the base (a curl with
    every joint bent one way intersects itself once the bend exceeds about 50 degrees)."""
    s = -1.0 if a > 0 else 1.0
    zig = [s * FOLD * (1 if k % 2 == 0 else -1) for k in range(num_links - 1)]
    return [[a] + [0.0] * k + zig[k:] for k in range(num_links)]


def fan(direction: bool, num_links: int, step_deg: float = 15.0) -> list[list[float]]:
    """Targets for both arms (front joints then back joints) for a sweep with the front arm
    (``direction`` True) or the back arm, -90 to 90 degrees from the arm's straight heading;
    the other arm stays straight. The arm reaches out at each heading until it settles or
    touches a wall (``_reach``): a straight 0.9 m arm cannot turn inside a tube narrower than
    its length. It ends straight, the posture ``DriveTo`` drives with."""
    straight = [0.0] * num_links
    targets = []
    for a in [*np.radians(np.arange(-90.0, 90.0 + 1e-9, step_deg)), 0.0]:
        for t in _reach(float(a), num_links):
            targets.append(t + straight if direction else straight + t)
    return targets


class Sweep:
    """Move the arm through ``targets``. A target ends when the arm settles, when it stops with a
    joint error above ``detectors.CONTACT_ERROR`` (a contact, from ``JointContactDetector``;
    ``on_contact`` is called once for it) or after ``MAX_FRAMES``; ``ends`` counts the targets
    by ``Outcome``. ``on_sample`` is called every ``SAMPLE_EVERY`` frames, to add the footprint
    to a node, and ``on_end`` with the ``Outcome`` at each target's end, before the next target
    is commanded; when it returns a motion (an iterator, one control step per item, such as a
    probe, ``robots.arm.probes``), the sweep runs it first and then commands the next target."""

    def __init__(
        self,
        arm: ArmIO,
        targets: list[list[float]],
        on_sample: Callable[[], None],
        on_contact: Callable[[], None],
        on_end: Callable[[Outcome], Iterator[None] | None] | None = None,
    ):
        self.arm = arm
        self.targets = targets
        self.on_sample = on_sample
        self.on_contact = on_contact
        self.on_end = on_end
        self.index = 0
        self.frames = 0
        self.contacts = 0
        self.ends: Counter[Outcome] = Counter()
        self.outcome: Outcome | None = None
        self.last_end: Outcome | None = None  # how the last target ended
        self.detector = JointContactDetector(arm.arm_angles(), dt=arm.dt)
        self.max_frames = frames_at(MAX_FRAMES, arm.dt)
        self.sample_every = frames_at(SAMPLE_EVERY, arm.dt)
        arm.set_base_velocity(0.0, 0.0, 0.0)
        if targets:
            arm.set_arm_targets(targets[0])
            self.detector.reset(arm.params.latency)

    def run(self) -> Iterator[None]:
        while self.index < len(self.targets):
            yield
            then = self._after_step()
            if then is not None:
                yield from then
                self.frames = 0
                if self.index < len(self.targets):
                    self.arm.set_arm_targets(self.targets[self.index])
                    self.detector.reset(self.arm.params.latency)
        self.outcome = Outcome.DONE

    def _after_step(self) -> Iterator[None] | None:
        self.frames += 1
        if self.frames % self.sample_every == 0:
            self.on_sample()
        err = self.arm.arm_errors()
        contact = self.detector.update(self.arm.arm_angles(), err)
        if contact:
            self.contacts += 1
            self.on_contact()
            end = Outcome.CONTACT
        elif err.max() < SETTLE_ERROR:
            end = Outcome.SETTLED
        elif self.frames >= self.max_frames:
            end = Outcome.TIMEOUT
        else:
            end = None
        if end is not None:
            self.ends[end] += 1
            self.last_end = end
            then = self.on_end(end) if self.on_end is not None else None
            self.index += 1
            self.frames = 0
            if then is not None:
                return then
            if self.index < len(self.targets):
                self.arm.set_arm_targets(self.targets[self.index])
                self.detector.reset(self.arm.params.latency)
        return None


class DriveTo:
    """Drive the base to ``goal`` (x, y) in the estimated frame with both arms straight,
    holding its yaw or turning it toward ``heading`` (gradually: a straight 0.9 m arm cannot
    turn round in a tube). ``est_pose`` returns
    the base's estimated (x, y, yaw). Ends at the goal (``reached``) or when the base stalls
    against a wall (``blocked``, ``BaseStallDetector``) or takes too long (``blocked``);
    ``outcome`` says which."""

    def __init__(
        self,
        arm: ArmIO,
        goal: tuple[float, float],
        est_pose: Callable[[], list[float]],
        speed: float = 0.3,
        tol: float = 0.02,
        heading: float | None = None,
    ):
        self.arm = arm
        self.goal = goal
        self.est_pose = est_pose
        self.speed = speed
        self.tol = tol
        # base yaw to turn to while driving; None holds the starting yaw against arm contacts
        self.heading = est_pose()[2] if heading is None else heading
        self.reached = False
        self.blocked = False
        self.outcome: Outcome | None = None
        self.detector = BaseStallDetector(dt=arm.dt)
        self._frames = 0
        x, y, _ = est_pose()
        dist = math.hypot(goal[0] - x, goal[1] - y)
        # the base can keep moving without closing on the goal (sliding along a wall), so the
        # stall check alone may never end the drive
        self._max_frames = int((DRIVE_SLACK * dist / speed + 1.0) / arm.dt)
        arm.set_arm_targets([0.0] * arm.params.num_joints)

    def run(self) -> Iterator[None]:
        while True:
            x, y, yaw = self.est_pose()
            dx, dy = self.goal[0] - x, self.goal[1] - y
            dist = math.hypot(dx, dy)
            if dist < self.tol:
                self.reached = True
                self.outcome = Outcome.REACHED
                self.arm.set_base_velocity(0.0, 0.0, 0.0)
                return
            c, s = math.cos(yaw), math.sin(yaw)
            v = min(self.speed, 2.0 * dist) / dist
            wz = 3.0 * ((self.heading - yaw + math.pi) % (2 * math.pi) - math.pi)
            self.arm.set_base_velocity(v * (c * dx + s * dy), v * (-s * dx + c * dy), wz)
            yield
            self._frames += 1
            stalled = self.detector.update(self.arm.base_speed())
            if stalled or self._frames > self._max_frames:
                self.blocked = True
                self.outcome = Outcome.STALLED if stalled else Outcome.TIMEOUT
                self.arm.set_base_velocity(0.0, 0.0, 0.0)
                return
