"""Motions of the base + arm robot. Each ``run()`` is a generator: it sets the commands for a
simulator step, yields, and reads the sensors after the caller has stepped the simulator. It
returns when the motion is done.

They command ``darkmapper.sim.mujoco_arm.MuJoCoArm`` (or any object with its methods); the
snake's ``Behavior`` base class describes a joint chain the arm does not have.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterator
from typing import Any

import numpy as np

from darkmapper.sim.robot import FRAME_DT

CONTACT_ERROR = 0.3  # rad of joint error that counts as a contact
SETTLE_ERROR = 0.02  # rad; a target is reached when every joint is within this
MAX_FRAMES = 120  # frames per sweep target before moving on
SAMPLE_EVERY = 4  # frames between footprint samples
STALL_SPEED = 0.002  # rad per frame; slower joints count as stopped
STALL_FRAMES = 5  # frames stopped with a joint error above CONTACT_ERROR: a contact
DRIVE_SLACK = 3.0  # a drive taking this many times its straight-line time at full speed is blocked


FOLD = 2.5  # rad; every joint of the folded arm bends this much one way: a coil within 0.16 m


def _reach(a: float, num_links: int) -> list[list[float]]:
    """Fold into a coil, turn joint 0 to heading ``a``, then straighten one joint at a time from
    the base, so the rest of the arm stays a small coil while it turns. The coil curls toward
    the arm's straight direction: curling away from it (counter-clockwise on the arm's left), the
    coil slides back across the base into the other arm's side when it meets the near wall."""
    bend = -FOLD if a > 0 else FOLD
    return [[a] + [0.0] * k + [bend] * (num_links - 1 - k) for k in range(num_links)]


def fan(direction: bool, step_deg: float = 15.0, num_links: int = 6) -> list[list[float]]:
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
    joint error above ``CONTACT_ERROR`` (a contact; ``on_contact`` is called once for it) or
    after ``MAX_FRAMES``.
    ``on_sample`` is called every ``SAMPLE_EVERY`` frames, to add the footprint to a node."""

    def __init__(
        self,
        arm: Any,
        targets: list[list[float]],
        on_sample: Callable[[], None],
        on_contact: Callable[[], None],
    ):
        self.arm = arm
        self.targets = targets
        self.on_sample = on_sample
        self.on_contact = on_contact
        self.index = 0
        self.frames = 0
        self.contacts = 0
        self._prev = np.asarray(arm.arm_angles(), dtype=float)
        self._stalled = 0
        arm.set_base_velocity(0.0, 0.0, 0.0)
        if targets:
            arm.set_arm_targets(targets[0])

    def run(self) -> Iterator[None]:
        while self.index < len(self.targets):
            yield
            self._after_step()

    def _after_step(self) -> None:
        self.frames += 1
        if self.frames % SAMPLE_EVERY == 0:
            self.on_sample()
        err = self.arm.arm_errors()
        angles = np.asarray(self.arm.arm_angles(), dtype=float)
        moving = np.abs(angles - self._prev).max() > STALL_SPEED
        self._prev = angles
        # a contact is a joint error left once the arm has stopped; while it moves toward a
        # new target the error is tracking lag
        self._stalled = 0 if moving or err.max() <= CONTACT_ERROR else self._stalled + 1
        contact = self._stalled >= STALL_FRAMES
        if contact:
            self.contacts += 1
            self.on_contact()
        if contact or err.max() < SETTLE_ERROR or self.frames >= MAX_FRAMES:
            self.index += 1
            self.frames = 0
            if self.index < len(self.targets):
                self.arm.set_arm_targets(self.targets[self.index])


class DriveTo:
    """Drive the base to ``goal`` (x, y) in the estimated frame with both arms straight,
    holding its yaw or turning it toward ``heading`` (gradually: a straight 0.9 m arm cannot
    turn round in a tube). ``est_pose`` returns
    the base's estimated (x, y, yaw). Ends at the goal (``reached``) or when the base stalls
    against a wall (``blocked``)."""

    def __init__(
        self,
        arm: Any,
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
        self._stalled = 0
        self._frames = 0
        x, y, _ = est_pose()
        dist = math.hypot(goal[0] - x, goal[1] - y)
        # the base can keep moving without closing on the goal (sliding along a wall), so the
        # stall check alone may never end the drive
        self._max_frames = int((DRIVE_SLACK * dist / speed + 1.0) / FRAME_DT)
        arm.set_arm_targets([0.0] * arm.params.num_joints)

    def run(self) -> Iterator[None]:
        while True:
            x, y, yaw = self.est_pose()
            dx, dy = self.goal[0] - x, self.goal[1] - y
            dist = math.hypot(dx, dy)
            if dist < self.tol:
                self.reached = True
                self.arm.set_base_velocity(0.0, 0.0, 0.0)
                return
            c, s = math.cos(yaw), math.sin(yaw)
            v = min(self.speed, 2.0 * dist) / dist
            wz = 3.0 * ((self.heading - yaw + math.pi) % (2 * math.pi) - math.pi)
            self.arm.set_base_velocity(v * (c * dx + s * dy), v * (-s * dx + c * dy), wz)
            yield
            self._frames += 1
            self._stalled = self._stalled + 1 if self.arm.base_speed() < 0.01 else 0
            if (self._frames > 30 and self._stalled > 30) or self._frames > self._max_frames:
                self.blocked = True
                self.arm.set_base_velocity(0.0, 0.0, 0.0)
                return
