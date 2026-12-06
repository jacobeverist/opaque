"""Motions of the base + arm robot. Each ``step()`` runs one frame and returns True when done.

They command ``darkmapper.sim.mujoco_arm.MuJoCoArm`` directly; the snake's ``Behavior`` base
class describes a joint chain the arm does not have.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any

import numpy as np

CONTACT_ERROR = 0.3  # rad of joint error that counts as a contact
SETTLE_ERROR = 0.02  # rad; a target is reached when every joint is within this
MAX_FRAMES = 120  # frames per sweep target before moving on
SAMPLE_EVERY = 4  # frames between footprint samples


def fan(direction: bool, step_deg: float = 15.0, num_links: int = 6) -> list[list[float]]:
    """Arm targets for a sweep: the straight arm turned through the front half (``direction``
    True, -90 to 90 degrees from the base heading) or the back half (90 to 270), then the
    same with the outer joints curled each way, to reach around a bend."""
    lo = -90.0 if direction else 90.0
    angles = np.radians(np.arange(lo, lo + 180.0 + 1e-9, step_deg))
    targets = []
    for curl in (0.0, 0.35, -0.35):
        seq = angles if curl >= 0 else angles[::-1]
        for a in seq:
            targets.append([float(a)] + [curl] * (num_links - 1))
    return targets


class Sweep:
    """Move the arm through ``targets``. A target ends when the arm settles, when a joint error
    passes ``CONTACT_ERROR`` (``on_contact`` is called once for it) or after ``MAX_FRAMES``.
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
        arm.set_base_velocity(0.0, 0.0, 0.0)
        if targets:
            arm.set_arm_targets(targets[0])

    def step(self) -> bool:
        if self.index >= len(self.targets):
            return True
        self.arm.step()
        self.frames += 1
        if self.frames % SAMPLE_EVERY == 0:
            self.on_sample()
        err = self.arm.arm_errors()
        contact = err.max() > CONTACT_ERROR and self.frames > 10
        if contact:
            self.contacts += 1
            self.on_contact()
        if contact or err.max() < SETTLE_ERROR or self.frames >= MAX_FRAMES:
            self.index += 1
            self.frames = 0
            if self.index < len(self.targets):
                self.arm.set_arm_targets(self.targets[self.index])
        return self.index >= len(self.targets)


class DriveTo:
    """Drive the base to ``goal`` (x, y) in the estimated frame with the arm straight ahead,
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
        self.heading = heading  # base yaw to turn to while driving; None holds the yaw
        self.reached = False
        self.blocked = False
        self._stalled = 0
        self._frames = 0
        arm.set_arm_targets([0.0] * arm.params.num_links)

    def step(self) -> bool:
        x, y, yaw = self.est_pose()
        dx, dy = self.goal[0] - x, self.goal[1] - y
        dist = math.hypot(dx, dy)
        if dist < self.tol:
            self.reached = True
            self.arm.set_base_velocity(0.0, 0.0, 0.0)
            return True
        c, s = math.cos(yaw), math.sin(yaw)
        v = min(self.speed, 2.0 * dist) / dist
        wz = 0.0
        if self.heading is not None:
            wz = 1.0 * ((self.heading - yaw + math.pi) % (2 * math.pi) - math.pi)
        self.arm.set_base_velocity(v * (c * dx + s * dy), v * (-s * dx + c * dy), wz)
        self.arm.step()
        self._frames += 1
        self._stalled = self._stalled + 1 if self.arm.base_speed() < 0.01 else 0
        if self._frames > 30 and self._stalled > 30:
            self.blocked = True
            self.arm.set_base_velocity(0.0, 0.0, 0.0)
            return True
        return False
