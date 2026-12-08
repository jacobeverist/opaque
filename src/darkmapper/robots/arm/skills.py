"""The arm's motions as skills: ``py_trees`` behaviours with a contract.

A ``Skill`` wraps a motion (``Sweep``, ``DriveTo``: an object whose ``run()`` generator sets the
commands for one simulator step per yield and which sets ``outcome`` when it ends). Its
contract:

- ``pre``: checks before the motion starts; a failure ends the skill with
  ``Outcome.PRECONDITION_FAILED`` and the motion never starts.
- ``invariant``: checked after every simulator step; a failure ends it with
  ``Outcome.INVARIANT_VIOLATED``.
- ``success``: the outcomes that count as ``SUCCESS``; any other is ``FAILURE``.
- ``halt``: called when a parent interrupts the skill, to leave the robot at rest.

A check returns None when it holds, else the reason. One tick of the tree is one simulator
step: ``tick`` ticks until the tree finishes and yields between ticks, as the motions'
generators do, so a skill runs the same frames as its motion alone. Frame caps stay inside
the motions: ``py_trees.decorators.Timeout`` counts wall-clock time, which would make runs
depend on the machine.
"""

from __future__ import annotations

import logging
from collections.abc import Callable, Iterable, Iterator
from typing import Any

import numpy as np
import py_trees
from py_trees.common import Status

from darkmapper.robots.arm.behaviors import DriveTo, Outcome, Sweep

logger = logging.getLogger(__name__)

Check = Callable[[], str | None]


class Skill(py_trees.behaviour.Behaviour):
    """A motion with a precondition, an invariant and typed outcomes; see the module doc."""

    def __init__(
        self,
        name: str,
        make: Callable[[], Any],
        success: Iterable[Outcome],
        pre: Check = lambda: None,
        invariant: Check = lambda: None,
        halt: Callable[[], None] = lambda: None,
    ):
        super().__init__(name)
        self.make = make
        self.success = frozenset(success)
        self.pre = pre
        self.invariant = invariant
        self.halt = halt
        self.motion: Any = None
        self.outcome: Outcome | None = None
        self._run: Iterator[None] | None = None

    def initialise(self) -> None:
        self.motion, self._run, self.outcome = None, None, None

    def update(self) -> Status:
        if self._run is None:
            reason = self.pre()
            if reason is not None:
                return self._end(Outcome.PRECONDITION_FAILED, reason)
            self.motion = self.make()
            self._run = run = self.motion.run()
        elif (reason := self.invariant()) is not None:
            # checked after each simulator step, so not before the motion's first commands
            return self._end(Outcome.INVARIANT_VIOLATED, reason)
        else:
            run = self._run
        try:
            next(run)
        except StopIteration:
            return self._end(self.motion.outcome, "")
        return Status.RUNNING

    def terminate(self, new_status: Status) -> None:
        # a motion that ends leaves the robot as it means to (a sweep holds the base where it
        # started); only an interrupted one is halted
        if new_status == Status.INVALID and self._run is not None:
            self.halt()

    def _end(self, outcome: Outcome, reason: str) -> Status:
        self.outcome = outcome
        self.feedback_message = f"{outcome.value} {reason}".strip()
        if outcome in self.success:
            return Status.SUCCESS
        logger.debug("%s: %s", self.name, self.feedback_message)
        return Status.FAILURE


def tick(root: py_trees.behaviour.Behaviour) -> Iterator[None]:
    """Tick ``root`` once per simulator step until it finishes; one yield per step."""
    while True:
        root.tick_once()
        if root.status != Status.RUNNING:
            return
        yield


def _finite(arm: Any) -> Check:
    def check() -> str | None:
        if not np.isfinite(arm.arm_angles()).all():
            return "arm angles not finite"
        if not np.isfinite(arm.odometry()).all():
            return "odometry not finite"
        return None

    return check


def _stop_base(arm: Any) -> Callable[[], None]:
    return lambda: arm.set_base_velocity(0.0, 0.0, 0.0)


def sweep(
    arm: Any,
    targets: list[list[float]],
    on_sample: Callable[[], None],
    on_contact: Callable[[], None],
) -> Skill:
    """``Sweep`` as a skill. Precondition: one or more targets, one angle per arm joint."""
    n = arm.params.num_joints

    def pre() -> str | None:
        if not targets:
            return "no targets"
        if any(len(t) != n for t in targets):
            return f"a target without {n} angles"
        return None

    return Skill(
        "sweep",
        lambda: Sweep(arm, targets, on_sample, on_contact),
        success=[Outcome.DONE],
        pre=pre,
        invariant=_finite(arm),
        halt=_stop_base(arm),
    )


def drive_to(
    arm: Any, goal: tuple[float, float], est_pose: Callable[[], list[float]], **kw: Any
) -> Skill:
    """``DriveTo`` as a skill: ``SUCCESS`` when it reaches the goal, ``FAILURE`` (outcome
    ``STALLED`` or ``TIMEOUT``) when blocked. Precondition: a finite goal and pose estimate."""

    def pre() -> str | None:
        if not np.isfinite(goal).all():
            return f"goal {goal} not finite"
        if not np.isfinite(est_pose()).all():
            return "pose estimate not finite"
        return None

    return Skill(
        "drive_to",
        lambda: DriveTo(arm, goal, est_pose, **kw),
        success=[Outcome.REACHED],
        pre=pre,
        invariant=_finite(arm),
        halt=_stop_base(arm),
    )
