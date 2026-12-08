"""Robot motions as skills: ``py_trees`` behaviours with a contract, for every robot.

A ``Skill`` wraps a motion: an object whose ``run()`` generator sets the commands for one
simulator step per yield and which sets ``outcome`` (an ``Outcome``) when it ends. ``Motion``
makes one from a generator function that returns its outcome. The contract:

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

The skills of each robot: ``darkmapper.robots.arm.skills`` (arm, longarm; the ideal robot's
drive) and ``darkmapper.robots.snake.skills``.

Nested skills: a motion can run skills of its own (``run``), as the exploration tree's leaves
(``darkmapper.explore``) run the robot's sweeps and drives. ``run`` adds such a skill to the
``children`` of the skill whose motion runs it, for the duration of that skill's run, so the
tree's display (``py_trees.display``) and ``iterate()`` show what is running inside a leaf.
The parent does not tick them; ``run`` does.
"""

from __future__ import annotations

import enum
import logging
from collections.abc import Callable, Generator, Iterable, Iterator
from typing import Any

import py_trees
from py_trees.common import Status

from darkmapper.errors import InvariantError

logger = logging.getLogger(__name__)

# the skills whose motion is advancing, innermost last: the parent of a skill ``run`` starts
_running: list[Skill] = []

Check = Callable[[], str | None]


class Outcome(enum.Enum):
    """How a motion, or one target of a sweep, ended."""

    DONE = "done"  # the motion went through all its steps (a sweep, a poke, a gait step)
    SETTLED = "settled"  # a sweep target: every joint within SETTLE_ERROR
    CONTACT = "contact"  # a sweep target: the arm stopped against something
    REACHED = "reached"  # a drive reached its goal
    STALLED = "stalled"  # a drive: the base stopped short of the goal
    TIMEOUT = "timeout"  # the frame cap ended it
    PRECONDITION_FAILED = "precondition_failed"  # a skill's precondition did not hold
    INVARIANT_VIOLATED = "invariant_violated"  # a skill's invariant failed during it


# outcomes no caller recovers from yet: a contract failure is a bug in the caller or the model
BROKEN = (Outcome.PRECONDITION_FAILED, Outcome.INVARIANT_VIOLATED)


class Motion:
    """A motion from a generator function: one simulator step per yield; it returns its
    ``Outcome`` (None counts as ``DONE``)."""

    def __init__(self, gen: Callable[[], Generator[None, None, Outcome | None]]):
        self.gen = gen
        self.outcome: Outcome | None = None

    def run(self) -> Iterator[None]:
        self.outcome = (yield from self.gen()) or Outcome.DONE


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
        self.children = []  # the skills the previous run of the motion ran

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
        _running.append(self)
        try:
            next(run)
        except StopIteration:
            return self._end(self.motion.outcome, "")
        finally:
            _running.pop()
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


def run(skill: Skill) -> Iterator[None]:
    """Tick ``skill`` to its end, one simulator step per yield; ``InvariantError`` when its
    contract fails. Inside another skill's motion, ``skill`` becomes one of its children."""
    if _running:
        skill.parent = _running[-1]
        _running[-1].children.append(skill)
    yield from tick(skill)
    if skill.outcome in BROKEN:
        raise InvariantError(f"{skill.name}: {skill.feedback_message}")
