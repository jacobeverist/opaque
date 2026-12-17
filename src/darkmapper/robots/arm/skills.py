"""The arm's motions (``Sweep``, ``DriveTo``) as skills (``darkmapper.skills``), for the arm and
long-link robots and the ideal robot's drive."""

from __future__ import annotations

from collections.abc import Callable, Iterator
from typing import Any

import numpy as np

from darkmapper.robots.arm import probes
from darkmapper.robots.arm.behaviors import DriveTo, Sweep
from darkmapper.robots.arm.io import ArmIO
from darkmapper.skills import Check, Motion, Outcome, Skill


def _finite(arm: ArmIO) -> Check:
    def check() -> str | None:
        if not np.isfinite(arm.arm_angles()).all():
            return "arm angles not finite"
        if not np.isfinite(arm.odometry()).all():
            return "odometry not finite"
        return None

    return check


def _stop_base(arm: ArmIO) -> Callable[[], None]:
    return lambda: arm.set_base_velocity(0.0, 0.0, 0.0)


def sweep(
    arm: ArmIO,
    targets: list[list[float]],
    on_sample: Callable[[], None],
    on_contact: Callable[[], None],
    name: str = "sweep",
    on_end: Callable[[Outcome], Iterator[None] | None] | None = None,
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
        name,
        lambda: Sweep(arm, targets, on_sample, on_contact, on_end),
        success=[Outcome.DONE],
        pre=pre,
        invariant=_finite(arm),
        halt=_stop_base(arm),
    )


def probe(
    arm: ArmIO,
    kind: str,
    ev: dict[str, Any],
    end: Any,
    cp: Any,
    free: Callable[[np.ndarray], np.ndarray],
    home: np.ndarray,
) -> Skill:
    """A probe after a sweep target end (``probes.probe``) as a skill. Precondition: a probe
    kind ``probes.KINDS`` names."""

    def pre() -> str | None:
        return None if kind in probes.KINDS else f"probe {kind!r}: one of {probes.KINDS}"

    return Skill(
        f"probe {kind}",
        lambda: Motion(lambda: probes.probe(arm, kind, ev, end, cp, free, home)),
        success=[Outcome.DONE],
        pre=pre,
        invariant=_finite(arm),
        halt=_stop_base(arm),
    )


def drive_to(
    arm: ArmIO, goal: tuple[float, float], est_pose: Callable[[], list[float]], **kw: Any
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
