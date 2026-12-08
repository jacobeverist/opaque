"""The snake's motions as skills (``darkmapper.skills``). Each runs one of the
``SnakeNavigator`` motion generators (anchor, settle, poke, rest, concertina step, path step),
which drive the ``robots.snake.behaviors`` classes one frame per yield."""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np

from darkmapper.robot import Observation
from darkmapper.robots.snake.behaviors.hold_position import HoldPosition
from darkmapper.skills import Check, Motion, Outcome, Skill

if TYPE_CHECKING:
    from darkmapper.robots.snake.navigator import SnakeNavigator


def _finite(nav: SnakeNavigator) -> Check:
    def check() -> str | None:
        if not np.isfinite(nav.probe.getProbeState()["joints"]).all():
            return "joint angles not finite"
        return None

    return check


def _hold(nav: SnakeNavigator) -> Callable[[], None]:
    """Hold every joint where it is, at full torque."""

    def halt() -> None:
        hold = HoldPosition(nav.robotParam)
        state = nav.probe.getProbeState()
        hold.reset(state)
        hold.step(state)
        nav._merge(hold.getJoints())
        nav.torques = [nav.probe.maxTorque] * nav.numJoints

    return halt


def _skill(nav: SnakeNavigator, name: str, gen: Callable, pre: Check = lambda: None) -> Skill:
    return Skill(
        name,
        lambda: Motion(gen),
        success=[Outcome.DONE],
        pre=pre,
        invariant=_finite(nav),
        halt=_hold(nav),
    )


def anchor(nav: SnakeNavigator) -> Skill:
    """Curl into the anchoring posture (``AnchorTransition``)."""
    return _skill(nav, "anchor", nav._anchor)


def settle(nav: SnakeNavigator) -> Skill:
    """Anchored, wait until the pose estimate is stable, then take it as the pose."""
    return _skill(nav, "settle", nav._settle)


def poke(nav: SnakeNavigator, face: bool, obs: Observation) -> Skill:
    """Poke the front (``face`` True) or back half against the walls (``PokeWalls``), adding
    footprints and contacts to ``obs``. Precondition: a rest posture to return to."""

    def pre() -> str | None:
        return None if nav.restState is not None else "no rest posture (start not run)"

    return _skill(nav, "poke", lambda: nav._poke(face, obs), pre)


def rest(nav: SnakeNavigator) -> Skill:
    """Return to the rest posture (``HoldTransition``)."""
    return _skill(nav, "rest", nav._rest)


def concertina_step(nav: SnakeNavigator) -> Skill:
    """Extend the front with the back held (``FrontExtend``), then a concertina step
    (``AdaptiveStep``)."""
    return _skill(nav, "concertina_step", nav._concertina_step)


def path_step(nav: SnakeNavigator, path: list, reverse: bool) -> Skill:
    """One step along ``path`` (``PathStep``), in reverse with ``reverse``. Precondition: a
    path of two or more points."""

    def pre() -> str | None:
        return None if len(path) >= 2 else f"path of {len(path)} points"

    return _skill(nav, "path_step", lambda: nav._path_step(path, reverse), pre)
