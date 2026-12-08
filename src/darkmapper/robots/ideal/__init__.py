"""The base + two-arm robot with an ideal sensing arm: the arm robot's model and motion, but
each sweep records every free point the arm could reach (``sensor``) instead of the footprints
and contacts of a physical sweep. It is the best case to compare the proprioceptive sweeps
against."""

from __future__ import annotations

from typing import Any


def build(cfg: Any) -> Any:
    from darkmapper.robots.arm import make_arm
    from darkmapper.robots.ideal.navigator import IdealNavigator

    arm, walls = make_arm(cfg)
    return IdealNavigator(arm, walls, cfg)
