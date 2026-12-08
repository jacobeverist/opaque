"""The base + two-arm robot with a few long links per arm, its settings in ``cfg.longarm`` (a
``LongArmConfig``; by default 2 links of 0.45 m per arm: 4 joints instead of 12, the same
reach). The model, driving, odometry, sweep and navigator are the arm robot's
(``darkmapper.robots.arm``). For each heading the sweep folds the arm, turns it and straightens
it joint by joint: two targets per heading with 2 links, so a sweep takes about a quarter of the
6-link arm's frames."""

from __future__ import annotations

from typing import Any


def build(cfg: Any) -> Any:
    from darkmapper.robots.arm import make_arm
    from darkmapper.robots.arm.navigator import ArmNavigator

    arm, walls = make_arm(cfg, cfg.longarm)
    return ArmNavigator(arm, walls, cfg, cfg.longarm)
