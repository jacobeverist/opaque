"""The base + two-arm robot: ``build`` makes the MuJoCo model in the walls and its
``ArmNavigator``."""

from __future__ import annotations

import os
from typing import Any

from darkmapper import config as cfg_mod


def build(cfg: Any) -> Any:
    from darkmapper.robots.arm.navigator import ArmNavigator
    from darkmapper.sim.mujoco_arm import ArmParams, MuJoCoArm

    a = cfg.arm
    if not a.faces or a.faces[0] is not True or False not in a.faces:
        raise ValueError(f"arm.faces {a.faces}: must start with true and contain false")
    params = ArmParams(
        base_radius=a.base_radius,
        num_links=a.num_links,
        link_length=a.link_length,
        link_width=a.link_width,
        max_torque=a.max_torque,
        odom_noise=a.odom_noise,
    )
    walls = cfg_mod.load_walls(cfg.map_file)
    seed = int(os.environ.get("DARKMAPPER_SEED", "0"))
    start = [a.start[0] + cfg.start_offset, a.start[1], a.start[2]]
    arm = MuJoCoArm(params, walls, start, seed=seed)
    return ArmNavigator(arm, walls, cfg)
