"""The snake probe: ``build`` makes the MuJoCo probe in the walls and its
``SnakeNavigator``."""

from __future__ import annotations

from typing import Any

from darkmapper import config as cfg_mod


def build(cfg: Any) -> Any:
    from darkmapper.robots.snake.navigator import SnakeNavigator
    from darkmapper.robots.snake.probe import MuJoCoProbe

    r = cfg.robot
    pos = [r.pos[0] + cfg.start_offset, r.pos[1], r.pos[2]]
    probe = MuJoCoProbe(
        r.quat, pos, r.num_segs, r.seg_length, r.seg_height, r.seg_width, r.max_torque, r.friction
    )
    probe.setWalls(cfg_mod.load_walls(cfg.map_file))
    return SnakeNavigator(probe, cfg)
