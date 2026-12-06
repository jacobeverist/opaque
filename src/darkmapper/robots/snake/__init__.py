"""The snake probe: ``build`` makes the MuJoCo probe in the walls with ``TestNavigation``
attached. The probe steps the simulator and then runs the navigator each frame."""

from __future__ import annotations

from typing import Any

from darkmapper import config as cfg_mod


def build(cfg: Any) -> Any:
    from darkmapper.robots.snake.navigator import TestNavigation
    from darkmapper.robots.snake.probe import MuJoCoProbe
    from darkmapper.viz.cmd_draw import CmdDrawThings

    r = cfg.robot
    pos = [r.pos[0] + cfg.start_offset, r.pos[1], r.pos[2]]
    probe = MuJoCoProbe(
        r.quat, pos, r.num_segs, r.seg_length, r.seg_height, r.seg_width, r.max_torque, r.friction
    )
    navigator = TestNavigation(probe, CmdDrawThings(probe.robotParam), cfg)
    probe.addControl(navigator)
    probe.setWalls(cfg_mod.load_walls(cfg.map_file))
    return navigator
