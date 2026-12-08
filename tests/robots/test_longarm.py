"""The long-link arm robot (``darkmapper.robots.longarm``): 2 links of 0.45 m per arm in the
dead-end tube (walls at y = +-0.2, closed at x = 2.6)."""

from pathlib import Path

import numpy as np
import pytest

from darkmapper import cli, config
from darkmapper.config import LongArmConfig, RunConfig
from darkmapper.mapping.local_node import LocalNode
from darkmapper.robots.arm import make_arm
from darkmapper.robots.arm.behaviors import fan
from darkmapper.robots.arm.body import ArmBody, ArmGroundTruth
from darkmapper.robots.arm.navigator import observe

DEAD_END = str(Path(config.__file__).parent / "data" / "short_dead_end.txt")
START = (1.5, 0.0, 0.0)  # facing the closed end, 1.1 m ahead


def make(face: bool):
    cfg = RunConfig(robot_type="longarm", map_file=DEAD_END)
    cfg.longarm.start = list(START)
    arm, walls = make_arm(cfg, cfg.longarm)
    body = ArmBody(arm)
    gen = observe(arm, body, ArmGroundTruth(arm, body, walls), face, True)
    frames = 0
    while True:
        try:
            next(gen)
        except StopIteration as stop:
            return arm, body, stop.value, frames
        arm.step()
        frames += 1
        assert frames < 5000, "sweep did not finish"


def test_defaults_reach_as_far_as_the_arm() -> None:
    a, b = config.ArmConfig(), LongArmConfig()
    assert b.num_links == 2 and b.link_length > 4 * b.link_width
    assert b.num_links * b.link_length == pytest.approx(a.num_links * a.link_length)
    assert len(fan(True, num_links=2)) == 2 * len(fan(True, num_links=1))


@pytest.mark.parametrize("face", [True, False])
def test_sweep_contacts_lie_on_the_walls(face: bool) -> None:
    arm, body, obs, frames = make(face)
    assert arm.params.num_joints == 4
    assert frames < 2000  # the 6-link arm takes about 5000
    assert len(obs.contacts) > 10
    for _, x, y in obs.contacts:
        # root frame: the base at (1.5, 0) facing +x, root yaw pi
        wx, wy = START[0] - x, -y
        assert min(0.2 - abs(wy), 2.6 - wx) < 0.06
        assert (wx > START[0]) == face  # on the swept arm's side
    # every link joint stayed in the tube, and the sweep ends straight
    assert np.abs(arm.link_poses()[:, 1]).max() < 0.2
    assert np.abs(arm.arm_angles()).max() < 0.05
    node = LocalNode(body, 0 if face else 1, 0.05, useBloom=False, useBend=False, obs=obs)
    hull = np.array(node.getBareHull())
    assert len(hull) > 4 and len(node.getBestMedialAxis()) > 2
    assert (hull[:, 0].mean() < 0) == face  # the front is the root frame's -x


def test_config_round_trip(tmp_path: Path) -> None:
    cfg = RunConfig(robot_type="longarm")
    cfg.longarm.num_links = 3
    path = tmp_path / "config.toml"
    path.write_text(config.to_toml(cfg))
    assert config.load(path) == cfg
    assert "longarm" in cli.ROBOTS
