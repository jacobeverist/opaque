"""The evidence a sweep collects does not depend on the ground truth it records alongside."""

from typing import Any

import numpy as np

from darkmapper import cli, config
from darkmapper.robots.arm.body import ArmGroundTruth
from darkmapper.robots.arm.navigator import observe

SHIFT = np.array([1.0, -0.5])  # offset of the false truth (m)


class ShiftedTruth:
    """The simulator's true state moved by ``SHIFT``: a truth no sensor could see."""

    def __init__(self, sim: Any):
        self.sim = sim
        self.params = sim.params

    def base_pose(self) -> np.ndarray:
        return self.sim.base_pose() + [*SHIFT, 0.0]

    def link_poses(self) -> np.ndarray:
        return self.sim.link_poses() + [*SHIFT, 0.0]

    def wall_contacts(self) -> np.ndarray:
        return self.sim.wall_contacts() + [0.0, *SHIFT]

    def link_wall_contacts(self) -> set[int]:
        return self.sim.link_wall_contacts()


def sweep(shifted: bool) -> Any:
    cfg = config.RunConfig(map_file="src/darkmapper/data/short_junction.txt", robot_type="longarm")
    cfg.longarm.probes = ["shift", "bend", "pair_shift"]
    nav = cli.build(cfg)
    sim = ShiftedTruth(nav.arm) if shifted else nav.arm
    truth = ArmGroundTruth(sim, nav.body, nav.truth.walls())
    gen = observe(nav.arm, nav.body, truth, True, True, nav.probes, nav.contact_params)
    try:
        while True:
            next(gen)
            nav.arm.step()
    except StopIteration as stop:
        return stop.value


def test_evidence_is_the_same_whatever_the_truth() -> None:
    a, b = sweep(False), sweep(True)
    assert a.evidence.tables() == b.evidence.tables()
    for t in a.evidence.tables():
        for c, v in a.evidence.table(t).items():
            np.testing.assert_array_equal(v, b.evidence.table(t)[c], err_msg=f"{t}.{c}")
    shift = b.truth.table("samples")["root_world"] - a.truth.table("samples")["root_world"]
    np.testing.assert_allclose(shift[:, :2], np.broadcast_to(SHIFT, shift[:, :2].shape))
    assert a.truth.rows("contacts") > 0
