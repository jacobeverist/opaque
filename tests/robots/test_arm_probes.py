"""The mount force sensor and the probes on the simulated arm (``robots.arm.probes``)."""

from typing import Any

import mujoco as _mujoco
import numpy as np

from darkmapper import cli, config
from darkmapper.robots.arm import make_arm
from darkmapper.robots.arm.behaviors import Sweep, fan

mujoco: Any = _mujoco  # the mujoco bindings ship no type information for pyright
MAP = "src/darkmapper/data/short_junction.txt"


def test_mount_force_is_the_wall_force_on_each_arm() -> None:
    """Minus the force the base exerts on link 0 (``cfrc_int``, as ``record.py`` reads it),
    turned into the base frame, at every frame of a sweep that presses walls."""
    cfg = config.RunConfig(map_file=MAP)
    cfg.arm.mount_force, cfg.arm.mount_force_noise = True, 0.0
    sim, _ = make_arm(cfg)
    n = sim.params.num_links
    mounts = [sim._links[0], sim._links[n]]
    gen = Sweep(sim, fan(True, n), lambda: None, lambda: None).run()
    next(gen)
    largest = 0.0
    for _ in range(3000):
        sim.step()
        mujoco.mj_forward(sim.model, sim.data)
        reading = sim.mount_force()
        assert reading is not None
        mujoco.mj_rnePostConstraint(sim.model, sim.data)
        yaw = sim.base_pose()[2]
        rot = np.array([[np.cos(yaw), np.sin(yaw)], [-np.sin(yaw), np.cos(yaw)]])
        ref = np.concatenate([rot @ -sim.data.cfrc_int[b, 3:5] for b in mounts])
        assert np.allclose(reading, ref, atol=1e-9)
        largest = max(largest, float(np.abs(ref).max()))
        next(gen)
    assert largest > 1.0  # the sweep touched a wall
    cfg.arm.mount_force = False
    assert make_arm(cfg)[0].mount_force() is None


def test_probes_run_inside_the_sweep_and_return_the_base() -> None:
    """A long-link front sweep with every probe enabled: some target end is probed, its result is
    on the record, and the base is back where it started (by odometry) at the sweep's end."""
    cfg = config.RunConfig(map_file=MAP, robot_type="longarm")
    cfg.longarm.probes = ["shift", "bend", "pair_shift"]
    nav = cli.build(cfg)
    start = nav.arm.odometry()
    gen = nav.observe(True, True)
    try:
        while True:
            next(gen)
            nav.arm.step()
    except StopIteration as stop:
        obs = stop.value
    probed = [ev["probe"] for ev in obs.events if "probe" in ev]
    assert probed and any(pr["used"] for pr in probed)
    for pr in probed:
        assert pr["frames"] > 0 and len(pr["angles"]) == nav.arm.params.num_joints
    assert np.linalg.norm(nav.arm.odometry()[:2] - start[:2]) < 0.01


def test_a_used_probe_keeps_some_candidates() -> None:
    """A probe that narrows an end to no candidates is not used, so the end's own answer stands:
    the back sweep in a narrow tube, where a pair shift kept none."""
    from darkmapper.robots.arm.navigator import ArmNavigator

    cfg = config.RunConfig(map_file="tools/analysis/contact_methods/maps/narrow_tube.txt")
    cfg.start_offset = 0.0
    cfg.arm.start = [0.4, 0.015, 0.03]
    cfg.arm.probes = ["shift", "bend", "pair_shift"]
    sim, walls = make_arm(cfg)
    nav = ArmNavigator(sim, walls, cfg)
    gen = nav.observe(False, True)
    try:
        next(gen)
        while True:
            sim.step()
            next(gen)
    except StopIteration as stop:
        obs = stop.value
    probes = [ev["probe"] for ev in obs.events if "probe" in ev]
    assert any(p["kind"] == "pair_shift" for p in probes)
    assert all(len(p["points"]) for p in probes if p["used"])
