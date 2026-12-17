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

    # the evidence store holds the same sweep, its tables pointing at each other's rows
    ev = obs.evidence
    ends, samples = ev.table("ends"), ev.table("samples")
    assert ev.rows("sweeps") == 1 and len(ends["time"]) == len(obs.events)
    np.testing.assert_array_equal(ends["efforts"], [e["efforts"] for e in obs.events])
    assert (ends["probe"] != "").sum() == len(probed)
    assert ends["probe_used"].sum() == sum(pr["used"] for pr in probed)
    assert len(samples["time"]) == len(obs.footprints)
    assert samples["angles"].shape[1] == nav.arm.params.num_joints
    footprint_rows = ev.table("footprints")["sample"]
    assert footprint_rows.min() == 0 and footprint_rows.max() == len(samples["time"]) - 1
    for m in ev.methods():
        rows = ev.end_index(m)
        assert rows.max() < len(ends["time"])
        if m != "m0":  # every analysed point comes from an end D1 detected
            assert (rows >= 0).all() and ends["detected"][rows].all()
    assert any(m.startswith("probe_") for m in ev.methods())

    # the truth store has the same rows, and placing the evidence in the world through the
    # true start pose lands it on the truth, up to odometry drift
    gt = obs.truth
    for t in ("sweeps", "samples", "footprints", "ends"):
        assert gt.rows(t) == ev.rows(t), t
    np.testing.assert_array_equal(gt.table("footprints")["sample"], footprint_rows)
    x, y, a = gt.table("sweeps")["root_world"][0]
    rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    placed = ev.table("footprints")["quad_node"] @ rot.T + [x, y]
    assert np.abs(placed - gt.table("footprints")["quad_world"]).max() < 0.01
    touched = gt.table("ends")["touching"].any(1)
    contacts = gt.table("contacts")
    on_links = (contacts["end"] >= 0) & (contacts["link"] >= 0)
    assert touched.any() and set(contacts["end"][on_links]) <= set(np.flatnonzero(touched))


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
