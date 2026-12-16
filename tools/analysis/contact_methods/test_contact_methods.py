"""Checks of the contact-methods recorder and methods. Run by path:

    uv run pytest tools/analysis/contact_methods/test_contact_methods.py -q -o addopts=''
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import record  # noqa: E402

from darkmapper.config import RunConfig  # noqa: E402

TRUTH_WORDS = ("base", "link", "contact", "point", "wall")


@pytest.fixture(scope="module")
def short_case():
    case = dict(name="t", map="short_dead_end.txt", start=[1.0, 0.0, 0.0], split="dev")
    return record.sweep_case(RunConfig(), case, 0)


def test_sensor_rows_carry_no_truth(short_case):
    sens, truth, runs = short_case
    assert not [k for k in sens if any(w in k for w in TRUTH_WORDS)]
    assert set(truth) == {"base", "links", "link_contact", "base_contact", "point_index",
                          "point_link", "point_xy"}
    assert [r["face"] for r in runs] == [True, False]
    n = len(sens["frame"])
    assert all(len(sens[k]) == n for k in record.SENSOR_KEYS)
    assert len(truth["base"]) == n


def test_target_ends_cover_both_sweeps(short_case):
    sens, _, _ = short_case
    ends = list(zip(sens["end_run"], sens["end_target"]))
    assert ends == [(r, t) for r in (0, 1) for t in range(84)]
    assert set(sens["end_outcome"]) <= {"contact", "settled", "timeout"}


def test_efforts_are_the_servo_force_of_the_step(short_case):
    """Read before mj_forward: with the ideal servo and no effort noise the effort is the
    position servo's force of the step's last substep, so it is within the torque limit and
    saturates against walls."""
    sens, truth, _ = short_case
    effort = np.asarray(sens["effort"])
    assert np.abs(effort).max() <= 2.0 + 1e-9
    touching = np.asarray(truth["link_contact"]).any(1)
    assert np.isclose(np.abs(effort[touching]).max(), 2.0)


def test_start_in_a_wall_is_refused():
    case = dict(name="t", map="short_dead_end.txt", start=[2.0, 0.0, 0.0], split="dev")
    with pytest.raises(ValueError, match="starts in contact"):
        record.sweep_case(RunConfig(), case, 0)


# methods ---------------------------------------------------------------------------------------

import methods as M  # noqa: E402

from darkmapper.sim.mujoco_arm import ArmParams  # noqa: E402

P = ArmParams()
BODY = M.arm_geometry(P)
BENT = np.array([0.3, -0.4, 0.5, 0.2, -0.3, 0.4] + [0.0] * 6)


def synthetic(k: int, s: float, side: int = 1, force: float = 5.0):
    """Joints of the bent front arm and the torque of a compressive force on link k's side,
    a fraction s along it."""
    joints = M.links(BODY, BENT, True)
    x, y, h = joints[k]
    d = np.array([np.cos(h), np.sin(h)])
    n = side * np.array([-d[1], d[0]])
    p = np.array([x, y]) + s * P.link_length * d + P.link_width / 2 * n
    tau = force * M.point_torques(joints, k, p[None], n[None])[0]
    return joints, p, tau


def fit(tau, joints):
    return M.candidates(*M.fit_contact(tau, joints, P.link_length, P.link_width),
                        keep=0.02, floor=0.1, min_force=0.5)


def test_fit_recovers_a_known_contact():
    joints, p, tau = synthetic(4, 0.6)
    cp, cl = fit(tau, joints)
    assert len(cp) and set(cl) == {4}
    assert np.linalg.norm(cp - p, axis=1).min() < M.SURFACE_STEP


def test_distal_contact_has_no_proximal_candidates():
    joints, _, tau = synthetic(5, 0.5)
    _, cl = fit(tau, joints)
    assert set(cl) == {5}
    assert M.residual_link(tau, 0.05) == 5


def test_base_link_contact_keeps_alternatives():
    """One torque equation (link 0): points along the whole side fit, and so do points of link 1
    whose force line passes through joint 1, so the set is wide and not one link."""
    joints, _, tau = synthetic(0, 0.5)
    cp, cl = fit(tau, joints)
    assert 0 in set(cl)
    assert np.linalg.norm(cp[:, None] - cp[None], axis=2).max() > 0.05


def test_no_torque_is_unresolved():
    joints = M.links(BODY, BENT, True)
    cp, _ = fit(np.zeros(6), joints)
    assert len(cp) == 0
    assert M.residual_link(np.zeros(6), 0.05) is None


def test_saturated_servo_torque_and_delay():
    sv = dict(kp=20.0, kv=0.0, damping=0.5, max_torque=2.0)
    tau = M.servo_torque(np.array([[1.0, 0.01]]), np.zeros((1, 2)), np.zeros((1, 2)), sv)
    assert np.allclose(tau, [[-2.0, -0.2]])
    cmd = np.arange(5.0)[:, None]
    assert M.delayed(cmd, 2)[:, 0].tolist() == [0.0, 0.0, 0.0, 1.0, 2.0]


def test_free_filter_rejects_swept_space():
    import evaluate as E
    from darkmapper.perception.local_maps import Grid, LocalMaps

    grid = Grid(0.05, BODY.map_size)
    maps = LocalMaps(grid, BODY.seg_length, BODY.seg_width, True)
    for a in np.linspace(-0.6, 0.6, 25):  # the straight front arm fanned about its first joint
        BODY.arm.arm_angles = lambda a=a: np.array([a] + [0.0] * 11)
        maps.add_footprint(BODY.footprint([0, 0, 0]), BODY.footprint([0, 0, 0], True))
    maps.build()
    inside = np.array([[-0.5, 0.0]])  # on the straight front arm's centre line
    outside = np.array([[-0.5, 0.6]])
    assert not E.outside_free(inside, maps.occ, grid)[0]
    assert E.outside_free(outside, maps.occ, grid)[0]


def test_inference_ignores_truth(tmp_path):
    """Inference reads sensors and the manifest only: removing truth changes nothing."""
    import json

    import evaluate as E

    case = dict(name="t", map="short_junction.txt", start=[2.0, 0.0, 0.0], split="dev")
    sens, truth, runs = record.sweep_case(RunConfig(), case, 0)
    man = dict(runs=runs, params=P.__dict__,
               servo=dict(kp=P.kp, kv=P.kv, damping=P.joint_damping, max_torque=P.max_torque,
                          latency=0, dt=P.control_dt))
    prm = json.loads((Path(__file__).parent / "params.json").read_text())
    s = {k: np.asarray(v) for k, v in sens.items()}
    a = E.infer(s, man, prm, "dev")
    b = E.infer({k: v.copy() for k, v in s.items()}, man, prm, "dev")
    assert [r["m0_detect"] for r in a] == [r["m0_detect"] for r in b]
    assert all(np.array_equal(x["m2"][0], y["m2"][0]) for x, y in zip(a, b) if "m2" in x)
    assert not any(k in s for k in truth)


def test_friction_cone_fit_explains_a_tangential_force():
    joints = M.links(BODY, BENT, True)
    x, y, h = joints[3]
    d = np.array([np.cos(h), np.sin(h)])
    n = np.array([-d[1], d[0]])
    p = np.array([x, y]) + 0.6 * P.link_length * d + P.link_width / 2 * n
    # 4 N into the link plus 2 N along it (within a cone of mu = 1)
    tau = 4.0 * M.point_torques(joints, 3, p[None], n[None])[0] + \
        2.0 * M.point_torques(joints, 3, p[None], -d[None])[0]
    pts, _, res0, _ = M.fit_contact(tau, joints, P.link_length, P.link_width)
    pts, _, res1, lam = M.fit_contact(tau, joints, P.link_length, P.link_width, mu=1.0)
    near = np.linalg.norm(pts - p, axis=1) < 1e-6
    assert res1[near].min() < 1e-9 and np.isclose(lam[near][np.argmin(res1[near])], 4.0)
    assert res0[near].min() > 0.05


def test_torque_error_is_zero_for_the_ideal_servo_and_bounds_xm430():
    ideal = dict(kp=20.0, encoder_counts=0, effort_noise=0.0, frictionloss=0.0)
    xm = dict(kp=40.0, encoder_counts=4096, effort_noise=0.02, frictionloss=0.05)
    assert M.torque_error(ideal) == 0.0 and M.torque_error(ideal, effort=True) == 0.0
    assert np.isclose(M.torque_error(xm), 40.0 * np.pi / 4096 + 0.05)
    assert np.isclose(M.torque_error(xm, effort=True), 0.07)


def test_exact_free_filter_uses_margin_and_odometry():
    import evaluate as E

    square = [np.array([[0.0, 0.0], [0.1, 0.0], [0.1, 0.1], [0.0, 0.1]])]
    pts = np.array([[0.05, 0.05], [0.005, 0.05], [0.2, 0.05]])
    # deep inside: rejected; 5 mm inside with a 1 cm margin: kept; outside: kept
    assert list(E.outside_swept(pts, square, 0.01)) == [False, True, True]
    # a frame whose root moved 0.1 m along x: its point (0, 0.05) is at (0.1, 0.05) at the start
    rel = E.sweep_poses(np.array([[0.0, 0.0, 0.0], [-0.1, 0.0, 0.0]]), True)
    assert np.allclose(E.to_start(np.array([[0.0, 0.05]]), rel[1]), [[0.1, 0.05]])


def test_momentum_observer_is_small_in_free_motion_and_static_at_rest(short_case):
    """D2: in a no-wall sweep the observer residual stays well below the static estimate, which
    counts the torque that accelerates the arm; at rest against a wall the two agree."""
    case = dict(name="free", map=None, start=[0.0, 6.0, 0.0], split="dev")
    sens, _, runs = record.sweep_case(RunConfig(), case, 0)
    servo = dict(kp=P.kp, kv=P.kv, damping=P.joint_damping, max_torque=P.max_torque, latency=0,
                 dt=P.control_dt)
    s = {k: np.asarray(v) for k, v in sens.items()}
    i = s["run"] == runs[0]["run"]
    q = s["actual"][i]
    r = M.momentum_residual(P, q, s["odometry"][i], s["command"][i], servo, 20.0)
    static = M.servo_torque(s["command"][i], q, M.velocity(q, P.control_dt), servo)
    assert np.percentile(np.abs(r[:, :6]).max(1), 99) < 1.0
    assert np.percentile(np.abs(static[:, :6]).max(1), 99) > 2.0
    sens, truth, runs = short_case
    s = {k: np.asarray(v) for k, v in sens.items()}
    i = s["run"] == runs[0]["run"]
    q = s["actual"][i]
    vel = M.velocity(q, P.control_dt)
    r = M.momentum_residual(P, q, s["odometry"][i], s["command"][i], servo, 20.0)
    static = M.servo_torque(s["command"][i], q, vel, servo)
    rest = (np.abs(vel[:, :6]).max(1) < 0.01) & (np.abs(static[:, :6]).max(1) > 1.0)
    assert rest.sum() > 10
    assert np.median(np.abs(r[rest, :6] - static[rest, :6]).max(1)) < 0.05


def test_pair_fit_recovers_two_contacts_the_single_fit_cannot():
    joints = M.links(BODY, BENT, True)
    pts, tau = [], np.zeros(6)
    for k, s, f in ((1, 0.5, 4.0), (4, 0.7, 3.0)):
        x, y, h = joints[k]
        d = np.array([np.cos(h), np.sin(h)])
        n = np.array([-d[1], d[0]])
        p = np.array([x, y]) + s * P.link_length * d + P.link_width / 2 * n
        pts.append(p)
        tau += f * M.point_torques(joints, k, p[None], n[None])[0]
    _, _, res, _ = M.fit_contact(tau, joints, P.link_length, P.link_width)
    assert res.min() > 0.1  # no single compressive contact explains it
    cp, cl = M.fit_pair(tau, joints, P.link_length, P.link_width, 0.02, 0.1, 0.5)
    assert {1, 4} <= set(cl.tolist())
    for p in pts:
        assert np.linalg.norm(cp - p, axis=1).min() < 0.02


def test_pid_replica_matches_the_simulated_servo_at_a_wall():
    """The replica of the XM430 position-mode PID (``servo_act`` with ``ki``) gives the sim's
    servo torque once the arm rests against a wall, where the integral has wound up."""
    from darkmapper.config import ACTUATOR_PRESETS
    from darkmapper.sim.mujoco_arm import ArmParams, MuJoCoArm

    a = ACTUATOR_PRESETS["xm430_pid"]
    p = ArmParams(max_torque=a.max_torque, kp=a.kp, joint_damping=a.damping, ki=a.ki,
                  controller="pid", encoder_counts=a.encoder_counts)
    arm = MuJoCoArm(p, walls=[np.array([[-2.0, 0.5], [2.0, 0.5]])])
    arm.set_arm_targets([np.pi / 2] + [0.0] * 11)
    cmd, q, force = [], [], []
    for _ in range(600):
        cmd.append(arm.arm_targets())
        arm.step()
        q.append(arm.arm_angles())
        force.append(arm.data.actuator_force[3:15].copy())
    q = np.array(q)
    servo = dict(kp=p.kp, kv=0.0, ki=p.ki, max_torque=p.max_torque, dt=p.control_dt)
    act = M.servo_act(np.array(cmd), q, M.velocity(q, p.control_dt), servo)
    assert np.abs(act[-60:] - np.array(force)[-60:]).max() < 0.05
    naive = M.servo_act(np.array(cmd), q, M.velocity(q, p.control_dt), servo | {"ki": 0.0})
    assert np.abs(naive[-60:] - np.array(force)[-60:]).max() > 0.5  # P only misses the windup


def test_path_end_free_extent():
    """route.end_extent: closed at a dead end, open down a tube, open before a bend (where a
    0.4 m ray from the end meets the outer wall)."""
    import route
    from darkmapper import config
    from darkmapper.robots.ideal.sensor import free_region

    dead = free_region(config.load_walls(str(route.map_path("short_dead_end.txt"))))
    nodes = np.array([[1.0, 0.0], [1.3, 0.0], [1.6, 0.0], [1.9, 0.0], [2.2, 0.0]])
    assert route.end_extent(dead, np.array([2.5, 0.0]), np.array([1.0, 0.0]), nodes) < route.END_CLOSED
    assert route.end_extent(dead, np.array([0.7, 0.0]), np.array([-1.0, 0.0]), nodes) >= route.END_OPEN
    bend = free_region(config.load_walls(str(route.map_path("l_bend.txt"))))
    nodes = np.array([[-0.5, 0.0], [-0.2, 0.0], [0.1, 0.0], [0.4, 0.0]])
    end = np.array([0.85, 0.0])
    assert route.end_extent(bend, end, np.array([1.0, 0.0]), nodes) >= route.END_OPEN
    from shapely.geometry import LineString
    assert LineString([end, end + [0.4, 0.0]]).intersects(bend.boundary)  # the ray says closed


def test_toy_probe_cases():
    import toy_probe

    rows = {c.name: toy_probe.run_case(c) for c in toy_probe.cases()}
    assert all(r["static_covered"] and r["probed_covered"] for r in rows.values())
    assert rows["T1"]["probed_extent"] > 0.4  # link 0: no probe of the two joints places it
    assert rows["T2"]["static_extent"] < 0.05  # bent arm, link 1: static determines it
    assert rows["T3"]["probed_extent"] < rows["T3"]["static_extent"] / 2  # straight arm: bend it
    assert rows["T4"]["probed_extent"] < 0.03  # base moved sideways and re-touched


def test_pair_on_lines_keeps_a_corner_sliding_along_its_wall():
    import probe

    P = np.array([[0.0, 0.1], [0.3, -0.1], [0.15, 0.1]])
    N = np.array([[0.0, 1.0], [0.0, -1.0], [0.0, 1.0]])
    E = np.zeros((3, 3), bool)
    E[0, 1] = E[0, 2] = True
    Q = P + [[0.05, 0.0], [0.05, 0.0], [0.05, 0.2]]  # samples 0 and 1 slide along y = +-0.1
    kept = probe.pair_on_lines(P, N, E, Q, N, np.ones((3, 3), bool))
    assert kept[0, 1] and not kept[0, 2]


def test_mount_force_places_a_link0_contact_from_one_reading():
    """Joint 0's torque alone leaves a link-0 contact anywhere along the side; with the mount
    force (its sum of wall forces) one reading places it."""
    import mount_force as MF

    joints, p, tau = synthetic(0, 0.5)
    x, y, h = joints[0]
    n = np.array([-np.sin(h), np.cos(h)])
    y_ft = np.concatenate([tau, MF.ELL * 5.0 * -n])
    before, _, _ = MF.place(tau, joints, P, 0.0, 0.02, 0.1, 0.5)
    after, _, kind = MF.place(y_ft, joints, P, MF.ELL, 0.02, 0.1, 0.5)
    assert np.linalg.norm(before[:, None] - before[None], axis=2).max() > 0.05
    assert kind == "single" and np.linalg.norm(after - p, axis=1).max() < 0.02
