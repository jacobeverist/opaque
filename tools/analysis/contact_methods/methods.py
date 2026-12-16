"""Contact detection and localization methods for one swept arm, from sensor data only.

Each function takes measured joint angles, commands or efforts of the swept arm (a recording's
``sensors.npz``, ``record.py``) and the arm's known geometry. None reads simulator truth.

Frames: points are in the root frame of ``darkmapper.robots.arm.body`` (base centre, x toward
the back, so the front arm starts at (-r, 0) heading pi). Joint i of an arm turns links i..n-1
about +z, so a force f at point p on link k loads joints 0..k with torque cross(p - o_i, f).

Torque: the cited methods assume a measured joint-torque residual. Here the external torque on
each joint is estimated from the position servo law (this project's adaptation):

    tau_ext = -(clip(kp * (command - angle) - kv * velocity, +-max_torque) - damping * velocity)

with the command delayed by the servo latency, or with the actuator force ``arm_efforts()`` in
place of the clipped servo term (the effort track). It holds at rest or in slow motion for P
servos with known gains and no gravity; it leaves out link inertia.
"""

from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np

from darkmapper.robots.arm.body import ArmBody

# surface samples of a link rectangle: spacing along the sides and across the end cap (m)
SURFACE_STEP = 0.01
CORNER_STEP_DEG = 10.0  # normals sampled across a corner


def arm_geometry(params) -> ArmBody:
    """An ArmBody whose angles are set per call through ``links``."""
    arm = SimpleNamespace(params=params, arm_angles=lambda: np.zeros(2 * params.num_links))
    return ArmBody(arm)


def links(body: ArmBody, angles: np.ndarray, front: bool) -> list[tuple[float, float, float]]:
    """(x, y, heading) of each joint of one arm in the root frame, for 12 measured angles."""
    body.arm.arm_angles = lambda: angles
    return body._links(front)


def servo_act(command, angles, velocity, servo) -> np.ndarray:
    """The servo's output torque from its own law, rows of frames by joints: kp on the angle
    error, kv on the speed and, when ``servo["ki"]`` is set (the "pid" controller, as the
    XM430's position mode), a replica of its integral term, summed at the control period with the
    integral clamped so ki times it stays within the torque limit. The simulated servo sums the
    integral at every physics step, so the replica is an approximation at control rate; it starts
    at zero at the first row."""
    err = command - angles
    act = servo["kp"] * err - servo["kv"] * velocity
    ki = servo.get("ki", 0.0)
    if ki:
        lim = servo["max_torque"] / ki
        integral = np.zeros(err.shape[1])
        for t in range(len(err)):
            integral = np.clip(integral + err[t] * servo["dt"], -lim, lim)
            act[t] += ki * integral
    return np.clip(act, -servo["max_torque"], servo["max_torque"])


def servo_torque(command, angles, velocity, servo, effort=None) -> np.ndarray:
    """External joint torque estimate (N m), rows of frames by joints; see the module doc."""
    if effort is None:
        act = servo_act(command, angles, velocity, servo)
    else:
        act = effort
    return -(act - servo["damping"] * velocity)


def torque_error(servo, effort: bool = False) -> float:
    """Bound on one joint's static error of the torque estimate (N m), from the servo's own
    parameters: half an encoder count times kp (the servo-law track reads quantized angles; the
    effort track does not) or one standard deviation of the effort noise, plus the joint's dry
    friction, which holds up to ``frictionloss`` of torque at rest. 0 for the ideal servo."""
    counts = servo.get("encoder_counts", 0)
    if effort:
        # noise, plus half a count of a quantized current reading
        quantum = servo.get("current_quantum", 0.0) * servo.get("torque_constant", 0.0)
        reading = servo.get("effort_noise", 0.0) + quantum / 2
    else:
        reading = servo["kp"] * np.pi / counts if counts else 0.0
    return float(reading + servo.get("frictionloss", 0.0))


def momentum_residual(params, angles, odometry, command, servo, k_obs: float,
                      effort=None) -> np.ndarray:
    """D2, generalized-momentum observer (Haddadin, De Luca & Albu-Schaeffer 2017, Sec. III-C,
    eqs. 29-31): r = K (p(t) - p(0) - integral(tau_act + tau_passive - bias + Mdot qdot + r)),
    with p = M(q) qdot, evaluated on the robot's own model without walls (``build_mjcf``) at the
    measured arm angles and the odometry base pose. Velocities are backward differences;
    ``Mdot qdot`` is (M_k - M_k-1) / dt qdot_k. ``tau_act`` is the servo law (or ``effort``);
    joint dry friction is not modelled. Returns r for the 12 arm joints, rows of frames, in the
    sign of ``servo_torque`` (the torque the wall applies)."""
    import mujoco

    from darkmapper.sim.mujoco_arm import build_mjcf

    model = mujoco.MjModel.from_xml_string(build_mjcf(params, [], (0.0, 0.0, 0.0)))
    data = mujoco.MjData(model)
    n = params.num_links
    names = ["base_x", "base_y", "base_yaw"] + [f"front_j{k}" for k in range(n)] + \
        [f"back_j{k}" for k in range(n)]
    qadr = np.array([model.joint(x).qposadr[0] for x in names])
    vadr = np.array([model.joint(x).dofadr[0] for x in names])
    arm = vadr[3:]
    dt = servo["dt"]
    pos = np.column_stack([odometry, angles])
    pos[:, 2] = np.unwrap(pos[:, 2])
    vel = velocity(pos, dt)
    if effort is None:
        act = servo_act(delayed(command, servo["latency"]), angles, vel[:, 3:], servo)
    else:
        act = effort
    r = np.zeros_like(angles)
    integral = np.zeros(len(arm))
    mfull = np.zeros((model.nv, model.nv))
    m_prev = None
    p0 = None
    for t in range(len(pos)):
        data.qpos[qadr] = pos[t]
        data.qvel[vadr] = vel[t]
        mujoco.mj_forward(model, data)
        mujoco.mj_fullM(model, data, mfull)
        p = (mfull @ data.qvel)[arm]
        mdot_v = np.zeros(len(arm)) if m_prev is None else ((mfull - m_prev) @ data.qvel)[arm] / dt
        m_prev = mfull.copy()
        if p0 is None:
            p0 = p
        integral += (act[t] + data.qfrc_passive[arm] - data.qfrc_bias[arm] + mdot_v + r[t - 1]
                     if t else act[t] + data.qfrc_passive[arm] - data.qfrc_bias[arm]) * dt
        r[t] = k_obs * (p - p0 - integral)
    return r


def velocity(angles: np.ndarray, dt: float) -> np.ndarray:
    """Joint velocity by backward differences, rows of frames (first row zero)."""
    v = np.zeros_like(angles)
    v[1:] = np.diff(angles, axis=0) / dt
    return v


def delayed(command: np.ndarray, latency: int) -> np.ndarray:
    """Commands as the actuators see them: ``latency`` control steps late."""
    if latency == 0:
        return command
    out = np.empty_like(command)
    out[latency:] = command[:-latency]
    out[:latency] = command[0]
    return out


def surface(joints: list[tuple[float, float, float]], length: float, width: float):
    """Samples of every link's surface: (link, points (m, 2), outward normals (m, 2)). The sides
    and the distal end cap; the proximal end is the previous link's joint. A wall touching a
    corner pushes along the wall's normal, anywhere between the two faces' normals, so each
    corner is sampled once per normal across that right angle."""
    out = []
    w = width / 2
    along = np.arange(0.0, length + 1e-9, SURFACE_STEP)
    across = np.arange(-w, w + 1e-9, SURFACE_STEP)
    turn = np.radians(np.arange(0.0, 90.0 + 1e-9, CORNER_STEP_DEG))
    for k, (x, y, h) in enumerate(joints):
        d = np.array([math.cos(h), math.sin(h)])
        n = np.array([-d[1], d[0]])
        o = np.array([x, y])
        pts = [o + np.outer(along, d) + w * n, o + np.outer(along, d) - w * n,
               o + length * d + np.outer(across, n)]
        nrm = [np.tile(n, (len(along), 1)), np.tile(-n, (len(along), 1)),
               np.tile(d, (len(across), 1))]
        for corner, (u, v) in (((length, w), (d, n)), ((length, -w), (d, -n)),
                               ((0.0, w), (-d, n)), ((0.0, -w), (-d, -n))):
            pts.append(np.tile(o + corner[0] * d + corner[1] * n, (len(turn), 1)))
            nrm.append(np.outer(np.cos(turn), u) + np.outer(np.sin(turn), v))
        out.append((k, np.vstack(pts), np.vstack(nrm)))
    return out


def point_torques(joints, k: int, points: np.ndarray, normals: np.ndarray) -> np.ndarray:
    """Joint torque per unit compressive force at each point (rows) of link k: the wall pushes
    the link along -normal; joints beyond k carry nothing."""
    origins = np.array([j[:2] for j in joints])
    f = -normals
    a = np.zeros((len(points), len(joints)))
    for i in range(k + 1):
        r = points - origins[i]
        a[:, i] = r[:, 0] * f[:, 1] - r[:, 1] * f[:, 0]
    return a


def residual_link(tau: np.ndarray, threshold: float) -> int | None:
    """M1, residual-index link isolation (Haddadin et al. 2017, eq. 58): the most distal joint
    whose external torque exceeds ``threshold``; the contacting link is this one or beyond.
    None when no joint does."""
    over = np.flatnonzero(np.abs(tau) > threshold)
    return int(over[-1]) if len(over) else None


def fit_contact(tau: np.ndarray, joints, length: float, width: float, mu: float = 0.0):
    """M2, torque-consistent contact-point search (Popov et al. 2021, eq. 4), compressive: for
    every surface sample p with normal n on link k, the force that best explains ``tau`` and the
    residual |tau - J(p)^T f|. Frictionless (``mu`` 0): f = -lam * n, lam >= 0. With friction,
    f lies in the cone |tangential| <= mu * normal (Pang et al. 2021, eqs. 1-2): the
    unconstrained two-component fit when it is inside the cone, else the better of the cone's
    two edges.

    Returns (points (m, 2), links (m,), residuals (m,), normal force (m,)) over all samples."""
    pts, lks, res, lams = [], [], [], []
    for k, p, n in surface(joints, length, width):
        t = np.column_stack([-n[:, 1], n[:, 0]])
        dirs = [n] if mu == 0.0 else [n, (n - mu * t) / np.hypot(1, mu), (n + mu * t) / np.hypot(1, mu)]
        best_r = np.full(len(p), np.inf)
        best_l = np.zeros(len(p))
        for d in dirs:
            r, lam = _line_fit(tau, joints, k, p, d)
            if d is not n:
                lam = lam / np.hypot(1, mu)  # normal component of the edge force
            better = r < best_r
            best_r[better], best_l[better] = r[better], lam[better]
        if mu > 0.0:
            a_n = point_torques(joints, k, p, n)
            a_t = point_torques(joints, k, p, -t)  # unit force along +t is -(-t)
            for i in range(len(p)):
                A = np.column_stack([a_n[i], a_t[i]])
                if np.linalg.matrix_rank(A, 1e-6) < 2:
                    continue
                c, *_ = np.linalg.lstsq(A, tau, rcond=None)
                if c[0] > 0 and abs(c[1]) <= mu * c[0]:
                    r = np.linalg.norm(tau - A @ c)
                    if r < best_r[i]:
                        best_r[i], best_l[i] = r, c[0]
        pts.append(p)
        lks.append(np.full(len(p), k))
        res.append(best_r)
        lams.append(best_l)
    return np.vstack(pts), np.concatenate(lks), np.concatenate(res), np.concatenate(lams)


def _line_fit(tau, joints, k, p, d):
    """Residual and magnitude of the best compressive force along -d at each point."""
    a = point_torques(joints, k, p, d)
    aa = (a * a).sum(1)
    # a point whose force line passes within 1 mm of every loaded joint explains nothing
    lam = np.where(aa > 1e-6, np.maximum(0.0, (a @ tau) / np.where(aa > 1e-6, aa, 1.0)), 0.0)
    return np.linalg.norm(tau[None, :] - lam[:, None] * a, axis=1), lam


def fit_pair(tau: np.ndarray, joints, length: float, width: float, keep: float, floor: float,
             min_force: float, min_gap: float = 0.03):
    """Two simultaneous compressive contacts (Popov et al. 2021: several contacts appear as
    several minima of the residual; Pang et al. 2021 on when the solution is unique): for
    every pair of surface samples at least ``min_gap`` apart, the two forces that best explain
    ``tau`` (a 2 x 2 least-squares solve) and the residual. Pairs with both forces at least
    ``min_force``, a residual within ``keep`` of the best pair's and under ``floor`` are kept.

    Returns (points (m, 2), links (m,)) of the kept pairs' samples; empty means unresolved."""
    P, L, res, valid = pair_residuals(tau, joints, length, width, min_force, min_gap)
    return pair_candidates(P, L, res, valid, keep, floor)


def pair_residuals(tau, joints, length, width, min_force, min_gap=0.03):
    """``fit_pair``'s search: (points, links, residual (m, m), valid (m, m)) over every pair of
    surface samples; valid pairs are at least ``min_gap`` apart with both forces at least
    ``min_force``. Samples keep their order for a given arm, so residuals of several
    configurations can be combined per pair (``probe.py``)."""
    pts, lks, cols = [], [], []
    for k, p, n in surface(joints, length, width):
        pts.append(p)
        lks.append(np.full(len(p), k))
        cols.append(point_torques(joints, k, p, n))
    P, L, A = np.vstack(pts), np.concatenate(lks), np.vstack(cols)
    G = A @ A.T
    b = A @ tau
    d = np.diag(G)
    det = d[:, None] * d[None, :] - G * G
    ok = det > 1e-9
    safe = np.where(ok, det, 1.0)
    li = (d[None, :] * b[:, None] - G * b[None, :]) / safe
    lj = (d[:, None] * b[None, :] - G * b[:, None]) / safe
    res2 = tau @ tau - (li * b[:, None] + lj * b[None, :])
    res = np.sqrt(np.maximum(res2, 0.0))
    far = np.linalg.norm(P[:, None] - P[None], axis=2) >= min_gap
    valid = ok & far & (li >= min_force) & (lj >= min_force) & np.triu(np.ones_like(ok), 1)
    return P, L, res, valid


def pair_candidates(P, L, res, valid, keep: float, floor: float):
    """Samples of the valid pairs whose residual is within ``keep`` of the best and under
    ``floor``; empty means unresolved."""
    if not valid.any():
        return np.zeros((0, 2)), np.zeros(0, int)
    best = res[valid].min()
    keep_ = valid & (res <= best + keep) & (res <= floor)
    i, j = np.nonzero(keep_)
    sel = np.unique(np.concatenate([i, j]))
    return P[sel], L[sel]


def candidates(points, links_, res, lam, keep: float, floor: float, min_force: float):
    """Candidate set of a fit: samples whose residual is within ``keep`` (N m) of the best and
    under ``floor``, with a force of at least ``min_force`` N. Empty means unresolved."""
    best = res.min()
    ok = (res <= best + keep) & (res <= floor) & (lam >= min_force)
    return points[ok], links_[ok]
