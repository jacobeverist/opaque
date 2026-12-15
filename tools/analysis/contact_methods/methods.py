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


def servo_torque(command, angles, velocity, servo, effort=None) -> np.ndarray:
    """External joint torque estimate (N m), rows of frames by joints; see the module doc."""
    if effort is None:
        act = servo["kp"] * (command - angles) - servo["kv"] * velocity
        act = np.clip(act, -servo["max_torque"], servo["max_torque"])
    else:
        act = effort
    return -(act - servo["damping"] * velocity)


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


def fit_contact(tau: np.ndarray, joints, length: float, width: float):
    """M2, torque-consistent contact-point search (Popov et al. 2021, eq. 4), frictionless and
    compressive: for every surface sample p with normal n on link k, the force -lam * n with
    lam >= 0 that best explains ``tau``, and the residual |tau - lam * a(p)|.

    Returns (points (m, 2), links (m,), residuals (m,), lam (m,)) over all samples."""
    pts, lks, res, lams = [], [], [], []
    for k, p, n in surface(joints, length, width):
        a = point_torques(joints, k, p, n)
        aa = (a * a).sum(1)
        # a point whose force line passes within 1 mm of every loaded joint explains nothing
        lam = np.where(aa > 1e-6, np.maximum(0.0, (a @ tau) / np.where(aa > 1e-6, aa, 1.0)), 0.0)
        r = np.linalg.norm(tau[None, :] - lam[:, None] * a, axis=1)
        pts.append(p)
        lks.append(np.full(len(p), k))
        res.append(r)
        lams.append(lam)
    return np.vstack(pts), np.concatenate(lks), np.concatenate(res), np.concatenate(lams)


def candidates(points, links_, res, lam, keep: float, floor: float, min_force: float):
    """Candidate set of a fit: samples whose residual is within ``keep`` (N m) of the best and
    under ``floor``, with a force of at least ``min_force`` N. Empty means unresolved."""
    best = res.min()
    ok = (res <= best + keep) & (res <= floor) & (lam >= min_force)
    return points[ok], links_[ok]
