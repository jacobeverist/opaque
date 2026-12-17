"""Contact detection and localization for one swept arm from its own sensors, as studied in
``doc/analysis/arm/contact_localization/CONTACT_METHODS.md`` (``tools/analysis/contact_methods``
uses these functions). The mapper does not read them; ``darkmapper.viz.rerun_log`` shows them.

- D1, residual-threshold detection (Haddadin, De Luca & Albu-Schaeffer, "Robot Collisions: A
  Survey on Detection, Isolation, and Identification", IEEE T-RO 33(6), 2017, Sec. III): a target
  end whose largest external joint torque exceeds a threshold.
- M1, residual-index link isolation (Haddadin et al. 2017, eq. 58): ``residual_link``.
- M2, torque-consistent contact-point search (Popov, Klimchik & Pashkevich, "Real-Time
  Estimation of Multiple Potential Contact Locations and Forces", IEEE RA-L 6(4), 2021, eq. 4):
  ``fit_contact`` and ``candidates``; M2p, two contacts: ``fit_pair``.
- M4, free-space consistency (Everist 2015 dissertation, Sec. 2.2): ``outside_free`` and
  ``outside_swept`` drop candidates inside the swept free space.
- With a force sensor at the arm's mount: ``place`` (Buondonno & De Luca 2016; Iskandar et
  al. 2021).
- Probes that narrow a wide answer: ``darkmapper.robots.arm.probes``.

Frames: points are in the root frame of ``darkmapper.robots.arm.body`` (base centre, x toward
the back, so the front arm starts at (-r, 0) heading pi). Joint i of an arm turns links i..n-1
about +z, so a force f at point p on link k loads joints 0..k with torque cross(p - o_i, f).
The external torque is minus the servo's effort at rest (``end_contacts``).
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from types import SimpleNamespace
from typing import Any

import numpy as np

from darkmapper.perception.local_maps import FREE
from darkmapper.robots.arm.body import ArmBody

# surface samples of a link rectangle: spacing along the sides and across the end cap (m)
SURFACE_STEP = 0.01
CORNER_STEP_DEG = 10.0  # normals sampled across a corner


def arm_geometry(params) -> ArmBody:
    """An ArmBody whose angles are set per call through ``links``."""
    arm: Any = SimpleNamespace(params=params, arm_angles=lambda: np.zeros(2 * params.num_links))
    return ArmBody(arm)


def links(body: ArmBody, angles: np.ndarray, front: bool) -> list[tuple[float, float, float]]:
    """(x, y, heading) of each joint of one arm in the root frame, for 12 measured angles."""
    body.arm.arm_angles = lambda: angles
    return body._links(front)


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
        pts = [
            o + np.outer(along, d) + w * n,
            o + np.outer(along, d) - w * n,
            o + length * d + np.outer(across, n),
        ]
        nrm = [
            np.tile(n, (len(along), 1)),
            np.tile(-n, (len(along), 1)),
            np.tile(d, (len(across), 1)),
        ]
        for corner, (u, v) in (
            ((length, w), (d, n)),
            ((length, -w), (d, -n)),
            ((0.0, w), (-d, n)),
            ((0.0, -w), (-d, -n)),
        ):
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
        dirs = (
            [n]
            if mu == 0.0
            else [n, (n - mu * t) / np.hypot(1, mu), (n + mu * t) / np.hypot(1, mu)]
        )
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


def fit_pair(
    tau: np.ndarray,
    joints,
    length: float,
    width: float,
    keep: float,
    floor: float,
    min_force: float,
    min_gap: float = 0.03,
):
    """Two simultaneous compressive contacts (Popov et al. 2021: several contacts appear as
    several minima of the residual; Pang et al. 2021 on when the solution is unique): for
    every pair of surface samples at least ``min_gap`` apart, the two forces that best explain
    ``tau`` (a 2 x 2 least-squares solve) and the residual. Pairs with both forces at least
    ``min_force``, a residual within ``keep`` of the best pair's and under ``floor`` are kept.

    Returns (points (m, 2), links (m,)) of the kept pairs' samples; empty means unresolved."""
    P, L, res, valid = pair_residuals(tau, joints, length, width, min_force, min_gap)
    return pair_candidates(P, L, res, valid, keep, floor)


def columns(joints, length: float, width: float, ell: float = 0.0):
    """Surface samples (points, links) and, per sample, the reading per unit compressive force:
    the joint torques and, with ``ell`` > 0, ``ell`` times the force on the arm (-normal), the
    rows of a force sensor at the mount (``place``)."""
    pts, lks, cols = [], [], []
    for k, p, n in surface(joints, length, width):
        a = point_torques(joints, k, p, n)
        if ell:
            a = np.hstack([a, -ell * n])
        pts.append(p)
        lks.append(np.full(len(p), k))
        cols.append(a)
    return np.vstack(pts), np.concatenate(lks), np.vstack(cols)


def pair_residuals(tau, joints, length, width, min_force, min_gap=0.03, ell: float = 0.0):
    """``fit_pair``'s search: (points, links, residual (m, m), valid (m, m)) over every pair of
    surface samples; valid pairs are at least ``min_gap`` apart with both forces at least
    ``min_force``. Samples keep their order for a given arm, so residuals of several
    configurations can be combined per pair (``probe.py``). With ``ell``, ``tau`` carries the
    mount force rows (``columns``)."""
    P, L, A = columns(joints, length, width, ell)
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


def place(y, joints, length: float, width: float, ell: float, keep, floor, min_force):
    """Contacts from the joint torques and a force sensor at the arm's mount (Buondonno & De
    Luca, "Combining real and virtual sensors for measuring interaction forces and moments
    acting on a robot", IROS 2016; Iskandar et al., "Collision detection, identification, and
    localization on the DLR SARA robot with sensing redundancy", ICRA 2021): ``y`` is the
    torques followed by ``ell`` times the wall force on the arm (root frame). In the plane the
    sensor adds two equations, so a single contact on link 0 and two contacts on two links are
    placed from one reading. Returns (points, links, kind): the single fit's candidates, else
    the pair fit's (kind "pair"), else none."""
    P, L, A = columns(joints, length, width, ell)
    aa = (A * A).sum(1)
    lam = np.where(aa > 1e-6, np.maximum(0.0, (A @ y) / np.where(aa > 1e-6, aa, 1.0)), 0.0)
    r = np.linalg.norm(y[None] - lam[:, None] * A, axis=1)
    ok = (r <= r.min() + keep) & (r <= floor) & (lam >= min_force)
    if ok.any():
        return P[ok], L[ok], "single"
    P, L, res, valid = pair_residuals(y, joints, length, width, min_force, ell=ell)
    cp, cl = pair_candidates(P, L, res, valid, keep, floor)
    return cp, cl, "pair" if len(cp) else "none"


def candidates(points, links_, res, lam, keep: float, floor: float, min_force: float):
    """Candidate set of a fit: samples whose residual is within ``keep`` (N m) of the best and
    under ``floor``, with a force of at least ``min_force`` N. Empty means unresolved."""
    best = res.min()
    ok = (res <= best + keep) & (res <= floor) & (lam >= min_force)
    return points[ok], links_[ok]


def outside_swept(points: np.ndarray, quads: Any, margin: float) -> np.ndarray:
    """M4 on exact footprints: True for points not ``margin`` or more inside any earlier
    footprint rectangle (base and links, in the sweep's first root frame)."""
    index = SweptIndex(margin)
    index.add(np.asarray(quads, float).reshape(-1, 4, 2))
    return index.outside(points)


class SweptIndex:
    """``outside_swept`` over footprints added as a sweep samples them: each quad is filed
    under the grid cells its axis-aligned box covers, shrunk by the margin (a point ``margin``
    inside a rectangle is ``margin`` inside that box), so a point is tested against the quads
    of its cell only."""

    def __init__(self, margin: float, cell: float = 0.05):
        self.margin = margin
        self.cell = cell
        self._quads: list[np.ndarray] = []
        self._joined: np.ndarray | None = None
        self._count = 0
        self._cells: dict[tuple[int, int], list[int]] = {}

    def add(self, quads: np.ndarray) -> None:
        lo = np.floor((quads.min(1) + self.margin) / self.cell).astype(int)
        hi = np.floor((quads.max(1) - self.margin) / self.cell).astype(int)
        for k, ((x0, y0), (x1, y1)) in enumerate(zip(lo, hi, strict=True), start=self._count):
            for i in range(x0, x1 + 1):
                for j in range(y0, y1 + 1):
                    self._cells.setdefault((i, j), []).append(k)
        self._quads.append(quads)
        self._count += len(quads)
        self._joined = None

    def outside(self, points: np.ndarray) -> np.ndarray:
        pts = np.asarray(points, float).reshape(-1, 2)
        if not len(pts) or not self._count:
            return np.ones(len(pts), bool)
        if self._joined is None:
            self._joined = np.concatenate(self._quads)
        pi: list[int] = []
        qi: list[int] = []
        for n, key in enumerate(map(tuple, np.floor(pts / self.cell).astype(int).tolist())):
            ids = self._cells.get(key, ())
            pi.extend([n] * len(ids))
            qi.extend(ids)
        inside = np.zeros(len(pts), bool)
        if pi:
            p, q = np.array(pi), self._joined[qi]
            edge = np.roll(q, -1, axis=1) - q  # (m, 4, 2)
            normal = np.stack([-edge[..., 1], edge[..., 0]], -1)
            normal /= np.linalg.norm(edge, axis=-1)[..., None]
            sign = np.sign(((q.mean(1)[:, None] - q) * normal).sum(-1, keepdims=True))  # inward
            d = ((pts[p][:, None] - q) * normal * sign).sum(-1)  # (m, 4)
            inside[p[d.min(-1) >= self.margin]] = True
        return ~inside


def outside_free(points: np.ndarray, occ: np.ndarray, grid) -> np.ndarray:
    """M4: True for points not deep inside swept free space (their pixel and its 8 neighbours
    all free means the arm has been there)."""
    if len(points) == 0:
        return np.zeros(0, bool)
    keep = np.ones(len(points), bool)
    for i, (x, y) in enumerate(points):
        ix, iy = grid.real_to_grid(x, y)
        patch = occ[max(iy - 1, 0) : iy + 2, max(ix - 1, 0) : ix + 2]
        keep[i] = not (patch == FREE).all()
    return keep


@dataclass(frozen=True)
class ContactParams:
    """Thresholds of the methods, as frozen in the study (``tools/analysis/contact_methods/
    params.json``), except ``d1_torque``, which depends on the plant
    (``config.ActuatorConfig.contact_d1``), and ``ell``, the mount force rows' weight
    (``config.ArmConfig.mount_force_ell``)."""

    d1_torque: float = 0.4  # N m: D1 declares a contact above this
    m1_torque: float = 0.05  # N m: M1's loaded-joint threshold
    m2_keep: float = 0.02  # N m: candidates within this of the best residual
    m2_floor: float = 0.1  # N m: and under this, widened by the servo's torque error
    m2_floor_noise: float = 1.0  # times the norm of the per-joint torque error bound
    m2_force: float = 0.5  # N: smallest contact force of a candidate
    m4_margin: float = 0.01  # m: a point this far inside a footprint rectangle is free (M4)
    ell: float = 0.05  # m: weight of the mount force rows against the torques


def _no_points() -> np.ndarray:
    return np.zeros((0, 2))


@dataclass
class EndContacts:
    """The methods' answers at one target end of a sweep, points in the root frame."""

    face: bool  # the swept arm: True the front
    outcome: str  # how the target ended (``behaviors.Outcome`` value)
    joints: list[tuple[float, float, float]]  # (x, y, heading) of the swept arm's links
    torque: np.ndarray  # external torque on each joint of the swept arm (N m)
    detected: bool  # D1
    link: int | None = None  # M1: the outermost loaded link
    force: np.ndarray | None = None  # wall force on the arm at its mount, root frame (N)
    wall: np.ndarray = field(default_factory=_no_points)  # M1+: M1's link and the next, M4 kept
    single: np.ndarray = field(default_factory=_no_points)  # one-contact candidates, M4 kept
    pair: np.ndarray = field(default_factory=_no_points)  # two-contact candidates, M4 kept
    dropped: np.ndarray = field(default_factory=_no_points)  # candidates M4 removed
    with_force: bool = False  # the candidates came from the fit with the mount force


def floor(params: Any, cp: ContactParams) -> float:
    """M2's residual floor for the effort reading of ``params``' servo."""
    err = np.sqrt(params.num_links) * torque_error(asdict(params), effort=True)
    return cp.m2_floor + cp.m2_floor_noise * err


def end_contacts(
    ev: dict[str, Any],
    face: bool,
    params: Any,
    cp: ContactParams,
    free: Callable[[np.ndarray], np.ndarray],
) -> EndContacts:
    """D1, M1, M2 (M2p when M2 has no answer) and M4 for one target-end record
    (``Observation.events``) of the ``face`` arm's sweep. ``params``: the robot's ``ArmParams``;
    ``free(points)``: True for root-frame points outside the swept free space (M4, e.g.
    ``outside_free`` on a node's image or ``outside_swept`` on footprint quads). The arm is
    taken as at rest, so the external torque is minus the effort reading (no velocity in the
    record).

    With a mount force reading in the record (``mount_force``, base frame) and ``cp.ell``, a
    contact M1 puts on link 0, or one the torques leave without a single answer, is placed by
    ``place`` with the force rows (CONTACT_METHODS.md, "A force sensor at the arm mount": they
    place link-0 contacts and pairs and widen link-1 answers, which the torques place)."""
    n = params.num_links
    sl = slice(0, n) if face else slice(n, 2 * n)
    joints = links(arm_geometry(params), np.asarray(ev["angles"], float), face)
    tau = -np.asarray(ev["efforts"], float)[sl]
    out = EndContacts(face, ev["outcome"], joints, tau, bool(np.abs(tau).max() > cp.d1_torque))
    if ev.get("mount_force") is not None:
        # base frame to root frame (root yaw = base yaw + pi): both components change sign
        mf = np.asarray(ev["mount_force"], float)
        out.force = -(mf[0:2] if face else mf[2:4])
    if not out.detected:
        return out
    length, width = params.link_length, params.link_width
    out.link = residual_link(tau, cp.m1_torque)
    if out.link is not None:
        near = (out.link, out.link + 1)
        sp = np.vstack([p for k, p, _ in surface(joints, length, width) if k in near])
        out.wall = sp[free(sp)]
    top = floor(params, cp)
    pts, lks, res, lam = fit_contact(tau, joints, length, width)
    found, _ = candidates(pts, lks, res, lam, cp.m2_keep, top, cp.m2_force)
    kind = "single" if len(found) else "none"
    if out.force is not None and cp.ell and (out.link == 0 or kind == "none"):
        y = np.concatenate([tau, cp.ell * out.force])
        found, _, kind = place(y, joints, length, width, cp.ell, cp.m2_keep, top, cp.m2_force)
        out.with_force = True
    elif kind == "none":
        found, _ = fit_pair(tau, joints, length, width, cp.m2_keep, top, cp.m2_force)
        kind = "pair"
    keep = free(found)
    setattr(out, "pair" if kind == "pair" else "single", found[keep])
    out.dropped = found[~keep]
    return out


def contact_params(arm_cfg: Any) -> ContactParams:
    """The thresholds for a robot's ``ArmConfig``: D1 from its actuator preset, the mount force
    weight from the arm's settings."""
    return ContactParams(d1_torque=arm_cfg.actuator.contact_d1, ell=arm_cfg.mount_force_ell)
