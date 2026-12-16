"""Toy active-probing problem: a planar 2-joint arm on a base, a round post, joint torques only.

Each case touches one post and asks where on the arm the contact is, first from the contact
configuration alone ("static"), then from that configuration and a few probe configurations.

Model (quasi-static, frictionless):
- Joint servos are springs: the arm settles at the configuration nearest the command in the
  K-weighted norm that keeps every link at least the post radius from the post (SLSQP, stepped
  from a free start so the arm cannot jump through the post). The measured torque is
  ``K (q_cmd - q)`` plus Gaussian noise, as the contact-methods servo law reads it.
- A hypothesis is a post centre ``w``, fixed in the world: points at the post radius on either
  side of every link at the contact configuration. At each configuration a hypothesis is
  consistent when no link penetrates it, and, where a contact is measured, when it touches a
  link and a non-negative force along the contact normal explains the torque (residual within
  3 sigma per joint). Over configurations a hypothesis must be consistent at all of them.

Sources: Lee & Park, "An active sensing strategy for contact location without tactile sensors
using robot geometry and kinematics", Autonomous Robots 36, 2014 (geometric consistency of a
fixed contact over motions, case T4); Haddadin, De Luca & Albu-Schaeffer, "Robot collisions: a
survey on detection, isolation, and identification", IEEE T-RO 33(6), 2017, Sec. VI (a static
torque fixes the force's line of action only up to the loaded joints, cases T1-T3).

Cases (links 0.45 m, post radius 0.02 m):
- T1: contact on link 0. One loaded joint, two unknowns (place, force) per configuration; probes
  with either joint add a new force with each configuration.
- T2: contact on link 1 with the arm bent: two loaded joints determine it statically.
- T3: contact on link 1 with the arm straight: the two torques are proportional for every place
  on link 1 (singular); a probe that bends joint 1 while the contact holds determines it.
- T4: T1's contact, re-touched after the base moves 0.08 m sideways (odometry known): the post
  lies on the link line at both base poses, so it is at their intersection.

Run: .venv/bin/python tools/analysis/contact_methods/toy_probe.py
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import minimize

L = np.array([0.45, 0.45])
R = 0.02  # post radius
K = np.array([20.0, 20.0])  # servo stiffness, N m/rad
SIGMA = 0.005  # torque noise, N m
ON_TOL = 0.003  # hypothesis touches a link within this, m
SPACING = 0.005  # hypothesis spacing along a link, m
COVER = 0.01  # a kept hypothesis within this of the post covers it, m


def cross(u, v):
    return u[0] * v[1] - u[1] * v[0]


def chain(base, q):
    """Joint positions (one per link, then the tip) for base (x, y, yaw) and angles q."""
    pts, h = [np.array(base[:2], float)], base[2]
    for a, length in zip(q, L, strict=True):
        h += a
        pts.append(pts[-1] + length * np.array([math.cos(h), math.sin(h)]))
    return pts


def closest(w, pts):
    """(distance, link, point) of the arm's centreline nearest w."""
    best = (math.inf, -1, None)
    for i in range(len(pts) - 1):
        a, b = pts[i], pts[i + 1]
        t = np.clip((w - a) @ (b - a) / ((b - a) @ (b - a)), 0.0, 1.0)
        p = a + t * (b - a)
        d = float(np.linalg.norm(w - p))
        if d < best[0]:
            best = (d, i, p)
    return best


def column(w, link, p, pts):
    """Torque per unit force for a post at w pushing link ``link`` at p: -J^T n."""
    n = (p - w) / np.linalg.norm(p - w)
    return np.array([-cross(p - pts[j], n) if j <= link else 0.0 for j in range(len(L))])


def settle(base, q_start, q_cmd, post):
    """Quasi-static servo equilibrium against the post, stepped from q_start toward q_cmd."""
    q = np.array(q_start, float)
    q_cmd = np.asarray(q_cmd, float)
    steps = max(1, math.ceil(np.abs(q_cmd - q).max() / 0.01))
    start = q.copy()
    for k in range(1, steps + 1):
        target = start + k / steps * (q_cmd - start)
        res = minimize(
            lambda x, t=target: 0.5 * float(K @ (x - t) ** 2),
            q,
            method="SLSQP",
            constraints={"type": "ineq", "fun": lambda x: closest(post, chain(base, x))[0] - R},
            options={"ftol": 1e-12, "maxiter": 200},
        )
        q = res.x
    return q


@dataclass
class Config:
    base: tuple
    q: np.ndarray
    torque: np.ndarray

    @property
    def contact(self) -> bool:
        return bool(np.linalg.norm(self.torque) > 5 * SIGMA * math.sqrt(len(L)))


def measure(base, q_start, q_cmd, post, rng) -> Config:
    q = settle(base, q_start, q_cmd, post)
    return Config(base, q, K * (np.asarray(q_cmd) - q) + rng.normal(0, SIGMA, len(L)))


def hypotheses(cfg: Config) -> np.ndarray:
    pts = chain(cfg.base, cfg.q)
    out = []
    for i in range(len(L)):
        a, b = pts[i], pts[i + 1]
        u = (b - a) / L[i]
        nrm = np.array([-u[1], u[0]])
        for s in np.arange(SPACING / 2, L[i], SPACING):
            out += [a + s * u + R * nrm, a + s * u - R * nrm]
    return np.array(out)


def consistent(w, cfg: Config) -> bool:
    pts = chain(cfg.base, cfg.q)
    d, link, p = closest(w, pts)
    if d < R - ON_TOL:
        return False  # a link inside the post
    if not cfg.contact:
        return True
    if abs(d - R) > ON_TOL:
        return False
    a = column(w, link, p, pts)
    lam = max(0.0, float(a @ cfg.torque) / float(a @ a)) if a @ a > 0 else 0.0
    return bool(lam > 0 and np.linalg.norm(cfg.torque - lam * a) <= 3 * SIGMA * math.sqrt(len(L)))


def kept(hyps, configs):
    return np.array([w for w in hyps if all(consistent(w, c) for c in configs)]).reshape(-1, 2)


def extent(ws) -> float:
    if len(ws) < 2:
        return 0.0
    return float(np.max(np.linalg.norm(ws[:, None] - ws[None], axis=-1)))


@dataclass
class Case:
    name: str
    post: tuple
    q_start: tuple
    q_cmd: tuple
    # probes: (base, q_start, q_cmd); q_start None continues from the contact configuration
    probes: list = field(default_factory=list)


def cases() -> list[Case]:
    base = (0.0, 0.0, 0.0)
    side = (0.0, -0.08, 0.0)
    # T1/T4: post 0.30 m out at 0.3 rad, met by link 0 rotating counter-clockwise
    p1 = (0.30 * math.cos(0.3), 0.30 * math.sin(0.3))
    # T2: post met by link 1 bent at 0.6 rad, rotating joint 1 counter-clockwise
    j1 = np.array([0.45, 0.0])
    p2 = tuple(j1 + 0.25 * np.array([math.cos(0.9), math.sin(0.9)]))
    # T3: post met by the straight arm's link 1 rotating about the base
    p3 = (0.70 * math.cos(0.1), 0.70 * math.sin(0.1))
    return [
        Case(
            "T1",
            p1,
            (0.0, 0.0),
            (0.45, 0.0),
            [(base, None, (0.45, 0.3)), (base, None, (0.45, -0.3)), (base, None, (0.55, 0.0))],
        ),
        Case("T2", p2, (0.0, 0.6), (0.0, 1.0), [(base, None, (0.1, 1.0))]),
        Case("T3", p3, (0.0, 0.0), (0.12, 0.0), [(base, None, (0.12, 0.3))]),
        Case("T4", p1, (0.0, 0.0), (0.45, 0.0), [(side, (0.0, 0.0), (0.75, 0.0))]),
    ]


def run_case(case: Case, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    base = (0.0, 0.0, 0.0)
    post = np.array(case.post)
    c0 = measure(base, case.q_start, case.q_cmd, post, rng)
    configs = [c0]
    for b, qs, qc in case.probes:
        configs.append(measure(b, c0.q if qs is None else qs, qc, post, rng))
    hyps = hypotheses(c0)
    row = {"case": case.name, "link": closest(post, chain(base, c0.q))[1], "probes": len(case.probes)}
    row["contacts"] = "".join("1" if c.contact else "0" for c in configs)
    for tag, cs in (("static", configs[:1]), ("probed", configs)):
        ws = kept(hyps, cs)
        row[f"{tag}_kept"] = len(ws)
        row[f"{tag}_extent"] = extent(ws)
        row[f"{tag}_covered"] = bool(len(ws) and np.linalg.norm(ws - post, axis=1).min() <= COVER)
    return row


def main() -> None:
    print("| Case | Contact link | Probes | Contact per config | Static: kept, extent (m), covered | Probed: kept, extent (m), covered |")
    print("|---|---:|---:|---|---|---|")
    for case in cases():
        r = run_case(case)
        print(
            f"| {r['case']} | {r['link']} | {r['probes']} | {r['contacts']} | "
            f"{r['static_kept']}, {r['static_extent']:.3f}, {r['static_covered']} | "
            f"{r['probed_kept']}, {r['probed_extent']:.3f}, {r['probed_covered']} |"
        )


if __name__ == "__main__":
    main()
