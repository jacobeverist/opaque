"""Contacts placed with a force sensor at the arm mount, on a record.py recording.

A force/torque sensor between the base and the arm adds the wall forces' sum to the joint
torques (Buondonno & De Luca, "Combining real and virtual sensors for measuring interaction
forces and moments acting on a robot", IROS 2016; Iskandar et al., "Collision detection,
identification, and localization on the DLR SARA robot with sensing redundancy", ICRA 2021). In
the plane the moment about the mount is joint 0's torque, so the sensor adds two equations, the
force's x and y. Without friction a contact has two unknowns (its position on the link surface
and its force), so a single contact on link 0 (one loaded joint) is placed from one reading,
and two contacts on the two-link arm (two joints plus two force components) are too.

Per target end that D1 detects at rest (effort track, smallest magnitude over WINDOW frames):
the single fit (M2, Popov et al. 2021, eq. 4) and, when it has no answer, the two-contact fit
(M2p), each on the joint torques alone (before) and on the torques with the mount force (after).
The force rows are scaled by ELL (m) to N m, so the frozen residual band and floor apply; the
reading is the recorded ``mount_force`` (minus link 0's ``cfrc_int``, base frame) averaged over
the window, plus Gaussian noise SIGMA_F per component (seeded). M4 is not applied (the same
before and after). Truth (evaluation only) scores the answers. The recording's dev split holds
only no-wall runs, so ELL is chosen per map (split) from ELLS, leave one map out: the value
with the most events covered (all contacts) on the other maps.

    .venv/bin/python tools/analysis/contact_methods/mount_force.py RUN_DIR --out OUT.md
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import evaluate as E
import methods as M
import probe as P
from darkmapper.sim.mujoco_arm import ArmParams

HERE = Path(__file__).resolve().parent
ELL = 0.1  # m: force rows times ELL are compared with torques (0.1 N of force ~ 0.01 N m)
ELLS = (0.01, 0.02, 0.03, 0.05, 0.1)  # main(): ELL per map, chosen on the other maps
SIGMA_F = 0.1  # N per component: sensor noise (a guess for a small 6-axis sensor)


def columns(joints, p, ell: float):
    """Surface samples (points, links) and, per sample, the reading per unit compressive force:
    the joint torques and, with ``ell`` > 0, ``ell`` times the force on the arm (-normal)."""
    pts, lks, cols = [], [], []
    for k, pp, nn in M.surface(joints, p.link_length, p.link_width):
        a = M.point_torques(joints, k, pp, nn)
        if ell:
            a = np.hstack([a, -ell * nn])
        pts.append(pp)
        lks.append(np.full(len(pp), k))
        cols.append(a)
    return np.vstack(pts), np.concatenate(lks), np.vstack(cols)


def single(y, A):
    """Best compressive single force per sample: (residual, magnitude)."""
    aa = (A * A).sum(1)
    lam = np.where(aa > 1e-6, np.maximum(0.0, (A @ y) / np.where(aa > 1e-6, aa, 1.0)), 0.0)
    return np.linalg.norm(y[None] - lam[:, None] * A, axis=1), lam


def pair(y, A, Pts, force, min_gap=0.03):
    """``methods.pair_residuals`` on the columns A: (residual (m, m), valid (m, m))."""
    G = A @ A.T
    b = A @ y
    d = np.diag(G)
    det = d[:, None] * d[None, :] - G * G
    ok = det > 1e-9
    safe = np.where(ok, det, 1.0)
    li = (d[None, :] * b[:, None] - G * b[None, :]) / safe
    lj = (d[:, None] * b[None, :] - G * b[:, None]) / safe
    res = np.sqrt(np.maximum(y @ y - (li * b[:, None] + lj * b[None, :]), 0.0))
    far = np.linalg.norm(Pts[:, None] - Pts[None], axis=2) >= min_gap
    valid = ok & far & (li >= force) & (lj >= force) & np.triu(np.ones_like(ok), 1)
    return res, valid


def place(y, joints, p, ell, keep, floor, force):
    """Candidates (points, links, kind): the single fit's, else the pair fit's, else none."""
    Pts, L, A = columns(joints, p, ell)
    r, lam = single(y, A)
    ok = (r <= r.min() + keep) & (r <= floor) & (lam >= force)
    if ok.any():
        return Pts[ok], L[ok], "single"
    res, valid = pair(y, A, Pts, force)
    cp, cl = M.pair_candidates(Pts, L, res, valid, keep, floor)
    return cp, cl, "pair" if len(cp) else "none"


def rows_for(sens, truth, man, prm, seed=0) -> list[dict]:
    p = ArmParams(**man["params"])
    sv = man["servo"]
    n = p.num_links
    body = M.arm_geometry(p)
    d1 = E.d1_threshold(sens, man, prm)
    keep, floor = E.m2_limits(prm, sv, n, True)
    force = prm["m2_force"]
    rng = np.random.default_rng(seed)
    out = []
    for r in man["runs"]:
        if r["no_walls"]:
            continue
        run, face = r["run"], r["face"]
        sl = slice(0, n) if face else slice(n, 2 * n)
        fs = slice(0, 2) if face else slice(2, 4)
        idx = np.flatnonzero(sens["run"] == run)
        q = sens["actual"][idx]
        vel = M.velocity(q, sv["dt"])
        tau = M.servo_torque(None, q, vel, sv, effort=sens["effort"][idx])[:, sl]
        mf = sens["mount_force"][idx][:, fs]
        for e in np.flatnonzero(sens["end_run"] == run):
            last = int(sens["end_frame"][e]) - 1
            w = slice(max(last - E.WINDOW + 1, 0), last + 1)
            if np.abs(vel[w][:, sl]).max() >= prm["d1_speed"] or np.abs(tau[w]).min(0).max() <= d1:
                continue
            t = np.abs(tau[w]).min(0) * np.sign(tau[last])
            # base frame to root frame (root yaw = base yaw + pi): both components change sign
            f = -mf[w].mean(0) + rng.normal(0.0, SIGMA_F, 2)
            joints = M.links(body, q[last], face)
            row = dict(run=run, split=r["split"], frame=int(idx[last]),
                       m1=M.residual_link(t, P.M1_TORQUE))
            E.label([row], sens, truth, man)
            if not row["touching"]:
                continue
            txy, tl = row.pop("truth_xy"), np.asarray(row.pop("truth_point_links"))
            row["links"] = len(set(tl.tolist()))
            row["truth_outer"] = int(tl.max())
            row.pop("truth_links")
            for tag, y, ell in (("base", t, 0.0), ("ft", np.concatenate([t, ELL * f]), ELL)):
                cp, cl, kind = place(y, joints, p, ell, keep, floor, force)
                row[tag + "_kind"] = kind
                row |= {f"{tag}_{k}": v for k, v in P.score(cp, cl, txy, tl).items()}
            out.append(row)
    return out


def summary(df: pd.DataFrame) -> str:
    out = ["| events | class | answered (before → after) | covered, all contacts | false | "
           "extent median | extent 90th |", "|---:|---|---|---|---|---|---|"]
    classes = [("one link, M1 = 0", (df.links == 1) & (df.m1 == 0)),
               ("one link, M1 ≥ 1", (df.links == 1) & (df.m1 >= 1)),
               ("two or more links", df.links >= 2), ("all", df.links >= 1)]
    for name, m in classes:
        g = df[m]
        if not len(g):
            continue
        out.append(
            f"| {len(g)} | {name} | {(g.base_kind != 'none').mean():.3f} → {(g.ft_kind != 'none').mean():.3f} | "
            f"{g.base_covered_all.mean():.3f} → {g.ft_covered_all.mean():.3f} | "
            f"{g.base_false.mean():.3f} → {g.ft_false.mean():.3f} | "
            f"{g.base_extent.median():.3f} → {g.ft_extent.median():.3f} | "
            f"{g.base_extent.quantile(0.9):.3f} → {g.ft_extent.quantile(0.9):.3f} |")
    return "\n".join(out) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--params", type=Path, default=HERE / "params.json")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    man = json.loads((args.run_dir / "manifest.json").read_text())
    sens = dict(np.load(args.run_dir / "sensors.npz"))
    truth = dict(np.load(args.run_dir / "truth.npz"))
    prm = json.loads(args.params.read_text())
    global ELL
    per = {}
    for ell in ELLS:
        ELL = ell
        per[ell] = pd.DataFrame(rows_for(sens, truth, man, prm))
    parts, chosen = [], {}
    for split in sorted(per[ELLS[0]].split.unique()):
        ell = max(ELLS, key=lambda e: per[e][per[e].split != split].ft_covered_all.mean())
        chosen[split] = ell
        parts.append(per[ell][per[ell].split == split].assign(ell=ell))
    df = pd.concat(parts)
    text = (f"# Mount force sensor, {args.run_dir.name} ({man['robot']}), SIGMA_F {SIGMA_F} N\n\n"
            f"ELL per held-out map: {chosen}\n\n" + summary(df))
    args.out.write_text(text)
    df.to_csv(args.out.with_suffix(".csv"), index=False)
    print(text)


if __name__ == "__main__":
    main()
