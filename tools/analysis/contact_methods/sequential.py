"""Two contacts by sequential arrival, on a record.py recording (no extra motion).

When two contacts arrive at different frames of a sweep target, the first one is placed while
it is alone and the second is solved with the first held (Manuelli & Tedrake, "Localizing
external contact using proprioceptive sensors: the contact particle filter", IROS 2016; Han &
Kim, multi-contact particle estimation (MCP-EP), 2023; Han & Kim, contact detection and
localization in time (CDM), 2025). Here, per target end that D1 detects at rest and whose
single-contact fit (M2 on the effort track) has no answer while the two-contact fit (M2p) has
one (dispatch's "pair" events):

1. the target's frames are scanned from the first loaded one (a joint above D1 on the effort
   track, smallest magnitude over WINDOW frames); the first contact's candidates are the single
   fit's at the first frame within ONSET_FRAMES of that onset that it explains (with two
   joints a single contact explains almost any torque, so a later frame may hold both);
2. an end pair is kept when one of its two samples is on a link of the first contact's
   candidates and lies on the wall line of one of them (within MATCH of the line, normals within
   MATCH_ANGLE: a contact slides along a flat wall as the arm moves) or within MATCH of its
   point (a wall corner).

The torque is the effort reading (M2e), so the script runs on the PID plant with its current
reading. M4 is not applied (the same before and after). Truth (evaluation only) scores the
end's candidates and checks the assumption: one contact at the first contact's frame.

    .venv/bin/python tools/analysis/contact_methods/sequential.py RUN_DIR [--split dev] --out OUT.md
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
STRIDE = 2  # frames between single fits during the history scan
ONSET_FRAMES = 12  # the first contact is placed within this many frames of the onset
MATCH, MATCH_ANGLE = P.MATCH, P.MATCH_ANGLE


def window_torque(tau: np.ndarray, f: int) -> np.ndarray:
    w = tau[max(f - E.WINDOW + 1, 0): f + 1]
    return np.abs(w).min(0) * np.sign(tau[f])


def first_contact(tau, q, odom, start, last, body, face, p, keep, floor, force, d1):
    """Candidates (points, normals, links) of the first contact in the root frame at ``last``,
    and its frame; None when no frame after the onset has a single answer."""
    loaded = [f for f in range(start, last + 1) if np.abs(window_torque(tau, f)).max() > d1]
    if not loaded:
        return None
    for f in range(loaded[0], min(loaded[0] + ONSET_FRAMES, last) + 1, STRIDE):
        t = window_torque(tau, f)
        joints = M.links(body, q[f], face)
        pts, lks, res, lam = M.fit_contact(t, joints, p.link_length, p.link_width)
        ok = (res <= res.min() + keep) & (res <= floor) & (lam >= force)
        if ok.any():
            R, tt = P.change(odom[f], odom[last])
            return pts[ok] @ R.T + tt, P.normals(joints, p)[ok] @ R.T, lks[ok], f
    return None


def rows_for(sens, truth, man, prm, split) -> list[dict]:
    p = ArmParams(**man["params"])
    sv = man["servo"]
    n = p.num_links
    body = M.arm_geometry(p)
    d1 = E.d1_threshold(sens, man, prm)
    keep, floor = E.m2_limits(prm, sv, n, True)
    force = prm["m2_force"]
    out = []
    for r in man["runs"]:
        if split and r["split"] != split:
            continue
        run, face = r["run"], r["face"]
        sl = slice(0, n) if face else slice(n, 2 * n)
        lo = 0 if face else n
        idx = np.flatnonzero(sens["run"] == run)
        q = sens["actual"][idx]
        odom = sens["odometry"][idx]
        vel = M.velocity(q, sv["dt"])
        tau = M.servo_torque(None, q, vel, sv, effort=sens["effort"][idx])[:, sl]
        start = 0
        for e in np.flatnonzero(sens["end_run"] == run):
            last = int(sens["end_frame"][e]) - 1
            s0, start = start, last + 1
            w = slice(max(last - E.WINDOW + 1, 0), last + 1)
            if np.abs(vel[w][:, sl]).max() >= prm["d1_speed"] or np.abs(tau[w]).min(0).max() <= d1:
                continue
            t_end = window_torque(tau, last)
            joints = M.links(body, q[last], face)
            pts, lks, res, lam = M.fit_contact(t_end, joints, p.link_length, p.link_width)
            if ((res <= res.min() + keep) & (res <= floor) & (lam >= force)).any():
                continue  # a single contact explains the end
            pair = M.pair_residuals(t_end, joints, p.link_length, p.link_width, force)
            E0 = P.pair_keep(pair, keep, floor, np.ones(len(pair[0]), bool))
            if not E0.any():
                continue
            row = dict(run=run, split=r["split"], frame=int(idx[last]), case=r["case"])
            E.label([row], sens, truth, man)
            if not row["touching"]:
                continue
            txy, tl = row["truth_xy"], np.asarray(row["truth_point_links"])
            P0 = pair[0]
            i, j = np.nonzero(E0)
            sel = np.unique(np.concatenate([i, j]))
            row |= {"base_" + k: v for k, v in P.score(P0[sel], lks[sel], txy, tl).items()}
            row["truth_links"] = len(set(tl.tolist()))
            fc = first_contact(tau, q, odom, s0, last, body, face, p, keep, floor, force, d1)
            row["first"] = fc is not None
            if fc is None:
                row |= {k: row["base_" + k] for k in ("covered", "covered_all", "false", "extent")}
                out.append(row)
                continue
            Q, NQ, LQ, f1 = fc
            f1g = int(idx[f1])
            row["first_truth_links"] = int(truth["link_contact"][f1g, lo: lo + n].sum())
            N = P.normals(joints, p)
            d = P0[:, None] - Q[None]
            point = np.linalg.norm(d, axis=2) < MATCH
            line = (np.abs(np.einsum("ijk,jk->ij", d, NQ)) < MATCH) & (N @ NQ.T > np.cos(MATCH_ANGLE))
            same_link = lks[:, None] == LQ[None]
            a = ((point | line) & same_link).any(1)
            E1 = E0 & (a[:, None] | a[None, :])
            if E1.any():
                i, j = np.nonzero(E1)
                sel = np.unique(np.concatenate([i, j]))
                row |= P.score(P0[sel], lks[sel], txy, tl)
            else:
                row |= dict(covered=False, covered_all=False, false=np.nan, extent=np.nan)
            row["first_frames_before_end"] = last - f1
            out.append(row)
    return out


def summary(df: pd.DataFrame) -> str:
    out = ["| split | pair events | first contact found | one truth contact at its frame | "
           "covered (all links) | false | extent median | extent 90th |",
           "|---|---:|---:|---:|---|---|---|---|"]
    for split, g in [*df.groupby("split"), ("all", df)]:
        h = g[g["first"]]
        out.append(
            f"| {split} | {len(g)} | {g['first'].mean():.3f} | "
            f"{(h.first_truth_links == 1).mean() if len(h) else float('nan'):.3f} | "
            f"{g.base_covered_all.mean():.3f} → {g.covered_all.mean():.3f} | "
            f"{g.base_false.mean():.3f} → {g.false.mean():.3f} | "
            f"{g.base_extent.median():.3f} → {g.extent.median():.3f} | "
            f"{g.base_extent.quantile(0.9):.3f} → {g.extent.quantile(0.9):.3f} |")
    return "\n".join(out) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--split")
    ap.add_argument("--params", type=Path, default=HERE / "params.json")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    man = json.loads((args.run_dir / "manifest.json").read_text())
    sens = dict(np.load(args.run_dir / "sensors.npz"))
    truth = dict(np.load(args.run_dir / "truth.npz"))
    prm = json.loads(args.params.read_text())
    df = pd.DataFrame(rows_for(sens, truth, man, prm, args.split))
    text = f"# Sequential arrival, {args.run_dir.name} ({man['robot']})\n\n" + summary(df)
    args.out.write_text(text)
    df.drop(columns=["truth_xy", "truth_point_links"], errors="ignore").to_csv(
        args.out.with_suffix(".csv"), index=False)
    print(text)


if __name__ == "__main__":
    main()
