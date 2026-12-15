"""Score the contact methods on a recording (``record.py``) for one split.

Inference reads only ``sensors.npz`` and the manifest's servo and geometry parameters; truth
(``truth.npz``) is read afterwards, to score. Per target end of the split's sweeps:

- detection: M0 (the sweep's own ``CONTACT`` end) and D1 (residual threshold at rest), against
  the label "a swept-arm link touches a wall in one of the target's last WINDOW frames";
- localization at the target's last frame, for every end some detector declares: M0 (tip-ahead
  quad), M1 (residual-index link), M2 (torque-consistent point search, servo-law torque) and M2e
  (the same with ``arm_efforts``), each also after M4 (free-space filter). Truth points are the
  native contact points of the latest frame in the window with a swept-arm contact, in the root
  frame of the true base pose (body-relative error).

Writes ``events.csv`` (one row per declared end and method), ``detection.csv`` (one row per
target end) and ``summary.md`` to ``--out``.

    .venv/bin/python tools/analysis/contact_methods/evaluate.py RUN_DIR --split dev
        --params params.json --out OUT
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from shapely.geometry import Point, Polygon

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import methods as M  # noqa: E402
from contact_localization import inverse  # noqa: E402

from darkmapper.perception.local_maps import FREE, Grid, LocalMaps, obstacle_quad  # noqa: E402
from darkmapper.sim.mujoco_arm import ArmParams  # noqa: E402

WINDOW = 5  # frames before a target's end that label it (as the study and tools/contact_pr.py)
SAMPLE_EVERY = 4  # footprint sampling of the sweep (behaviors.SAMPLE_EVERY at 60 Hz)
COVER = 0.02  # m: a candidate within this of a truth point covers it
FALSE = 0.05  # m: a candidate farther than this from every truth point is false


def d1_threshold(sens: dict, man: dict, prm: dict) -> float:
    """D1 calibration: the smallest multiple of 0.1 N m above the largest static torque at any
    target end of the dev no-wall runs (contact-free by construction; reads no truth)."""
    sv = man["servo"]
    n = man["params"]["num_links"]
    top = 0.0
    for r in man["runs"]:
        if r["split"] != "dev" or not r.get("no_walls"):
            continue
        sl = slice(0, n) if r["face"] else slice(n, 2 * n)
        idx = np.flatnonzero(sens["run"] == r["run"])
        q = sens["actual"][idx]
        vel = M.velocity(q, sv["dt"])
        tau = M.servo_torque(M.delayed(sens["command"][idx], sv["latency"]), q, vel, sv)
        for f in sens["end_frame"][sens["end_run"] == r["run"]]:
            w = slice(f - WINDOW, f)
            if np.abs(vel[w][:, sl]).max() < prm["d1_speed"]:
                top = max(top, float(np.abs(tau[w][:, sl]).min(0).max()))
    return float(np.floor(top * 10 + 1) / 10)


def m2_limits(prm: dict, servo: dict, n: int, effort: bool) -> tuple[float, float]:
    """M2's residual band and floor: the values frozen on the ideal plant plus, scaled by the
    params' ``m2_keep_noise`` and ``m2_floor_noise`` (0 when absent), the norm over the arm's
    ``n`` joints of the per-joint torque error bound (``methods.torque_error``)."""
    e = np.sqrt(n) * M.torque_error(servo, effort)
    return (prm["m2_keep"] + prm.get("m2_keep_noise", 0.0) * e,
            prm["m2_floor"] + prm.get("m2_floor_noise", 0.0) * e)


def infer(sens: dict, man: dict, prm: dict, split: str) -> list[dict]:
    """Detections and candidates per target end, from sensor data only."""
    p = ArmParams(**man["params"])
    sv = man["servo"]
    n = p.num_links
    body = M.arm_geometry(p)
    out = []
    for r in man["runs"]:
        if r["split"] != split:
            continue
        run, face = r["run"], r["face"]
        sl = slice(0, n) if face else slice(n, 2 * n)
        idx = np.flatnonzero(sens["run"] == run)
        q = sens["actual"][idx]
        vel = M.velocity(q, sv["dt"])
        tau = M.servo_torque(M.delayed(sens["command"][idx], sv["latency"]), q, vel, sv)
        tau_e = M.servo_torque(None, q, vel, sv, effort=sens["effort"][idx])
        grid = Grid(prm["pixel"], body.map_size)
        maps = LocalMaps(grid, body.seg_length, body.seg_width, face)
        ends = np.flatnonzero(sens["end_run"] == run)
        start = 0
        for e in ends:
            last = int(sens["end_frame"][e]) - 1  # row of the target's last frame in this run
            for f in range(start, last + 1):
                if (f + 1) % SAMPLE_EVERY == 0:
                    body.arm.arm_angles = lambda f=f: q[f]
                    maps.add_footprint(body.footprint([0.0, 0.0, 0.0]),
                                       body.footprint([0.0, 0.0, 0.0], face))
            start = last + 1
            w = slice(max(last - WINDOW + 1, 0), last + 1)
            T, Te = tau[last][sl], tau_e[last][sl]
            rest = np.abs(vel[w][:, sl]).max() < prm["d1_speed"]
            row = dict(run=run, target=int(sens["end_target"][e]), frame=int(idx[last]),
                       outcome=str(sens["end_outcome"][e]),
                       m0_detect=str(sens["end_outcome"][e]) == "contact",
                       d1_detect=bool(rest and np.abs(tau[w][:, sl]).min(0).max() > prm["d1_torque"]))
            if row["m0_detect"] or row["d1_detect"]:
                joints = M.links(body, q[last], face)
                maps.build()
                occ = maps.occ
                tip = body.tip(face)
                row["m0_quad"] = obstacle_quad(tip[1], tip[2], tip[0], body.seg_length,
                                               body.seg_width)
                row["m1_link"] = M.residual_link(T, prm["m1_torque"])
                fits = [("m2", T, 0.0, False), ("m2e", Te, 0.0, True)]
                if prm.get("mu"):
                    fits.append(("m2f", T, prm["mu"], False))
                for key, torque, mu, eff in fits:
                    pts, lks, res, lam = M.fit_contact(torque, joints, p.link_length, p.link_width, mu)
                    keep, floor = m2_limits(prm, sv, n, eff)
                    cp, cl = M.candidates(pts, lks, res, lam, keep, floor, prm["m2_force"])
                    row[key] = (cp, cl)
                    row[key + "_m4"] = (cp[outside_free(cp, occ, grid)], cl[outside_free(cp, occ, grid)])
                quad_pts = quad_samples(row["m0_quad"])
                row["m0_m4"] = quad_pts[outside_free(quad_pts, occ, grid)]
            out.append(row)
    return out


def quad_samples(quad, step: float = 0.01) -> np.ndarray:
    poly = Polygon(quad)
    x0, y0, x1, y1 = poly.bounds
    xs, ys = np.meshgrid(np.arange(x0, x1 + 1e-9, step), np.arange(y0, y1 + 1e-9, step))
    pts = np.column_stack([xs.ravel(), ys.ravel()])
    return pts[[poly.covers(Point(*q)) for q in pts]]


def outside_free(points: np.ndarray, occ: np.ndarray, grid) -> np.ndarray:
    """M4: True for points not deep inside swept free space (their pixel and its 8 neighbours
    all free means the arm has been there)."""
    if len(points) == 0:
        return np.zeros(0, bool)
    keep = np.ones(len(points), bool)
    for i, (x, y) in enumerate(points):
        ix, iy = grid.real_to_grid(x, y)
        patch = occ[max(iy - 1, 0): iy + 2, max(ix - 1, 0): ix + 2]
        keep[i] = not (patch == FREE).all()
    return keep


def label(rows: list[dict], sens: dict, truth: dict, man: dict) -> None:
    """Add truth to each row: touching label, truth links and points (root frame)."""
    n = man["params"]["num_links"]
    faces = {r["run"]: r["face"] for r in man["runs"]}
    pi = truth["point_index"]
    for row in rows:
        lo = n * (0 if faces[row["run"]] else 1)
        swept = truth["link_contact"][:, lo: lo + n]
        frames = range(row["frame"] - WINDOW + 1, row["frame"] + 1)
        hit = [f for f in frames if sens["run"][f] == row["run"] and swept[f].any()]
        row["touching"] = bool(hit)
        if not hit:
            row["truth_links"], row["truth_xy"] = set(), np.zeros((0, 2))
            continue
        f = hit[-1]
        m = (pi == f) & (truth["point_link"] >= lo) & (truth["point_link"] < lo + n)
        base = truth["base"][f]
        row["truth_links"] = set(int(k) - lo for k in truth["point_link"][m])
        row["truth_xy"] = inverse(truth["point_xy"][m], [base[0], base[1], base[2] + np.pi])


def score_points(cp: np.ndarray, txy: np.ndarray) -> dict:
    if len(cp) == 0:
        return dict(resolved=False)
    d = np.linalg.norm(cp[:, None, :] - txy[None], axis=2).min(1)
    extent = float(np.linalg.norm(cp[:, None, :] - cp[None], axis=2).max())  # widest pair
    return dict(resolved=True, covered=bool(d.min() <= COVER), gap=float(d.min()),
                extent=extent, size=len(cp), false_frac=float((d > FALSE).mean()))


def table(rows: list[dict]) -> pd.DataFrame:
    recs = []
    for row in rows:
        if not ("m0_quad" in row and row["touching"]):
            continue
        txy = row["truth_xy"]
        cls = "distal" if (max(row["truth_links"]) == 5) else "intermediate"
        base = dict(run=row["run"], target=row["target"], outcome=row["outcome"], cls=cls,
                    truth_links=sorted(row["truth_links"]))
        quad = Polygon(row["m0_quad"])
        gap = min(quad.distance(Point(*x)) for x in txy)
        recs.append(base | dict(method="M0", resolved=True, covered=gap <= COVER, gap=gap,
                                extent=float(np.linalg.norm(np.subtract(row["m0_quad"][0], row["m0_quad"][2]))),
                                false_frac=float(np.nan), links=[5]))
        recs.append(base | dict(method="M0+M4", links=[5], **score_points(row["m0_m4"], txy)))
        link = row["m1_link"]
        recs.append(base | dict(method="M1", resolved=link is not None, links=[] if link is None else [link],
                                bound_ok=link is not None and link <= max(row["truth_links"])))
        for key, name in (("m2", "M2"), ("m2_m4", "M2+M4"), ("m2e", "M2e"), ("m2e_m4", "M2e+M4"),
                          ("m2f", "M2f"), ("m2f_m4", "M2f+M4")):
            if key not in row:
                continue
            cp, cl = row[key]
            recs.append(base | dict(method=name, links=sorted(set(int(k) for k in cl)),
                                    **score_points(cp, txy)))
    df = pd.DataFrame(recs)
    df["link_exact"] = [len(lk) == 1 and lk[0] in set(t) for lk, t in zip(df.links, df.truth_links)]
    df["link_contains"] = [bool(set(t) & set(lk)) for lk, t in zip(df.links, df.truth_links)]
    return df


def summary(rows: list[dict], df: pd.DataFrame) -> str:
    det = pd.DataFrame([{k: r[k] for k in ("outcome", "touching", "m0_detect", "d1_detect")}
                        for r in rows])
    lines = ["## Detection (target ends)", "",
             "| detector | touching ends | detected | recall | non-touching ends | false alarms |",
             "|---|---:|---:|---:|---:|---:|"]
    for d in ("m0_detect", "d1_detect"):
        t, f = det[det.touching], det[~det.touching]
        lines.append(f"| {d[:2].upper()} | {len(t)} | {t[d].sum()} | {t[d].mean():.3f} | {len(f)} | {f[d].sum()} |")
    t = det[det.touching]
    lines += ["", "Recall by end outcome:", ""]
    for o, g in t.groupby("outcome"):
        lines.append(f"- {o}: {len(g)} touching ends, M0 {g.m0_detect.sum()}, D1 {g.d1_detect.sum()}")
    lines += ["", "## Localization (declared and touching ends)", "",
              "| method | class | events | resolved | covered of resolved | median gap (m) | median extent (m) | median false fraction | exact link | link set contains truth |",
              "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for (m, c), g in df.groupby(["method", "cls"], sort=False):
        res = g[g.resolved.astype(bool)]
        cov = res.covered.mean() if "covered" in res and len(res) else float("nan")
        lines.append(
            f"| {m} | {c} | {len(g)} | {len(res)} | {cov:.3f} | {res.gap.median():.3f} | "
            f"{res.extent.median():.3f} | {res.false_frac.median():.3f} | {g.link_exact.mean():.3f} | "
            f"{g.link_contains.mean():.3f} |" if len(res) else f"| {m} | {c} | {len(g)} | 0 | | | | | {g.link_exact.mean():.3f} | {g.link_contains.mean():.3f} |")
    m1 = df[df.method == "M1"]
    lines += ["", f"M1 link bound (predicted link at or before the most distal truth link): "
              f"{m1.bound_ok.mean():.3f} of {len(m1)}"]
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--split", required=True, help="a split of the manifest (dev, test or a scenario)")
    ap.add_argument("--params", type=Path, default=HERE / "params.json")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--calibrate-d1", action="store_true",
                    help="set d1_torque from this recording's dev no-wall runs (d1_threshold)")
    ap.add_argument("--mu", type=float, default=0.0, help="also score M2f, the friction-cone fit")
    args = ap.parse_args()
    man = json.loads((args.run_dir / "manifest.json").read_text())
    prm = json.loads(args.params.read_text())
    sens = dict(np.load(args.run_dir / "sensors.npz"))
    if args.calibrate_d1:
        prm["d1_torque"] = d1_threshold(sens, man, prm)
    if args.mu:
        prm["mu"] = args.mu
    rows = infer(sens, man, prm, args.split)
    truth = dict(np.load(args.run_dir / "truth.npz"))  # evaluation only, after inference
    label(rows, sens, truth, man)
    df = table(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out / "events.csv", index=False)
    pd.DataFrame([{k: r[k] for k in ("run", "target", "outcome", "touching", "m0_detect", "d1_detect")}
                  for r in rows]).to_csv(args.out / "detection.csv", index=False)
    text = f"# {args.run_dir.name}, split {args.split}\n\nParameters: `{json.dumps(prm)}`\n\n" + summary(rows, df)
    (args.out / "summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
