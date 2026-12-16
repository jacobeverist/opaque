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

from darkmapper.geometry.pose import Pose  # noqa: E402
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


def no_wall_runs(man: dict) -> list[dict]:
    """Dev runs without walls; recordings made before the manifest had ``no_walls`` name them
    ``dev_free_*``."""
    return [r for r in man["runs"] if r["split"] == "dev"
            and r.get("no_walls", r["case"].startswith("dev_free"))]


def d2_threshold(sens: dict, man: dict, prm: dict) -> float:
    """D2 calibration, the rule of ``d1_threshold`` without the rest condition: the smallest
    multiple of 0.1 N m above the largest window-held observer residual at any target end of
    the dev no-wall runs."""
    p = ArmParams(**man["params"])
    sv = man["servo"]
    n = p.num_links
    top = 0.0
    for r in no_wall_runs(man):
        sl = slice(0, n) if r["face"] else slice(n, 2 * n)
        idx = np.flatnonzero(sens["run"] == r["run"])
        obs = M.momentum_residual(p, sens["actual"][idx], sens["odometry"][idx],
                                  sens["command"][idx], sv, prm["d2_k"])
        for f in sens["end_frame"][sens["end_run"] == r["run"]]:
            top = max(top, float(np.abs(obs[f - WINDOW: f][:, sl]).min(0).max()))
    return float(np.floor(top * 10 + 1) / 10)


def infer(sens: dict, man: dict, prm: dict, split: str) -> list[dict]:
    """Detections and candidates per target end, from sensor data only."""
    p = ArmParams(**man["params"])
    sv = man["servo"]
    n = p.num_links
    body = M.arm_geometry(p)
    d2 = "d2_k" in prm
    if d2 and "d2_torque" not in prm:
        prm["d2_torque"] = d2_threshold(sens, man, prm)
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
        if d2:
            obs = M.momentum_residual(p, q, sens["odometry"][idx], sens["command"][idx], sv,
                                      prm["d2_k"])
        grid = Grid(prm["pixel"], body.map_size)
        maps = LocalMaps(grid, body.seg_length, body.seg_width, face)
        exact = "m4_margin" in prm  # M4 on footprint rectangles placed by odometry
        rel = sweep_poses(sens["odometry"][idx], exact)
        quads = []
        ends = np.flatnonzero(sens["end_run"] == run)
        start = 0
        for e in ends:
            last = int(sens["end_frame"][e]) - 1  # row of the target's last frame in this run
            for f in range(start, last + 1):
                if (f + 1) % SAMPLE_EVERY == 0:
                    body.arm.arm_angles = lambda f=f: q[f]
                    occ_fp = body.footprint(rel[f])
                    maps.add_footprint(occ_fp, body.footprint(rel[f], face))
                    if exact:
                        quads += [pc.quad for pc in occ_fp]
            start = last + 1
            w = slice(max(last - WINDOW + 1, 0), last + 1)
            T, Te = tau[last][sl], tau_e[last][sl]
            rest = np.abs(vel[w][:, sl]).max() < prm["d1_speed"]
            row = dict(run=run, target=int(sens["end_target"][e]), frame=int(idx[last]),
                       outcome=str(sens["end_outcome"][e]),
                       m0_detect=str(sens["end_outcome"][e]) == "contact",
                       d1_detect=bool(rest and np.abs(tau[w][:, sl]).min(0).max() > prm["d1_torque"]))
            if d2:
                row["d2_detect"] = bool(np.abs(obs[w][:, sl]).min(0).max() > prm["d2_torque"])
            if row["m0_detect"] or row["d1_detect"] or row.get("d2_detect"):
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
                if d2:
                    fits.append(("m2o", obs[last][sl], 0.0, False))
                for key, torque, mu, eff in fits:
                    pts, lks, res, lam = M.fit_contact(torque, joints, p.link_length, p.link_width, mu)
                    keep, floor = m2_limits(prm, sv, n, eff)
                    cp, cl = M.candidates(pts, lks, res, lam, keep, floor, prm["m2_force"])
                    row[key] = (cp, cl)
                    keep_ = m4_keep(cp, rel[last], quads, occ, grid, prm)
                    row[key + "_m4"] = (cp[keep_], cl[keep_])
                if d2:  # M2p: two contacts where the single-contact observer fit has no answer
                    keep, floor = m2_limits(prm, sv, n, False)
                    cp, cl = row["m2o"]
                    if len(cp) == 0:
                        cp, cl = M.fit_pair(obs[last][sl], joints, p.link_length, p.link_width,
                                            keep, floor, prm["m2_force"])
                    row["m2p"] = (cp, cl)
                    keep_ = m4_keep(cp, rel[last], quads, occ, grid, prm)
                    row["m2p_m4"] = (cp[keep_], cl[keep_])
                quad_pts = quad_samples(row["m0_quad"])
                row["m0_m4"] = quad_pts[m4_keep(quad_pts, rel[last], quads, occ, grid, prm)]
            out.append(row)
    return out


def sweep_poses(odometry: np.ndarray, use: bool) -> list[list[float]]:
    """Root pose of each frame of a sweep in the root frame of its first frame: from the
    odometry with ``use`` (exact M4), else the first pose throughout (M4 as frozen in Stage 2,
    which assumes the base does not move during a sweep)."""
    if not use:
        return [[0.0, 0.0, 0.0]] * len(odometry)
    roots = [[x, y, yaw + np.pi] for x, y, yaw in odometry]
    start = Pose(roots[0])
    return [list(start.global_pose_to_local(r)) for r in roots]


def to_start(points: np.ndarray, rel: list[float]) -> np.ndarray:
    """Points of a frame's root frame in the sweep's first root frame."""
    if len(points) == 0 or not any(rel):
        return points
    return np.asarray(Pose(rel).local_points_to_global(np.asarray(points)), float).reshape(-1, 2)


def m4_keep(points, rel, quads, occ, grid, prm) -> np.ndarray:
    """M4 for points of the current frame: the pixel test (``outside_free``, Stage 2) without
    ``m4_margin``, else ``outside_swept`` on the footprint rectangles."""
    if "m4_margin" not in prm:
        return outside_free(points, occ, grid)
    return outside_swept(to_start(points, rel), quads, prm["m4_margin"])


def outside_swept(points: np.ndarray, quads: list, margin: float) -> np.ndarray:
    """M4 on exact footprints: True for points not ``margin`` or more inside any earlier
    footprint rectangle (base and links, in the sweep's first root frame)."""
    if len(points) == 0 or not quads:
        return np.ones(len(points), bool)
    q = np.asarray(quads, float)  # (k, 4, 2), corners in order
    centre = q.mean(1)
    near = np.linalg.norm(centre - points.mean(0), axis=1) < 0.3 + np.ptp(points, 0).max()
    q = q[near]
    if len(q) == 0:
        return np.ones(len(points), bool)
    edge = np.roll(q, -1, axis=1) - q  # (k, 4, 2)
    normal = np.stack([-edge[..., 1], edge[..., 0]], -1) / np.linalg.norm(edge, axis=-1)[..., None]
    sign = np.sign(((q.mean(1)[:, None] - q) * normal).sum(-1, keepdims=True))  # point inward
    normal = normal * sign
    d = ((points[:, None, None, :] - q[None]) * normal[None]).sum(-1)  # (p, k, 4)
    inside = (d.min(-1) >= margin).any(1)
    return ~inside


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
        row["truth_point_links"] = truth["point_link"][m] - lo
        row["truth_xy"] = inverse(truth["point_xy"][m], [base[0], base[1], base[2] + np.pi])


def score_points(cp: np.ndarray, txy: np.ndarray) -> dict:
    if len(cp) == 0:
        return dict(resolved=False)
    d = np.linalg.norm(cp[:, None, :] - txy[None], axis=2).min(1)
    extent = float(np.linalg.norm(cp[:, None, :] - cp[None], axis=2).max())  # widest pair
    return dict(resolved=True, covered=bool(d.min() <= COVER), gap=float(d.min()),
                extent=extent, size=len(cp), false_frac=float((d > FALSE).mean()))


def covered_all(cp: np.ndarray, txy: np.ndarray, tlinks: np.ndarray) -> bool:
    """Every contacting link has a candidate within COVER of one of its contact points."""
    if len(cp) == 0:
        return False
    d = np.linalg.norm(txy[:, None] - cp[None], axis=2).min(1)
    return all((d[tlinks == k] <= COVER).any() for k in set(tlinks.tolist()))


def table(rows: list[dict], num_links: int = 6) -> pd.DataFrame:
    recs = []
    for row in rows:
        if not ("m0_quad" in row and row["touching"]):
            continue
        txy = row["truth_xy"]
        cls = "distal" if max(row["truth_links"]) == num_links - 1 else "intermediate"
        base = dict(run=row["run"], target=row["target"], outcome=row["outcome"], cls=cls,
                    truth_links=sorted(row["truth_links"]))
        quad = Polygon(row["m0_quad"])
        gap = min(quad.distance(Point(*x)) for x in txy)
        recs.append(base | dict(method="M0", resolved=True, covered=gap <= COVER, gap=gap,
                                extent=float(np.linalg.norm(np.subtract(row["m0_quad"][0], row["m0_quad"][2]))),
                                false_frac=float(np.nan), links=[num_links - 1]))
        recs.append(base | dict(method="M0+M4", links=[num_links - 1], **score_points(row["m0_m4"], txy)))
        link = row["m1_link"]
        recs.append(base | dict(method="M1", resolved=link is not None, links=[] if link is None else [link],
                                bound_ok=link is not None and link <= max(row["truth_links"])))
        for key, name in (("m2", "M2"), ("m2_m4", "M2+M4"), ("m2e", "M2e"), ("m2e_m4", "M2e+M4"),
                          ("m2f", "M2f"), ("m2f_m4", "M2f+M4"), ("m2o", "M2o"), ("m2o_m4", "M2o+M4"),
                          ("m2p", "M2p"), ("m2p_m4", "M2p+M4")):
            if key not in row:
                continue
            cp, cl = row[key]
            recs.append(base | dict(method=name, links=sorted(set(int(k) for k in cl)),
                                    covered_all=covered_all(cp, txy, row["truth_point_links"]),
                                    **score_points(cp, txy)))
    df = pd.DataFrame(recs)
    df["link_exact"] = [len(lk) == 1 and lk[0] in set(t) for lk, t in zip(df.links, df.truth_links)]
    df["link_contains"] = [bool(set(t) & set(lk)) for lk, t in zip(df.links, df.truth_links)]
    return df


def summary(rows: list[dict], df: pd.DataFrame) -> str:
    keys = ["outcome", "touching", "m0_detect", "d1_detect"] + (["d2_detect"] if rows and "d2_detect" in rows[0] else [])
    det = pd.DataFrame([{k: r[k] for k in keys} for r in rows])
    lines = ["## Detection (target ends)", "",
             "| detector | touching ends | detected | recall | non-touching ends | false alarms |",
             "|---|---:|---:|---:|---:|---:|"]
    for d in keys[2:]:
        t, f = det[det.touching], det[~det.touching]
        lines.append(f"| {d[:2].upper()} | {len(t)} | {t[d].sum()} | {t[d].mean():.3f} | {len(f)} | {f[d].sum()} |")
    t = det[det.touching]
    lines += ["", "Recall by end outcome:", ""]
    for o, g in t.groupby("outcome"):
        lines.append(f"- {o}: {len(g)} touching ends, " + ", ".join(f"{k[:2].upper()} {g[k].sum()}" for k in keys[2:]))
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
    ap.add_argument("--naive", action="store_true",
                    help="servo-law torque without the integral term (as if the servo were P only)")
    args = ap.parse_args()
    man = json.loads((args.run_dir / "manifest.json").read_text())
    if args.naive:
        man["servo"]["ki"] = 0.0
    prm = json.loads(args.params.read_text())
    sens = dict(np.load(args.run_dir / "sensors.npz"))
    if args.calibrate_d1:
        prm["d1_torque"] = d1_threshold(sens, man, prm)
    if args.mu:
        prm["mu"] = args.mu
    rows = infer(sens, man, prm, args.split)
    truth = dict(np.load(args.run_dir / "truth.npz"))  # evaluation only, after inference
    label(rows, sens, truth, man)
    df = table(rows, man["params"]["num_links"])
    args.out.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out / "events.csv", index=False)
    pd.DataFrame([{k: r.get(k) for k in ("run", "target", "outcome", "touching", "m0_detect",
                                          "d1_detect", "d2_detect")}
                  for r in rows]).to_csv(args.out / "detection.csv", index=False)
    text = f"# {args.run_dir.name}, split {args.split}\n\nParameters: `{json.dumps(prm)}`\n\n" + summary(rows, df)
    (args.out / "summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
