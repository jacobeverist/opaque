"""Wall vs frontier labels on mapped routes (contact methods, Stage 4).

Runs ``darkmapper run`` in-process for each route of ``ROUTES`` and labels, per node, every hull
vertex (``LocalNode.a_vert``, node frame) as wall or frontier by four rules:

- B_free: every vertex is a frontier (self-occupancy only);
- B_reach: a vertex nearer the swept arm's mount than its reach minus ``REACH_MARGIN`` is a
  wall (the arm swept toward it and stopped short), else a frontier;
- M0: a vertex within ``NEAR`` of the tip-ahead quad of a CONTACT end is a wall;
- M2: a vertex within ``NEAR`` of an M2 candidate (after the M4 free-space filter) is a wall.
  Candidates come from the node's target-end records (``LocalNode.events``): the end state only,
  so velocity is taken as zero and D1 is its one-frame form (a CONTACT or TIMEOUT end whose
  largest static servo torque exceeds ``d1_torque``);
- B_reach|M2: a wall by either rule (chosen on the dev routes, where M2 alone had wall precision
  1.000 and recall 0.482, B_reach 0.731 and 0.809);
- M1, M1+: a vertex within ``NEAR`` of the surface of the link M1 names (Haddadin et al. 2017,
  eq. 58; ``m1_torque`` on the same torque as M2), or of it and the next link out (M1+), outside
  the swept free space: the link only, no point on it; B_reach|M1+ is either rule.

``--robot longarm`` runs the routes with the long-link arm (``[longarm] start``).

Inference reads only the node's own data (events, occupancy map, hull); the parameters are
``params.json`` as frozen in Stage 2, the constants below were set before any route was run.

Truth (evaluation only): the vertex in the world through the node's true root pose
(``LocalNode.gndPose``), against the map's wall polylines: wall below ``TRUE_WALL``, open above
``TRUE_OPEN``, between not scored. Path ends (``mapState.pathTerms`` after the run) are placed in
the world with the least-squares alignment of mapped to true node poses
(``run_overlay.alignment``). Its free extent is the longest path through free space from the end
(16-connected grid, ``darkmapper.robots.ideal.sensor.sense``) to a point ahead of it (away from
the nearest node) and more than ``END_NODE_CLEAR`` from every node, up to ``END_REACH``: closed
under ``END_CLOSED``, open from ``END_OPEN``, between not scored. (Until December 2026 an end
was closed when a 0.4 m ray from it met a wall; ``ray_closed`` keeps that label.) A rule calls
an end closed when one of its wall vertices
lies within ``END_RAY`` ahead of the end and ``END_WIDTH / 2`` to the side.

    .venv/bin/python tools/analysis/contact_methods/route.py --out DIR [--split dev|test]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from shapely.geometry import LineString, MultiLineString, Point

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "run_overlay"))

import evaluate as E  # noqa: E402
import methods as M  # noqa: E402
from run_overlay import alignment  # noqa: E402

from darkmapper import cli, config  # noqa: E402
from darkmapper.geometry.pose import Pose  # noqa: E402
from darkmapper.robots.ideal.sensor import free_region, sense  # noqa: E402

DATA = Path(config.__file__).parent / "data"
# (split, map, base start x y yaw, seed); max poses MAX_POSES
ROUTES = [
    ("dev", "short_dead_end.txt", [1.0, 0.0, 0.0], 0),
    ("dev", "short_dead_end.txt", [0.8, 0.02, 0.05], 1),
    ("dev", "short_junction.txt", [1.65, 0.0, 0.0], 0),
    ("dev", "short_junction.txt", [1.4, -0.02, -0.04], 1),
    ("test", "curve_junction.txt", [1.65, 0.0, 0.0], 0),
    ("test", "curve_junction.txt", [1.65, 0.0, 0.0], 1),
    # added December 2026 for more ends
    ("dev", "short_dead_end.txt", [1.4, 0.0, 0.0], 2),
    ("dev", "short_dead_end.txt", [0.6, -0.03, 0.03], 3),
    ("dev", "short_junction.txt", [1.9, 0.0, 0.0], 2),
    ("dev", "short_junction.txt", [1.2, 0.03, 0.03], 3),
    ("test", "curve_junction.txt", [1.45, 0.0, 0.0], 2),
    ("test", "curve_junction.txt", [1.85, 0.0, 0.0], 3),
    ("test", "curve_junction.txt", [1.55, 0.02, 0.03], 4),
    ("test", "curve_junction.txt", [1.75, -0.02, -0.03], 5),
]
# the geometry maps (scenarios.py), from about 1 m before each map's feature, with the rules as
# frozen on the dev routes; GEOMETRY_POSES poses (7 stops, about 1.8 m of driving)
ROUTES += [("geometry", f"{m}.txt", s, 0) for m, s in (
    ("narrow_tube", [-0.5, 0.0, 0.0]), ("wide_tube", [-0.5, 0.0, 0.0]), ("room", [-1.0, 0.0, 0.0]),
    ("l_bend", [-0.8, 0.0, 0.0]), ("oblique_end", [-0.6, 0.0, 0.0]),
    ("sawtooth", [-1.5, 0.03, 0.0]), ("post", [-0.8, 0.2, 0.0]), ("funnel", [-1.2, 0.0, 0.0]),
    ("y_junction", [-0.5, 0.0, 0.0]))]
MAX_POSES = 8
GEOMETRY_POSES = 14
REACH_MARGIN = 0.1  # m
NEAR = 0.05  # m: a vertex this close to a wall point of a rule is a wall
TRUE_WALL, TRUE_OPEN = 0.05, 0.15  # m from the true walls
END_RAY, END_WIDTH = 0.4, 0.3  # m
END_REACH, END_CLOSED, END_OPEN, END_NODE_CLEAR = 1.0, 0.3, 0.8, 0.3  # m
RULES = ("B_free", "B_reach", "M0", "M2", "B_reach|M2", "M1", "M1+", "B_reach|M1+")
ROBOT = "arm"  # --robot


def map_path(name: str) -> Path:
    return HERE / "maps" / name if (HERE / "maps" / name).exists() else DATA / name


def run_route(map_name: str, start: list[float], seed: int, out: Path, poses: int = MAX_POSES):
    out.mkdir(parents=True, exist_ok=False)
    cfg = out / "route.toml"
    cfg.write_text(f"[{ROBOT}]\nstart = {start}\n")
    os.environ["DARKMAPPER_SEED"] = str(seed)
    cwd = os.getcwd()
    try:
        nav = cli.run_main(["run", "--map", str(map_path(map_name)), "--max-poses", str(poses),
                            "--robot", ROBOT, "--config", str(cfg), "--out", str(out / "run")])
    finally:
        os.chdir(cwd)
    return nav


def wall_points(node, p, servo, prm) -> dict[str, np.ndarray]:
    """Wall points of M0 and M2 in the node frame, from the node's target-end records."""
    body = M.arm_geometry(p)
    face = node.faceDir
    n = p.num_links
    sl = slice(0, n) if face else slice(n, 2 * n)
    m0, m2, m1, m1p = ([np.zeros((0, 2))] for _ in range(4))
    for ev in node.events:
        q = np.asarray(ev["angles"], float)
        joints = M.links(body, q, face)
        if ev["outcome"] == "contact":
            tip = body.tip(face)
            m0.append(E.quad_samples(E.obstacle_quad(tip[1], tip[2], tip[0], body.seg_length,
                                                     body.seg_width)))
        if ev["outcome"] not in ("contact", "timeout"):
            continue
        tau = M.servo_torque(np.asarray(ev["targets"], float), q, np.zeros_like(q), servo)[sl]
        if np.abs(tau).max() <= prm["d1_torque"]:
            continue
        pts, lks, res, lam = M.fit_contact(tau, joints, p.link_length, p.link_width)
        cp, _ = M.candidates(pts, lks, res, lam, prm["m2_keep"], prm["m2_floor"], prm["m2_force"])
        m2.append(cp[E.outside_free(cp, node.maps.occ, node.grid)])
        # M1 only (Haddadin et al. 2017, eq. 58): the whole surface of the outermost loaded
        # link (M1), or of it and the next link out (M1+, M1's too-proximal error), outside
        # the swept free space
        k = M.residual_link(tau, prm["m1_torque"])
        if k is None:
            continue
        surf = M.surface(joints, p.link_length, p.link_width)
        for dst, ks in ((m1, (k,)), (m1p, (k, k + 1))):
            sp = np.vstack([s for j, s, _ in surf if j in ks])
            dst.append(sp[E.outside_free(sp, node.maps.occ, node.grid)])
    return {"M0": np.vstack(m0), "M2": np.vstack(m2), "M1": np.vstack(m1), "M1+": np.vstack(m1p)}


def near(v: np.ndarray, pts: np.ndarray, d: float) -> np.ndarray:
    if len(pts) == 0:
        return np.zeros(len(v), bool)
    return np.linalg.norm(v[:, None] - pts[None], axis=2).min(1) < d


def label_node(node, p, servo, prm) -> dict[str, np.ndarray]:
    """Per rule, a wall flag for each hull vertex (node frame)."""
    v = np.asarray(node.a_vert, float)[:, :2]
    mount = np.array([-p.base_radius if node.faceDir else p.base_radius, 0.0])
    reach = p.num_links * p.link_length
    pts = wall_points(node, p, servo, prm)
    return {
        "B_free": np.zeros(len(v), bool),
        "B_reach": np.linalg.norm(v - mount, axis=1) < reach - REACH_MARGIN,
        "M0": near(v, pts["M0"], NEAR),
        "M2": near(v, pts["M2"], NEAR),
        "B_reach|M2": (np.linalg.norm(v - mount, axis=1) < reach - REACH_MARGIN)
        | near(v, pts["M2"], NEAR),
        "M1": near(v, pts["M1"], NEAR),
        "M1+": near(v, pts["M1+"], NEAR),
        "B_reach|M1+": (np.linalg.norm(v - mount, axis=1) < reach - REACH_MARGIN)
        | near(v, pts["M1+"], NEAR),
    }


def to_frame(pose, pts: np.ndarray) -> np.ndarray:
    f = Pose(list(pose))
    return np.array([f.local_to_global([x, y]) for x, y in pts]).reshape(-1, 2)


def end_extent(free, end, out, nodes) -> float:
    """Free extent of a path end in the world (see the module doc). An end placed outside the
    free space is moved to the nearest free point first."""
    pt = Point(*end)
    if not free.contains(pt):
        from shapely.ops import nearest_points
        q = np.array(nearest_points(free, pt)[0].coords[0])
        k = nodes[np.argmin(np.linalg.norm(nodes - q, axis=1))]
        end = q + 0.02 * (k - q) / max(np.linalg.norm(k - q), 1e-9)
    r = sense(free, [float(end[0]), float(end[1]), 0.0], (0.0, 0.0),
              math.atan2(out[1], out[0]), END_REACH)
    if not len(r.dist):
        return 0.0
    cells = r.cells + end
    clear = np.linalg.norm(cells[:, None] - nodes[None], axis=2).min(1) > END_NODE_CLEAR
    return float(r.dist[clear].max()) if clear.any() else 0.0


def score_route(nav, split, map_name, seed) -> tuple[list[dict], list[dict], dict]:
    m = nav.mapGraph
    p = nav.arm.params
    servo = dict(kp=p.kp, kv=p.kv, damping=p.joint_damping, max_torque=p.max_torque)
    prm = json.loads((HERE / "params.json").read_text())
    walls = MultiLineString([LineString(np.asarray(w, float)[:, :2])
                             for w in config.load_walls(str(map_path(map_name)))])
    vrows, wall_map = [], {r: [np.zeros((0, 2))] for r in RULES}
    all_v, all_lab = [np.zeros((0, 2))], {r: [np.zeros(0, bool)] for r in RULES}
    for node in m.localNodes:
        node.computeAlphaBoundary()
        labels = label_node(node, p, servo, prm)
        v = np.asarray(node.a_vert, float)[:, :2]
        world = to_frame(node.getGndPose(), v)
        dist = np.array([walls.distance(Point(*q)) for q in world])
        truth = np.where(dist < TRUE_WALL, 1, np.where(dist > TRUE_OPEN, 0, -1))
        in_map = to_frame(node.getEstPose(), v)
        all_v.append(in_map)
        for r in RULES:
            wall_map[r].append(in_map[labels[r]])
            all_lab[r].append(np.asarray(labels[r], bool))
            for t, lab, (x, y) in zip(truth, labels[r], world):
                vrows.append(dict(split=split, map=map_name, seed=seed, node=node.nodeID,
                                  rule=r, truth=int(t), wall=bool(lab), x=x, y=y))
    wall_map = {r: np.vstack(w) for r, w in wall_map.items()}
    all_v = np.vstack(all_v)
    all_lab = {r: np.concatenate(v) for r, v in all_lab.items()}

    ms = m.mapAlgorithm.mapState
    ids = sorted(ms.nodePoses)
    mapped = np.array([ms.nodePoses[i] for i in ids], float)
    true = np.array([ms.gndPoses[i] for i in ids], float)
    R, t = alignment(mapped, true, "lsq")
    erows = []
    free = free_region(config.load_walls(str(map_path(map_name))))
    nodes_w = true[:, :2]
    for tid, term in ms.getPathTerms().items():
        e = np.asarray(term, float)[:2]
        k = np.argmin(np.linalg.norm(mapped[:, :2] - e, axis=1))
        out = e - mapped[k, :2]
        out = out / max(np.linalg.norm(out), 1e-9)
        ew, ow = R @ e + t, R @ out
        ray_closed = LineString([ew, ew + END_RAY * ow]).intersects(walls)
        extent = end_extent(free, ew, ow, nodes_w)
        truth = 1 if extent < END_CLOSED else 0 if extent >= END_OPEN else -1
        row = dict(split=split, map=map_name, seed=seed, term=tid, extent=extent, truth=truth,
                   true_closed=truth == 1, ray_closed=bool(ray_closed),
                   end_x=float(ew[0]), end_y=float(ew[1]),
                   visited=bool(ms.getPathTermsVisited().get(tid, False)))
        side = np.array([-out[1], out[0]])
        for r in RULES:
            d = wall_map[r] - e
            a, s = d @ out, np.abs(d @ side)
            row[r] = bool(((a > 0) & (a < END_RAY) & (s < END_WIDTH / 2)).any())
            # "all": every hull vertex of every node in the window is a wall (the rule of
            # darkmapper.robots.arm.contact.wall_ahead, applied at the end)
            d = all_v - e
            a, s = d @ out, np.abs(d @ side)
            win = (a > 0) & (a < END_RAY) & (s < END_WIDTH / 2)
            row[r + "/all"] = bool(win.any() and all_lab[r][win].all())
        erows.append(row)
    err = np.linalg.norm(mapped[:, :2] @ R.T + t - true[:, :2], axis=1)
    return vrows, erows, dict(nodes=len(ids), pose_err_max=float(err.max()))


def summary(v: pd.DataFrame, e: pd.DataFrame) -> str:
    lines = ["## Hull vertices", "",
             "| split | rule | scored | wall precision | wall recall | F1 |", "|---|---|---:|---:|---:|---:|"]
    for (split, rule), g in v[v.truth >= 0].groupby(["split", "rule"]):
        tp = int((g.wall & (g.truth == 1)).sum())
        prec = tp / max(int(g.wall.sum()), 1)
        rec = tp / max(int((g.truth == 1).sum()), 1)
        f1 = 2 * prec * rec / max(prec + rec, 1e-9)
        lines.append(f"| {split} | {rule} | {len(g)} | {prec:.3f} | {rec:.3f} | {f1:.3f} |")
    lines += ["", "## Path ends", "",
              "| split | rule | scored ends | true closed | called closed | correct | false closed |",
              "|---|---|---:|---:|---:|---:|---:|"]
    for split, g in e[e.truth >= 0].groupby("split"):
        for r in [*RULES, *(r + "/all" for r in RULES if r != "B_free")]:
            ok = int((g[r] == g.true_closed).sum())
            fc = int((g[r] & ~g.true_closed).sum())
            lines.append(f"| {split} | {r} | {len(g)} | {int(g.true_closed.sum())} | "
                         f"{int(g[r].sum())} | {ok} | {fc} |")
    for split, g in e.groupby("split"):
        lines.append(f"\n{split}: {len(g)} ends, {int((g.truth < 0).sum())} not scored "
                     f"(free extent between {END_CLOSED} and {END_OPEN} m); the 0.4 m ray "
                     f"disagrees with the free-extent label on "
                     f"{int((g[g.truth >= 0].ray_closed != g[g.truth >= 0].true_closed).sum())}")
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--split", choices=["dev", "test", "geometry"])
    ap.add_argument("--robot", choices=["arm", "longarm"], default="arm")
    ap.add_argument("--routes", type=int, nargs="+", help="only these indices of ROUTES")
    args = ap.parse_args()
    global ROBOT
    ROBOT = args.robot
    args.out = args.out.resolve()
    vrows, erows, runs = [], [], []
    for i, (split, map_name, start, seed) in enumerate(ROUTES):
        if args.split and split != args.split or args.routes and i not in args.routes:
            continue
        try:
            nav = run_route(map_name, start, seed, args.out / f"route{i:02d}",
                            GEOMETRY_POSES if split == "geometry" else MAX_POSES)
            v, e, info = score_route(nav, split, map_name, seed)
        except (Exception, SystemExit) as err:  # noqa: BLE001 - a failed route is a result
            runs.append(dict(route=i, split=split, map=map_name, start=start, seed=seed,
                             error=f"{type(err).__name__}: {err}"))
            print("route", i, map_name, "failed:", err)
            continue
        vrows += v
        erows += e
        runs.append(dict(route=i, split=split, map=map_name, start=start, seed=seed, **info))
    v, e = pd.DataFrame(vrows), pd.DataFrame(erows)
    v.to_csv(args.out / "vertices.csv", index=False)
    e.to_csv(args.out / "ends.csv", index=False)
    (args.out / "routes.json").write_text(json.dumps(runs, indent=1))
    text = summary(v, e)
    (args.out / "summary.md").write_text(text)
    print(json.dumps(runs, indent=1))
    print(text)


if __name__ == "__main__":
    main()
