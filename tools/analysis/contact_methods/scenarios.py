"""Test geometries for the contact methods, and a per-scenario summary of their evaluation.

Each map is one wall polygon, written open: ``load_map_file`` adds the edge from its last
point back to its first. All maps keep the arm's tube along +x with the robot facing +x, and
each aims at one property of the methods:

- narrow_tube (0.30 m): the coiled arm touches both walls, so more events have two contacts,
  which the single-contact fit of M2 cannot explain;
- wide_tube (0.80 m): contacts mostly at the tip and fewer of them; many targets settle free;
- room (2.4 m square off a 0.4 m tube): walls mostly beyond reach, entry corners within it;
- l_bend: a 90 degree corner; the inner corner vertex presses on link sides;
- oblique_end: a dead end at 45 degrees, so contact normals are not along the arm;
- sawtooth: one wall of triangular teeth (0.10 m deep, 0.20 m pitch), many vertex contacts;
- post: a 0.1 m wide spur from one wall of a 0.8 m tube to its centre line, a convex obstacle
  inside the reach;
- funnel: a tube narrowing from 0.8 m to 0.3 m;
- y_junction: a 0.4 m branch leaving the tube at 45 degrees, with an acute corner.

    .venv/bin/python tools/analysis/contact_methods/scenarios.py maps [--plot FILE]
    .venv/bin/python tools/analysis/contact_methods/scenarios.py summary RUN_DIR...
    .venv/bin/python tools/analysis/contact_methods/scenarios.py ci RUN_DIR EVAL_GLOB...
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MAPS = HERE / "maps"
CASES = HERE / "cases_geometry.json"


def _y_junction() -> list[tuple[float, float]]:
    d = np.array([math.cos(math.pi / 4), math.sin(math.pi / 4)])
    n = np.array([-d[1], d[0]])
    o = np.array([1.0, 0.0])

    def edge(side: float, t: float) -> np.ndarray:
        return o + 0.2 * side * n + t * d

    def at_wall(side: float) -> np.ndarray:  # where the branch edge meets the tube's y = 0.2
        p = edge(side, 0.0)
        return edge(side, (0.2 - p[1]) / d[1])

    return [(-3, -0.2), (2.5, -0.2), (2.5, 0.2), tuple(at_wall(-1)), tuple(edge(-1, 3.0)),
            tuple(edge(1, 3.0)), tuple(at_wall(1)), (-3, 0.2)]


def _sawtooth() -> list[tuple[float, float]]:
    lower = [(-3.0, -0.25), (-1.0, -0.25)]
    x = -1.0
    while x < 1.6 - 1e-9:
        lower += [(round(x + 0.1, 3), -0.15), (round(x + 0.2, 3), -0.25)]
        x += 0.2
    return lower + [(1.6, 0.25), (-3.0, 0.25)]


MAP_POLYGONS = {
    "narrow_tube": [(-3, -0.15), (1.5, -0.15), (1.5, 0.15), (-3, 0.15)],
    "wide_tube": [(-3, -0.4), (1.5, -0.4), (1.5, 0.4), (-3, 0.4)],
    "room": [(-3, -0.2), (0, -0.2), (0, -1.2), (2.4, -1.2), (2.4, 1.2), (0, 1.2), (0, 0.2),
             (-3, 0.2)],
    "l_bend": [(-3, -0.2), (1.2, -0.2), (1.2, 3.0), (0.8, 3.0), (0.8, 0.2), (-3, 0.2)],
    "oblique_end": [(-3, -0.2), (1.2, -0.2), (1.6, 0.2), (-3, 0.2)],
    "sawtooth": _sawtooth(),
    "post": [(-3, -0.4), (0.9, -0.4), (0.9, 0.0), (1.0, 0.0), (1.0, -0.4), (2.5, -0.4),
             (2.5, 0.4), (-3, 0.4)],
    "funnel": [(-3, -0.4), (0, -0.4), (1.2, -0.15), (2.0, -0.15), (2.0, 0.15), (1.2, 0.15),
               (0, 0.4), (-3, 0.4)],
    "y_junction": _y_junction(),
}


def write_maps() -> None:
    from shapely.geometry import Polygon

    MAPS.mkdir(exist_ok=True)
    for name, poly in MAP_POLYGONS.items():
        assert Polygon(poly).is_valid, name
        pts = [[round(float(x), 4), round(float(y), 4)] for x, y in poly]
        (MAPS / f"{name}.txt").write_text(repr([pts]) + "\n")


def plot(path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from darkmapper import config

    cases = json.loads(CASES.read_text())
    fig, axes = plt.subplots(3, 3, figsize=(15, 12))
    for ax, name in zip(axes.ravel(), MAP_POLYGONS, strict=True):
        for w in config.load_walls(str(MAPS / f"{name}.txt")):
            ax.plot(w[:, 0], w[:, 1], "k-", lw=1)
        for c in cases:
            if c["map"] == f"{name}.txt":
                x, y, a = c["start"]
                ax.add_patch(plt.Circle((x, y), 0.12, fill=False, color="C3"))
                ax.arrow(x, y, 0.25 * math.cos(a), 0.25 * math.sin(a), width=0.01, color="C3")
                ax.add_patch(plt.Circle((x, y), 1.02, fill=False, color="C0", ls=":", lw=0.6))
        ax.set_xlim(-1.2, 3.0)
        ax.set_ylim(-1.4, 2.2)
        ax.set_aspect("equal")
        ax.set_title(name)
    fig.tight_layout()
    fig.savefig(path, dpi=80)


def summary(run_dirs: list[Path]) -> str:
    """One row per recording, scenario and method class, from each scenario's events.csv
    (``evaluate.py --split SCENARIO --out RUN_DIR/eval-SCENARIO``)."""
    rows = []
    for run in run_dirs:
        for ev in sorted(run.glob("eval-*/events.csv")):
            scen = ev.parent.name[len("eval-"):]
            if scen in ("dev", "test"):
                continue
            d = pd.read_csv(ev)
            det = pd.read_csv(ev.parent / "detection.csv")
            touch = det[det.touching]
            m0 = d[d.method == "M0"]
            row = dict(recording=run.name, scenario=scen, touching=len(touch),
                       m0_recall=touch.m0_detect.mean(), d1_recall=touch.d1_detect.mean(),
                       d2_recall=touch.d2_detect.astype(bool).mean() if det.d2_detect.notna().any() else float("nan"),
                       d1_false=int((det.d1_detect & ~det.touching).sum()),
                       d2_false=int((det.d2_detect.fillna(False).astype(bool) & ~det.touching).sum()),
                       m0_false=int((det.m0_detect & ~det.touching).sum()),
                       intermediate=float((m0.cls == "intermediate").mean()),
                       multi_link=float((d[d.method == "M2"].truth_links.str.count(",") > 0).mean()))
            for method in ("M0", "M2", "M2+M4", "M2o", "M2p", "M2f"):
                g = d[d.method == method]
                if g.empty:
                    continue
                r = g[g.resolved]
                row[f"{method}_resolved"] = g.resolved.mean()
                row[f"{method}_covered"] = r.covered.mean() if len(r) else float("nan")
            g = d[(d.method == "M2p") & d.resolved & (d.truth_links.str.count(",") > 0)]
            row["M2p_multi_covered_all"] = g.covered_all.mean() if len(g) else float("nan")
            rows.append(row)
    t = pd.DataFrame(rows)
    fmt = [f"{v:.3f}" if isinstance(v, float) else str(v) for v in t.to_numpy().ravel()]
    cells = np.array(fmt, dtype=object).reshape(t.shape)
    lines = ["| " + " | ".join(t.columns) + " |", "|" + "---|" * len(t.columns)]
    return "\n".join(lines + ["| " + " | ".join(r) + " |" for r in cells]) + "\n"


def _metrics(det: pd.DataFrame, ev: pd.DataFrame) -> dict:
    t = det[det.touching]
    out = {"M0 recall": t.m0_detect.mean(), "D1 recall": t.d1_detect.mean()}
    if det.d2_detect.notna().any():
        out["D2 recall"] = t.d2_detect.astype(bool).mean()
        out["D2 - D1 recall"] = out["D2 recall"] - out["D1 recall"]
    for m in ("M0", "M2o", "M2p", "M2f"):
        g = ev[ev.method == m]
        if len(g):
            out[f"{m} resolved"] = g.resolved.mean()
            out[f"{m} covered"] = g[g.resolved].covered.mean()
    return out


def bootstrap(eval_dirs: list[Path], manifest: Path, reps: int = 2000, seed: int = 0) -> str:
    """95% intervals of the pooled rates over ``eval_dirs`` (one recording), resampling cases
    (a case's two sweeps and all their target ends together) with replacement: events of one
    case are correlated, so the case is the unit."""
    case = {r["run"]: r["case"] for r in json.loads(manifest.read_text())["runs"]}
    det = pd.concat([pd.read_csv(d / "detection.csv") for d in eval_dirs])
    ev = pd.concat([pd.read_csv(d / "events.csv") for d in eval_dirs])
    det["case"], ev["case"] = det.run.map(case), ev.run.map(case)
    cases = sorted(det.case.unique())
    by_det = {c: g for c, g in det.groupby("case")}
    by_ev = {c: g for c, g in ev.groupby("case")}
    point = _metrics(det, ev)
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(reps):
        pick = rng.choice(cases, len(cases))
        draws.append(_metrics(pd.concat([by_det[c] for c in pick]),
                              pd.concat([by_ev[c] for c in pick if c in by_ev])))
    draws = pd.DataFrame(draws)
    lines = [f"{len(cases)} cases, {len(det)} target ends, {reps} resamples", "",
             "| rate | value | 95% interval |", "|---|---:|---|"]
    for k, v in point.items():
        lo, hi = np.nanpercentile(draws[k], [2.5, 97.5])
        lines.append(f"| {k} | {v:.3f} | {lo:.3f} to {hi:.3f} |")
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("maps")
    m.add_argument("--plot", type=Path)
    s = sub.add_parser("summary")
    s.add_argument("runs", type=Path, nargs="+")
    b = sub.add_parser("ci", help="case bootstrap intervals over a recording's eval directories")
    b.add_argument("run", type=Path)
    b.add_argument("evals", nargs="+", help="eval directory names, e.g. eval-test-d2 or eval-*")
    args = ap.parse_args()
    if args.cmd == "ci":
        dirs = sorted({d for e in args.evals for d in args.run.glob(e)})
        print(bootstrap(dirs, args.run / "manifest.json"))
        return
    if args.cmd == "maps":
        write_maps()
        if args.plot:
            plot(args.plot)
    else:
        print(summary(args.runs))


if __name__ == "__main__":
    main()
