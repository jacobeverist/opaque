"""Figures of the geometry scenarios: the environments, the contacts the detectors found, and
where each localization method placed them.

Per scenario (one recording), three panels in the world frame:

- detection: the walls, the swept arms (true link poses every ``ARM_EVERY`` frames) and the true
  contact point of every touching target end, coloured by which detectors declared it (M0, the
  legacy stall detector; D1, the residual threshold at rest; D2, the momentum observer);
- M0: the tip-ahead obstacle quad of each declared touching end, green when it covers the true
  contact (2 cm), red when not;
- M2o (M2 on the observer residual; M2f, the friction cone, with ``--mu``; or ``--method``,
  e.g. m2p, the two-contact fit where M2o has no answer): the candidates of each declared
  touching end, with a line from the true contact to the nearest candidate; a cross marks a true
  contact the method left unresolved. With m2p, candidates of the events the pair fit added
  (M2o unresolved) are purple.

Method outputs are body-relative (root frame); they are drawn through the true root pose at the
event, so the figures show localization error without base drift. ``--overview`` writes one 3 x 3
figure of all scenarios instead.

    .venv/bin/python tools/analysis/contact_methods/render.py RUN_DIR --out DIR
        [--calibrate-d1] [--mu 1.0] [--method m2o|m2p|m2f|m2] [--overview]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import evaluate as E  # noqa: E402
import scenarios as S  # noqa: E402
from contact_localization import transform  # noqa: E402

from darkmapper import config  # noqa: E402

ARM_EVERY = 60  # frames between drawn arm postures
DET_COLOURS = {"D1": "#2a9d8f", "D2 only": "#457b9d", "M0 only": "#e9c46a", "missed": "#d62828"}


def detected_by(r) -> str:
    """D1 (with or without M0, which D1 includes on every recording), else D2, else M0."""
    if r["d1_detect"]:
        return "D1"
    if r.get("d2_detect"):
        return "D2 only"
    return "M0 only" if r["m0_detect"] else "missed"


def load(run_dir: Path, calibrate: bool, mu: float):
    man = json.loads((run_dir / "manifest.json").read_text())
    prm = json.loads((HERE / "params.json").read_text())
    sens = dict(np.load(run_dir / "sensors.npz"))
    truth = dict(np.load(run_dir / "truth.npz"))
    if calibrate:
        prm["d1_torque"] = E.d1_threshold(sens, man, prm)
    if mu:
        prm["mu"] = mu
    return man, prm, sens, truth


def scenario(man, prm, sens, truth, name):
    rows = E.infer(sens, man, prm, name)
    E.label(rows, sens, truth, man)
    for r in rows:
        b = truth["base"][r["frame"]]
        r["root"] = [b[0], b[1], b[2] + np.pi]
    return rows


def draw_env(ax, name, man, truth, sens):
    for w in config.load_walls(str(S.MAPS / f"{name}.txt")):
        ax.plot(w[:, 0], w[:, 1], "k-", lw=1.2)
    n = man["params"]["num_links"]
    length = man["params"]["link_length"]
    segs = []
    for r in man["runs"]:
        if r["split"] != name:
            continue
        lo = 0 if r["face"] else n
        for f in np.flatnonzero(sens["run"] == r["run"])[::ARM_EVERY]:
            j = truth["links"][f, lo: lo + n]
            tip = j[-1, :2] + length * np.array([np.cos(j[-1, 2]), np.sin(j[-1, 2])])
            pts = np.vstack([j[:, :2], tip])
            segs += list(zip(pts[:-1], pts[1:]))
    ax.add_collection(LineCollection(segs, colors="0.75", lw=0.4, zorder=0))


def limits(ax, rows):
    pts = np.vstack([r["root"][:2] for r in rows])
    lo, hi = pts.min(0) - 1.2, pts.max(0) + 1.2
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_aspect("equal")


def panel_detection(ax, rows):
    for r in rows:
        if r["touching"]:
            p = transform(r["truth_xy"], r["root"])
            ax.scatter(p[:, 0], p[:, 1], s=16, color=DET_COLOURS[detected_by(r)], zorder=3, lw=0)
    t = [r for r in rows if r["touching"]]
    rec = lambda k: np.mean([r[k] for r in t]) if t else np.nan  # noqa: E731
    ax.set_title(f"detection: {len(t)} touching ends, recall M0 {rec('m0_detect'):.2f}, "
                 f"D1 {rec('d1_detect'):.2f}, D2 {rec('d2_detect'):.2f}", fontsize=9)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=lab)
                       for lab, c in DET_COLOURS.items()], fontsize=7, loc="upper left")


def declared(rows):
    return [r for r in rows if "m0_quad" in r and r["touching"]]


def panel_m0(ax, rows):
    from shapely.geometry import Point, Polygon

    cov = 0
    ev = declared(rows)
    for r in ev:
        q = transform(np.asarray(r["m0_quad"]), r["root"])
        t = transform(r["truth_xy"], r["root"])
        ok = min(Polygon(q).distance(Point(*x)) for x in t) <= E.COVER
        cov += ok
        ax.fill(q[:, 0], q[:, 1], fc="none", ec="#2a9d8f" if ok else "#d62828", lw=0.5, alpha=0.7)
        ax.scatter(t[:, 0], t[:, 1], s=9, color="k", zorder=3, lw=0)
    ax.set_title(f"M0 tip-ahead quad: covers {cov} of {len(ev)} declared contacts", fontsize=9)


def panel_m2(ax, rows, key):
    ev = declared(rows)
    lines, unres, cov = [], [], 0
    for r in ev:
        cp = transform(r[key][0], r["root"]) if len(r[key][0]) else np.zeros((0, 2))
        added = key == "m2p" and not len(r["m2o"][0])
        t = transform(r["truth_xy"], r["root"])
        ax.scatter(t[:, 0], t[:, 1], s=9, color="k", zorder=3, lw=0)
        if not len(cp):
            unres.append(t[0])
            continue
        d = np.linalg.norm(t[:, None] - cp[None], axis=2)
        i, j = np.unravel_index(np.argmin(d), d.shape)
        cov += d[i, j] <= E.COVER
        lines.append((t[i], cp[j]))
        ax.scatter(cp[:, 0], cp[:, 1], s=14, color="#9b5de5" if added else "#457b9d", zorder=2,
                   lw=0)
    ax.add_collection(LineCollection(lines, colors="#e76f51", lw=0.8, zorder=4))
    if unres:
        u = np.array(unres)
        ax.scatter(u[:, 0], u[:, 1], marker="x", s=25, color="#d62828", zorder=5)
    name = {"m2": "M2", "m2f": "M2f (friction cone)", "m2o": "M2o (observer)",
            "m2p": "M2p (pair fit added, purple)"}[key]
    ax.set_title(f"{name}: {len(ev) - len(unres)} resolved of {len(ev)}, {cov} covered; "
                 "x unresolved", fontsize=9)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--calibrate-d1", action="store_true")
    ap.add_argument("--mu", type=float, default=0.0)
    ap.add_argument("--method", choices=["m2", "m2o", "m2p", "m2f"],
                    help="right panel (default m2f with --mu, else m2o)")
    ap.add_argument("--overview", action="store_true")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    man, prm, sens, truth = load(args.run_dir, args.calibrate_d1, args.mu)
    key = args.method or ("m2f" if args.mu else "m2o")
    tag = args.run_dir.name + (f"_{key}" if args.method else "")
    if args.overview:
        fig, axes = plt.subplots(3, 3, figsize=(16, 14))
    for i, name in enumerate(S.MAP_POLYGONS):
        rows = scenario(man, prm, sens, truth, name)
        if args.overview:
            ax = axes.ravel()[i]
            draw_env(ax, name, man, truth, sens)
            panel_m2(ax, rows, key)
            ax.set_title(f"{name}\n" + ax.get_title(), fontsize=9)
            limits(ax, rows)
            continue
        fig, axs = plt.subplots(1, 3, figsize=(18, 6.5))
        for ax, draw in zip(axs, (panel_detection, panel_m0, lambda a, r: panel_m2(a, r, key))):
            draw_env(ax, name, man, truth, sens)
            draw(ax, rows)
            limits(ax, rows)
        fig.suptitle(f"{name} ({tag}): grey arms, black true contacts", fontsize=11)
        if args.method:
            name = f"{name}_{key}"
        fig.tight_layout()
        fig.savefig(args.out / f"{name}.png", dpi=90)
        plt.close(fig)
        print("wrote", args.out / f"{name}.png")
    if args.overview:
        fig.suptitle(f"{tag}: {key.upper()} candidates (blue), true contacts (black), "
                     "nearest-candidate error (orange), unresolved (x)", fontsize=12)
        fig.tight_layout()
        fig.savefig(args.out / f"overview_{tag}.png", dpi=80)
        print("wrote", args.out / f"overview_{tag}.png")


if __name__ == "__main__":
    main()
