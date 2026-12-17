"""Figure of route.py's wall labels: per route, the hull vertices that a contact rule labels wall,
before (M2's points) and after (M1+, the contacted link only), for one or more route runs.

Vertices are drawn in the world through each node's true root pose (as route.py scores them):
green, labelled wall and within 5 cm of a true wall; red, labelled wall but farther than 15 cm;
orange, a true wall vertex left unlabelled (missed); light grey, the rest. Walls in black.
Recall and precision in the titles count scored vertices only, as route.py's tables.

    .venv/bin/python tools/analysis/contact_methods/route_figure.py RUN_DIR [RUN_DIR ...]
        --labels arm long-link --out FIG.png
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import route  # noqa: E402
from darkmapper import config  # noqa: E402

RULES = (("M2", "before: M2 contact points"), ("M1+", "after: contacted link (M1+)"))


def panel(ax, g, walls, title):
    for w in walls:
        w = np.asarray(w, float)
        ax.plot(w[:, 0], w[:, 1], "k-", lw=1)
    hit = g.wall & (g.truth == 1)
    wrong = g.wall & (g.truth == 0)
    missed = ~g.wall & (g.truth == 1)
    rest = ~(hit | wrong | missed)
    for m, c, lab in ((rest, "0.85", "other vertex"), (missed, "orange", "wall missed"),
                      (hit, "green", "wall, labelled"), (wrong, "red", "labelled, not a wall")):
        ax.scatter(g.x[m], g.y[m], s=4, c=c, label=f"{lab} ({int(m.sum())})")
    tp, n_wall = int(hit.sum()), int((g.truth == 1).sum())
    ax.set_title(f"{title}\nrecall {tp / max(n_wall, 1):.2f}, precision "
                 f"{tp / max(int((g.wall & (g.truth >= 0)).sum()), 1):.2f} (scored vertices)", fontsize=9)
    ax.set_aspect("equal")
    ax.legend(fontsize=6, loc="lower left", markerscale=2)
    pad = 0.3
    ax.set_xlim(g.x.min() - pad, g.x.max() + pad)
    ax.set_ylim(g.y.min() - pad, g.y.max() + pad)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("runs", type=Path, nargs="+")
    ap.add_argument("--labels", nargs="+")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    labels = args.labels or [r.name for r in args.runs]
    frames = [pd.read_csv(r / "vertices.csv") for r in args.runs]
    keys = frames[0][["map", "seed"]].drop_duplicates().values.tolist()
    rows = [(lab, df, m, s) for m, s in keys for lab, df in zip(labels, frames)]
    fig, axes = plt.subplots(len(rows), 2, figsize=(10, 3.6 * len(rows)), squeeze=False)
    for (lab, df, m, s), ax_row in zip(rows, axes):
        walls = config.load_walls(str(route.map_path(m)))
        g = df[(df["map"] == m) & (df.seed == s)]
        for ax, (rule, title) in zip(ax_row, RULES):
            panel(ax, g[g.rule == rule], walls, f"{lab}, {m} (seed {s}), {title}")
    fig.tight_layout()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=130)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
