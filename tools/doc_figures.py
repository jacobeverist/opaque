"""Write the README figures into doc/images/ from two recorded runs of the same map.

    M=src/darkmapper/data/short_junction.txt
    DARKMAPPER_SEED=0 .venv/bin/darkmapper run --robot snake --map $M \
        --max-poses 4 --plots --out /tmp/pics/snake --record /tmp/pics/snake.mp4
    DARKMAPPER_SEED=0 .venv/bin/darkmapper run --robot arm --map $M \
        --max-poses 10 --plots --out /tmp/pics/arm --record /tmp/pics/arm.mp4
    .venv/bin/python tools/doc_figures.py /tmp/pics

Figures: a simulator frame per robot (``sim_<robot>.png``), one node's occupancy and obstacle
maps per robot (``local_maps.png``) and the final map of each run (``global_maps.png``). The
global map draws each node's alpha hull at its mapped pose, the paths and the node poses, with
the walls moved into the map frame by the transform that takes node 0's simulator pose to its
mapped pose (the map frame is anchored at the insertion pose, not the world frame).
"""

from __future__ import annotations

import pickle
import sys
from pathlib import Path

import imageio.v2 as imageio
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from darkmapper.config import load_walls  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "doc" / "images"
MAP = ROOT / "src" / "darkmapper" / "data" / "short_junction.txt"
ROBOTS = {"snake": 2, "arm": 4}  # robot -> node shown in the local map figure
PIXEL = 0.05  # mapping.map_user.PIXELSIZE


def sim_frames(runs: Path) -> None:
    for robot in ROBOTS:
        reader = imageio.get_reader(runs / f"{robot}.mp4")
        frame = reader.get_data(reader.count_frames() - 1)
        imageio.imwrite(OUT / f"sim_{robot}.png", frame)


def local_maps(runs: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(9, 8))
    for row, (robot, node) in enumerate(ROBOTS.items()):
        occ = imageio.imread(runs / robot / f"node{node:04d}_occ.png")
        half = occ.shape[0] * PIXEL / 2
        # crop both maps to the observed (not unknown) part of the occupancy map, 0.5 m margin
        ys, xs = np.nonzero(occ != 127)
        lim = (xs.min() * PIXEL - half - 0.5, xs.max() * PIXEL - half + 0.5)
        ylim = (ys.min() * PIXEL - half - 0.5, ys.max() * PIXEL - half + 0.5)
        for col, name in enumerate(("occ", "obstacle")):
            img = imageio.imread(runs / robot / f"node{node:04d}_{name}.png")
            ax = axes[row, col]
            ax.imshow(img, cmap="gray", origin="lower", extent=(-half, half, -half, half))
            ax.set_xlim(*lim)
            ax.set_ylim(*ylim)
            label = "occupancy" if name == "occ" else "obstacle"
            ax.set_title(f"{robot}, node {node}: {label}")
            ax.set_xlabel("m")
    fig.tight_layout()
    fig.savefig(OUT / "local_maps.png", dpi=100)


def _se2(p: np.ndarray) -> np.ndarray:
    c, s = np.cos(p[2]), np.sin(p[2])
    return np.array([[c, -s, p[0]], [s, c, p[1]], [0, 0, 1]])


def global_maps(runs: Path) -> None:
    sys.setrecursionlimit(10000)
    walls = load_walls(str(MAP))
    fig, axes = plt.subplots(2, 1, figsize=(10, 9))
    for ax, robot in zip(axes, ROBOTS, strict=True):
        snap = sorted((runs / robot).glob("map_*.obj"))[-1]
        with open(snap, "rb") as f:
            mapper = pickle.load(f)
        hyp = next(iter(mapper.mapHyps.values()))  # one hypothesis in these runs
        ids = sorted(hyp.nodePoses)
        gnd0 = _se2(np.asarray(hyp.gndPoses[0]))
        to_map = _se2(np.asarray(hyp.nodePoses[0])) @ np.linalg.inv(gnd0)
        for w in walls:
            w = np.asarray(w, float)[:, :2]
            g = (to_map @ np.column_stack([w, np.ones(len(w))]).T).T
            ax.plot(g[:, 0], g[:, 1], color="0.5", lw=2)
        mapped = []
        for k in ids:
            hull = mapper.poseData.aHulls.get(k)
            if hull is None or not len(hull):
                continue
            p = np.asarray(hull, float)[:, :2]
            g = (_se2(np.asarray(hyp.nodePoses[k])) @ np.column_stack([p, np.ones(len(p))]).T).T
            ax.fill(g[:, 0], g[:, 1], color="tab:blue", alpha=0.15, lw=0)
            mapped.append(g[:, :2])
        for pid, path in hyp.paths.items():
            if len(path):
                q = np.asarray(path, float)
                ax.plot(q[:, 0], q[:, 1], lw=2, label=f"path {pid}")
        poses = np.array([hyp.nodePoses[k] for k in ids], float)
        ax.plot(poses[:, 0], poses[:, 1], "k.", ms=6, label="node poses")
        ax.set_title(f"{robot}: {len(ids)} nodes, {len(hyp.paths)} paths")
        ax.set_aspect("equal")
        lo, hi = np.vstack(mapped).min(0) - 0.5, np.vstack(mapped).max(0) + 0.5
        ax.set_xlim(lo[0], hi[0])
        ax.set_ylim(lo[1], hi[1])
        ax.set_xlabel("m")
        ax.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "global_maps.png", dpi=100)


if __name__ == "__main__":
    runs = Path(sys.argv[1])
    OUT.mkdir(parents=True, exist_ok=True)
    sim_frames(runs)
    local_maps(runs)
    global_maps(runs)
