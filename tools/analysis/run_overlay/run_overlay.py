"""Global map of finished runs: each node's occupancy map placed at its mapped pose, over the true
walls, with the mapped and true node poses and the pose error.

The map frame starts at the robot's own estimate, not the world frame, so the mapped poses are
first aligned to the true ones: by default with the rigid transform that best fits all node
positions (least squares), or with ``--align node0`` by making node 0's mapped pose its true
pose (which carries node 0's own error into every node).

Reads a run directory as ``darkmapper run`` writes it: ``config.toml`` (the map file), the last
``mapStateSave_*.json`` (``nodePoses``, ``gndPoses`` of hypothesis 0) and ``nodeNNNN_occ.png``.

    .venv/bin/python tools/analysis/run_overlay/run_overlay.py out.png runs/ideal runs/arm

One panel per run, stacked; the pose errors are printed and in the panel titles.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from darkmapper import config
from darkmapper.mapping.map_user import PIXELSIZE
from darkmapper.perception.io import load_node
from darkmapper.perception.local_maps import FREE, Grid


def load_poses(run: Path) -> tuple[np.ndarray, np.ndarray]:
    """Mapped and true (x, y, angle) of every node, from the last saved map state."""
    state = json.loads(sorted(run.glob("mapStateSave_*.json"))[-1].read_text())

    def table(key: str) -> np.ndarray:
        return np.array([state[key][k] for k in sorted(state[key], key=int)], dtype=float)

    return table("nodePoses"), table("gndPoses")


def alignment(mapped: np.ndarray, true: np.ndarray, how: str) -> tuple[np.ndarray, np.ndarray]:
    """Rotation R and translation t with R @ p + t taking map-frame points to the world."""
    if how == "node0":
        a = true[0, 2] - mapped[0, 2]
        R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
        return R, true[0, :2] - R @ mapped[0, :2]
    pm, pt = mapped[:, :2].mean(0), true[:, :2].mean(0)
    U, _, Vt = np.linalg.svd((mapped[:, :2] - pm).T @ (true[:, :2] - pt))
    D = np.diag([1.0, np.sign(np.linalg.det(Vt.T @ U.T))])  # no reflection
    R = Vt.T @ D @ U.T
    return R, pt - R @ pm


def free_points(run: Path, node: int) -> np.ndarray:
    """Centres of the free pixels of a node's occupancy map in its node frame."""
    _, maps = load_node(run, node)
    occ = maps["occ"]
    n = occ.shape[0]
    grid = Grid(PIXELSIZE, (n - 1) * PIXELSIZE / 2)  # the map size whose num_pixel is n
    assert grid.num_pixel == n
    return grid.points(occ, FREE)


def wrap(a: np.ndarray) -> np.ndarray:
    return (a + np.pi) % (2 * np.pi) - np.pi


def draw(ax: plt.Axes, run: Path, how: str) -> dict[str, float]:
    cfg = config.load(run / "config.toml")
    mapped, true = load_poses(run)
    R, t = alignment(mapped, true, how)
    pts = []
    for node, (x, y, a) in enumerate(mapped):
        local = free_points(run, node)
        c, s = math.cos(a), math.sin(a)
        in_map = local @ np.array([[c, s], [-s, c]]) + [x, y]
        pts.append(in_map @ R.T + t)
    cloud = np.vstack(pts)
    poses = mapped[:, :2] @ R.T + t
    err = np.hypot(*(poses - true[:, :2]).T)
    yaw = np.degrees(np.abs(wrap(mapped[:, 2] + math.atan2(R[1, 0], R[0, 0]) - true[:, 2])))
    stats = {
        "nodes": len(mapped),
        "mean": float(err.mean()),
        "max": float(err.max()),
        "final": float(err[-1]),
        "yaw_max_deg": float(yaw.max()),
    }

    ax.scatter(cloud[:, 0], cloud[:, 1], s=1, c="#4a7fc1", alpha=0.15, lw=0)
    for wall in config.load_walls(cfg.map_file):
        w = np.asarray(wall, dtype=float)[:, :2]
        ax.plot(w[:, 0], w[:, 1], "k-", lw=1)
    ax.plot(true[:, 0], true[:, 1], "o-", c="0.4", ms=3, lw=0.8, label="true pose")
    ax.plot(poses[:, 0], poses[:, 1], "x-", c="#d1495b", ms=4, lw=0.8, label="mapped pose")
    ax.set_title(
        f"{run.name} ({cfg.robot_type}): {stats['nodes']} nodes, pose error mean "
        f"{stats['mean']:.3f} m, max {stats['max']:.3f} m, yaw max {stats['yaw_max_deg']:.1f} deg"
    )
    ax.set_xlim(cloud[:, 0].min() - 0.3, cloud[:, 0].max() + 0.3)
    ax.set_ylim(cloud[:, 1].min() - 0.3, cloud[:, 1].max() + 0.3)
    ax.set_aspect("equal")
    ax.legend(loc="lower right", fontsize=8)
    return stats


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("out", type=Path, help="image to write")
    p.add_argument("runs", type=Path, nargs="+", help="run directories")
    p.add_argument("--align", choices=("fit", "node0"), default="fit")
    args = p.parse_args()
    fig, axes = plt.subplots(len(args.runs), 1, figsize=(12, 4.5 * len(args.runs)), squeeze=False)
    for ax, run in zip(axes[:, 0], args.runs, strict=True):
        s = draw(ax, run, args.align)
        print(
            f"{run}: {s['nodes']} nodes, pose error mean {s['mean']:.3f} max {s['max']:.3f} "
            f"final {s['final']:.3f} m, yaw max {s['yaw_max_deg']:.1f} deg"
        )
    fig.tight_layout()
    fig.savefig(args.out, dpi=90)


if __name__ == "__main__":
    main()
