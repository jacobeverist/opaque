"""Two diagnoses for CONTACT_METHODS.md ("D2 false alarms on the long-link arm", "Node
misplacement on the room and y_junction routes").

  d2 RUN_DIR...      D2 recall and false alarms per threshold, with the observer's integral by the
                     right-endpoint rule (methods.momentum_residual) and by the trapezoid rule
  pairs ROUTES_DIR   per route, stops whose two nodes are more than 5 cm apart in the true or the
                     mapped GPAC poses, and the paths holding each node of such a stop

Truth is read for scoring only, as in evaluate.py.
"""
from __future__ import annotations

import argparse
import inspect
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import methods as M  # noqa: E402

from darkmapper.sim.mujoco_arm import ArmParams  # noqa: E402

WINDOW = 5


def _trapezoid():
    """methods.momentum_residual with the applied torques integrated by the trapezoid rule."""
    src = inspect.getsource(M.momentum_residual).replace("def momentum_residual(", "def trap(")
    old = """        integral += (act[t] + data.qfrc_passive[arm] - data.qfrc_bias[arm] + mdot_v + r[t - 1]
                     if t else act[t] + data.qfrc_passive[arm] - data.qfrc_bias[arm]) * dt"""
    new = """        f_now = act[t] + data.qfrc_passive[arm] - data.qfrc_bias[arm]
        f_avg = f_now if t == 0 else 0.5 * (f_now + f_prev)
        f_prev = f_now
        integral += (f_avg + mdot_v + r[t - 1] if t else f_avg) * dt"""
    assert old in src, "methods.momentum_residual changed: update diagnose._trapezoid"
    ns = vars(M).copy()
    exec(src.replace(old, new), ns)
    return ns["trap"]


def d2(run_dirs: list[Path], k_obs: float = 20.0) -> None:
    rules = (("right", M.momentum_residual), ("trapezoid", _trapezoid()))
    for R in run_dirs:
        s = dict(np.load(R / "sensors.npz"))
        t = dict(np.load(R / "truth.npz"))
        man = json.loads((R / "manifest.json").read_text())
        p = ArmParams(**man["params"])
        sv = man["servo"]
        n = p.num_links
        for name, fn in rules:
            top, vals, touch = 0.0, [], []
            for r in man["runs"]:
                run, lo = r["run"], (0 if r["face"] else n)
                idx = np.flatnonzero(s["run"] == run)
                obs = fn(p, s["actual"][idx], s["odometry"][idx], s["command"][idx], sv, k_obs)
                ends = s["end_frame"][s["end_run"] == run]
                v = np.array([np.abs(obs[f - WINDOW: f, lo: lo + n]).min(0).max() for f in ends])
                if r["no_walls"]:
                    top = max(top, float(v.max()))
                    continue
                sw = t["link_contact"][idx, lo: lo + n].any(1)
                vals.append(v)
                touch.append(np.array([sw[f - WINDOW: f].any() for f in ends]))
            v, tt = np.concatenate(vals), np.concatenate(touch)
            rule = float(np.floor(top * 10 + 1) / 10)  # evaluate.d2_threshold
            print(f"{R.name} {name}: no-wall end maximum {top:.3f} N m, threshold {rule} N m, "
                  f"{tt.sum()} touching and {(~tt).sum()} non-touching ends")
            for th in sorted({rule, 0.1, 0.15, 0.2, 0.3}):
                print(f"  {th:.2f} N m: recall {(v[tt] > th).mean():.3f}, "
                      f"false alarms {(v[~tt] > th).sum()}")


def pairs(routes_dir: Path) -> None:
    routes = json.loads((routes_dir / "routes.json").read_text())
    for k, route in enumerate(sorted(d for d in routes_dir.iterdir() if (d / "run").is_dir())):
        saves = [json.loads(f.read_text()) for f in sorted((route / "run").glob("mapStateSave_*.json"))]
        d = saves[-1]
        # the paths holding each node, over all saves (a later merge can join them again)
        path_of: dict[int, list[str]] = {}
        for sv in saves:
            for pid, pc in sv["pathClasses"].items():
                for i in pc["nodeSet"]:
                    if pid not in path_of.setdefault(i, []):
                        path_of[i].append(pid)
        ids = sorted(int(i) for i in d["nodePoses"])
        rows = []
        for a in ids[::2]:
            gap = {key: float(np.linalg.norm(np.subtract(d[key][str(a)][:2], d[key][str(a + 1)][:2])))
                   for key in ("gndPoses", "nodePoses")}
            if max(gap.values()) > 0.05:
                rows.append(f"stop [{a}, {a + 1}] true {gap['gndPoses']:.2f} m, mapped "
                            f"{gap['nodePoses']:.2f} m, paths {'/'.join(path_of[a])} and {'/'.join(path_of[a + 1])}")
        print(f"{route.name} {routes[k]['map']}: " + ("; ".join(rows) or "no split stops"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("d2")
    a.add_argument("runs", nargs="+", type=Path)
    b = sub.add_parser("pairs")
    b.add_argument("routes", type=Path)
    args = ap.parse_args()
    d2(args.runs) if args.cmd == "d2" else pairs(args.routes)


if __name__ == "__main__":
    main()
