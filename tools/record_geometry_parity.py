"""Record inputs, outputs and timings of the legacy Cython/C geometry functions.

Runs one bounded legacy run (``tools/record_fixtures.py``, 4 nodes, about 25 s) with
``tools/geometry_trace`` installed in every process, then writes
``tests/fixtures/geometry_parity.pkl.gz``:

    "baseline": {name: {"count", "seconds"}} summed over all processes of the run
    "samples":  {name: [(args, result), ...]} for IsContained, matchPairs, shapeCostC,
                computeMatchErrorP, ICPmin, ICPcost, ICPbyPose, pointCost (subsampled)
    "transform_log": [(method, args, result), ...] from the first Transform instance
    "stability_seq", "refnode_seq": synthetic call sequences with Cython results

The pickle holds only lists, tuples, floats, ints and strings. Run while the Cython modules
still exist; the replacements are tested against this file after the modules are deleted.
``transform``, ``stability``, ``reference`` and ``func`` were deleted in phase 5, so rerunning this
needs a checkout from before that commit.

    .venv/bin/python tools/record_geometry_parity.py [--out PATH] [--trace DIR]
"""

from __future__ import annotations

import argparse
import glob
import gzip
import os
import pickle
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
DEFAULT_OUT = ROOT / "tests" / "fixtures" / "geometry_parity.pkl.gz"
KEEP = {
    "IsContained": 400,
    "computeMatchErrorP": 400,
    "matchPairs": 12,
    "shapeCostC": 30,
    "ICPmin": 24,
    "ICPcost": 24,
    "ICPbyPose": 24,
    "pointCost": 24,
}
TRANSFORM_LOG = 4000


def run_traced(trace_dir: Path) -> None:
    env = dict(os.environ)
    env.update(
        DM_GEOM_TRACE=str(trace_dir),
        DM_GEOM_SRC=str(SRC),
        PYTHONPATH=str(ROOT / "tools" / "geometry_trace"),
    )
    out = trace_dir / "fixtures"
    cmd = [sys.executable, str(ROOT / "tools" / "record_fixtures.py"), "--out", str(out)]
    subprocess.run(cmd, env=env, check=True, timeout=300)


def merge(trace_dir: Path) -> dict[str, dict[str, Any]]:
    merged: dict[str, dict[str, Any]] = {}
    for f in sorted(glob.glob(str(trace_dir / "trace_*.pkl"))):
        with open(f, "rb") as fh:
            data = pickle.load(fh)
        for name, e in data.items():
            m = merged.setdefault(name, {"count": 0, "seconds": 0.0, "samples": []})
            m["count"] += e["count"]
            m["seconds"] += e["seconds"]
            m["samples"].extend(e["samples"])
    return merged


def subsample(items: list, n: int) -> list:
    if len(items) <= n:
        return items
    step = len(items) / n
    return [items[int(i * step)] for i in range(n)]


def stability_sequence() -> list:
    """addData streams for ValueStability with the Cython results after every call."""
    from stability import ValueStability

    rng = random.Random(0)
    seqs = []
    for thresh, size in [(0.0001, 20), (0.001, 2), (0.01, 20)]:
        vs = ValueStability(thresh, size)
        calls = []
        value = 0.0
        for k in range(300):
            # drifting value with quiet stretches, so the variance crosses the threshold
            value += rng.gauss(0, 0.05 if (k // 40) % 2 else 0.001)
            calls.append(("addData", value, vs.addData(value)))
            calls.append(
                ("state", None, (vs.isStable(), vs.getMean(), vs.getVar(), vs.getSampleCount()))
            )
            if k == 150:
                vs.reset()
                calls.append(("reset", None, None))
        seqs.append(((thresh, size), calls))
    return seqs


def refnode_sequence() -> list:
    """RefNode streams with the Cython results after every call."""
    from reference import RefNode

    rng = random.Random(1)
    seqs = []
    for jid in [0, 3, 4, 17, 36, 38]:
        joints = [rng.uniform(-1, 1) for _ in range(39)]
        node = RefNode(5, jid, 1.0, -2.0, 0.3, 39, joints)
        calls = []
        cur = list(joints)
        for _ in range(60):
            cur = [a + rng.gauss(0, 0.01) for a in cur]
            node.updateTime()
            err = node.computeStabilityError(cur)
            state = (
                node.getStabilityError(),
                node.getMaxStabilityError(),
                node.getAvgStabilityError(),
                node.isMaxErrorReached(),
            )
            calls.append((list(cur), err, state))
        seqs.append(((5, jid, 1.0, -2.0, 0.3, 39, joints), calls))
    return seqs


def transform_grid() -> list:
    """getJointFromJoint for every (origin, target) pair in -1..39 on random postures."""
    from transform import Transform

    rng = random.Random(2)
    out = []
    for _ in range(3):
        joints = [rng.uniform(-1.2, 1.2) for _ in range(39)]
        t = Transform()
        t.setJoints(joints)
        origin = [rng.uniform(-2, 2), rng.uniform(-2, 2), rng.uniform(-3, 3)]
        res = {}
        for o in range(-1, 40):
            for g in range(-1, 40):
                res[(o, g)] = list(t.getJointFromJoint(list(origin), o, g))
        out.append((joints, origin, res))
    return out


def icp_variants(samples: list) -> list:
    """nelminICP results on recorded ICPmin inputs, for each entry point."""
    import nelminICP

    rng = random.Random(3)
    out = []
    for args, _ in samples:
        pairs, n_pairs, init, u_high, u_low, poses1, poses2, n_poses = args
        k = 3 * int(min(max(init[0], 0.0), 0.999) * (n_poses - 1))
        pose1 = list(poses1[k : k + 3])
        ang_nom, ang_lim = init[2], rng.choice([0.2, 1e100])
        out.append(
            {
                "args": args,
                "ICPmin": nelminICP.ICPmin(*args),
                "ICPcost": nelminICP.ICPcost(*args),
                "ICPbyPose": nelminICP.ICPbyPose(
                    pairs, n_pairs, init, ang_nom, ang_lim, u_high, u_low, pose1, poses2, n_poses
                ),
                "pointCost": nelminICP.pointCost(
                    pairs, n_pairs, init, ang_nom, ang_lim, u_high, u_low, pose1, poses2, n_poses
                ),
                "byPoseArgs": (ang_nom, ang_lim, pose1),
            }
        )
    return out


def graph_cases() -> list:
    """Graph specs (nodes, weighted edges, deleted nodes, roots) with python-graph results."""
    import math

    import graph

    rng = random.Random(5)
    specs = []
    for k in range(12):
        size = rng.choice([6, 10, 16])
        cells = [(i, j) for i in range(size) for j in range(size) if rng.random() < 0.55]
        rng.shuffle(cells)
        weight = ["unit", "euclid", "float"][k % 3]
        edges = []
        for i, j in cells:
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    q = (i + di, j + dj)
                    if q != (i, j) and q in cells:
                        if weight == "unit":
                            w = 1
                        elif weight == "euclid":
                            w = math.hypot(di, dj)
                        else:
                            w = rng.choice([0.5, 1.0, 1.5, rng.random()])
                        edges.append(((i, j), q, w))
        dele = rng.sample(cells, min(3, len(cells)))
        specs.append((cells, edges, dele))
    out = []
    for cells, edges, dele in specs:
        g = graph.graph()
        for c in cells:
            g.add_node(c, [])
        for u, v, w in edges:
            g.add_edge(u, v, wt=w)
        before = g.minimal_spanning_tree()
        for c in dele:
            g.del_node(c)
        left = g.nodes()
        res = {
            "mst_before": list(before.items()),
            "mst_after": list(g.minimal_spanning_tree().items()),
            "mst_root": list(g.minimal_spanning_tree(left[len(left) // 2]).items()) if left else [],
            "sp": [
                (s, list(t[0].items()), list(t[1].items()))
                for s in left[:3]
                for t in [g.shortest_path(s)]
            ],
            "edges": g.edges(),
        }
        out.append(((cells, edges, dele), res))
    return out


def add_icp_variants(path: Path) -> None:
    """Add "icp_variants" to an existing fixture (the other recorders need deleted modules)."""
    with gzip.open(path, "rb") as f:
        data = pickle.load(f)
    data["icp_variants"] = icp_variants(data["samples"]["ICPmin"])
    with gzip.open(path, "wb") as f:
        pickle.dump(data, f, protocol=4)
    print(f"added {len(data['icp_variants'])} icp variant records to {path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--trace", type=Path, help="reuse an existing trace directory")
    parser.add_argument("--add-icp", action="store_true", help="only add icp_variants to --out")
    parser.add_argument("--add-graph", action="store_true", help="only add graph_cases to --out")
    opts = parser.parse_args()
    sys.path[1:1] = [str(SRC / "modules"), str(SRC / "modules" / "nelmin")]
    if opts.add_icp:
        add_icp_variants(opts.out)
        return
    if opts.add_graph:
        with gzip.open(opts.out, "rb") as f:
            data = pickle.load(f)
        data["graph_cases"] = graph_cases()
        with gzip.open(opts.out, "wb") as f:
            pickle.dump(data, f, protocol=4)
        print(f"added {len(data['graph_cases'])} graph cases to {opts.out}")
        return

    trace_dir = opts.trace
    if trace_dir is None:
        trace_dir = Path(tempfile.mkdtemp(prefix="darkmapper_geomtrace_"))
        run_traced(trace_dir)
    merged = merge(trace_dir)

    data = {
        "baseline": {k: {"count": v["count"], "seconds": v["seconds"]} for k, v in merged.items()},
        "samples": {k: subsample(merged[k]["samples"], n) for k, n in KEEP.items() if k in merged},
        "transform_log": merged["Transform"]["samples"][:TRANSFORM_LOG],
        "stability_seq": stability_sequence(),
        "refnode_seq": refnode_sequence(),
        "transform_grid": transform_grid(),
        "graph_cases": graph_cases(),
        "icp_variants": icp_variants(subsample(merged["ICPmin"]["samples"], KEEP["ICPmin"])),
    }
    opts.out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(opts.out, "wb") as f:
        pickle.dump(data, f, protocol=4)
    print(f"wrote {opts.out} ({opts.out.stat().st_size // 1024} KB)")
    for k, v in sorted(data["baseline"].items(), key=lambda kv: -kv[1]["seconds"]):
        per = v["seconds"] / max(v["count"], 1) * 1e6
        print(f"  {k:20s} {v['count']:9d} calls  {v['seconds'] * 1e3:8.1f} ms  {per:7.2f} us/call")


if __name__ == "__main__":
    main()
