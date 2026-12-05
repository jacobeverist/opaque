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


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--trace", type=Path, help="reuse an existing trace directory")
    opts = parser.parse_args()
    sys.path[1:1] = [str(SRC / "modules"), str(SRC / "modules" / "nelmin")]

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
