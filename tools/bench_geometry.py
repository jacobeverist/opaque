"""Time the legacy Cython/C geometry functions and their replacements on recorded inputs.

Inputs come from ``tests/fixtures/geometry_parity.pkl.gz`` (``tools/record_geometry_parity.py``).
Each case times the legacy call site and the replacement on the same inputs and prints the
median time per input and the ratio replacement / legacy. Cases whose legacy module is no longer
importable print the replacement time only. Functions that the legacy code calls once per point or
per joint are compared at the call site (the loop around them), because a single call costs less
than a Python function call.

    .venv/bin/python tools/bench_geometry.py [--repeat N]
"""

from __future__ import annotations

import argparse
import gzip
import math
import pickle
import statistics
import sys
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
FIXTURE = ROOT / "tests" / "fixtures" / "geometry_parity.pkl.gz"

Case = tuple[str, list[Any], Callable[[Any], Any] | None, Callable[[Any], Any] | None]


def load() -> dict[str, Any]:
    with gzip.open(FIXTURE, "rb") as f:
        return pickle.load(f)


def _legacy(module: str, name: str) -> Any:
    try:
        return getattr(__import__(module), name)
    except ImportError:
        return None


def cases(data: dict[str, Any]) -> list[Case]:
    s = data["samples"]
    out: list[Case] = []

    def fn_case(label: str, module: str, name: str, new: Callable[..., Any] | None) -> None:
        legacy = _legacy(module, name)
        inputs = [args for args, _ in s.get(name, [])]
        if not inputs:
            return
        out.append(
            (
                label,
                inputs,
                (lambda a: legacy(*a)) if legacy else None,
                (lambda a: new(*a)) if new else None,
            )
        )

    out.extend(call_site_cases(data))
    from darkmapper.mapping import icp_compat

    fn_case("matchPairs", "icp", "matchPairs", icp_compat.matchPairs)
    fn_case("ICPmin", "nelminICP", "ICPmin", icp_compat.ICPmin)

    # match errors of all pairs: legacy loop with computeMatchErrorP per pair, new matchErrors
    pair_sets = [icp_compat.matchPairs(*args) for args, _ in s["matchPairs"]]
    cmep = _legacy("icp", "computeMatchErrorP")

    def legacy_errors(pairs: Any) -> Any:
        vals = []
        for a, b, ca, cb in pairs:
            c = [ca[0][0], ca[0][1], ca[1][0], ca[1][1]]
            d = [cb[0][0], cb[0][1], cb[1][0], cb[1][1]]
            vals.append(cmep([0.1, 0.0, 0.2], [a[0], a[1]], [b[0], b[1]], c, d))
        return vals

    def new_errors(pairs: Any) -> Any:
        return icp_compat.matchErrors([0.1, 0.0, 0.2], pairs)

    out.append(("match errors, all pairs", pair_sets, legacy_errors if cmep else None, new_errors))
    return out


def call_site_cases(data: dict[str, Any]) -> list[Case]:
    """Legacy call sites: one frame of joint poses, one frame of stability updates, RefNode
    updates, and one quad fill of an occupancy map."""
    import numpy as np
    from PIL import Image

    sys.path.insert(1, str(SRC))
    from darkmapper.estimation.ref_node import RefNode as PyRefNode
    from darkmapper.geometry.chain import ChainFrames
    from darkmapper.perception.local_maps import Grid, fill_quad
    from darkmapper.perception.stability import JointStability

    out: list[Case] = []
    rng = np.random.default_rng(0)

    # joint poses: setJoints, then one origin joint to all 39 joints (LocalNode, TestNavigation)
    postures = [rng.uniform(-1, 1, 39).tolist() for _ in range(50)]
    Transform = _legacy("transform", "Transform")

    def legacy_chain(q: list[float]) -> Any:
        t = Transform()
        t.setJoints(q)
        return [t.getJointFromJoint([0.0, 0.0, 0.0], 19, j) for j in range(39)]

    def new_chain(q: list[float]) -> Any:
        return ChainFrames(q, 0.15).joint_poses([0.0, 0.0, 0.0], 19)[1:40].tolist()

    out.append(
        ("joint poses, 1 frame x 39", postures, legacy_chain if Transform else None, new_chain)
    )

    # stability: AverageContacts per frame, 39 addData then 39 isStable
    ValueStability = _legacy("stability", "ValueStability")
    frames = [rng.normal(0, 0.01, 39).tolist() for _ in range(200)]
    legacy_vs = [ValueStability(0.001, 20) for _ in range(39)] if ValueStability else []
    new_vs = JointStability(39, 0.001)

    def legacy_stab(v: list[float]) -> Any:
        for i in range(39):
            legacy_vs[i].addData(v[i])
        return [legacy_vs[j].isStable() for j in range(39)]

    def new_stab(v: list[float]) -> Any:
        new_vs.add(v)
        return new_vs.is_stable()

    out.append(
        ("joint stability, 1 frame x 39", frames, legacy_stab if ValueStability else None, new_stab)
    )

    # RefNode: computeStabilityError + isMaxErrorReached per active node per frame
    CRefNode = _legacy("reference", "RefNode")
    joints0 = rng.uniform(-1, 1, 39).tolist()
    c_nodes = [CRefNode(1, j, 0.0, 0.0, 0.0, 39, joints0) for j in range(39)] if CRefNode else []
    from darkmapper.estimation.ref_node import RefErrors

    ref_errors = RefErrors(39)
    for j in range(39):
        ref_errors.attach(j, PyRefNode(1, j, 0.0, 0.0, 0.0, 39, joints0))
    active = [True] * 39

    def legacy_ref(q: list[float]) -> Any:
        return [(n.computeStabilityError(q), n.isMaxErrorReached()) for n in c_nodes]

    def new_ref(q: list[float]) -> Any:
        ref_errors.update(q, active)
        reached = ref_errors.reached
        return [reached[j] for j in range(39)]

    out.append(("RefNode, 39 nodes x 1 frame", postures, legacy_ref if CRefNode else None, new_ref))

    # quad fill: LocalOccMap.fillOpen on recorded polygons
    quads = list({tuple(map(tuple, q)) for (q, _), _ in data["samples"]["IsContained"]})
    IsContained = _legacy("func", "IsContained")
    num_pixel, pixel_size, div_pix = 401, 0.05, 40.0
    img = Image.new("L", (num_pixel, num_pixel), 127)
    px = img.load()

    def legacy_fill(q: Any) -> None:
        xs = [p[0] for p in q]
        ys = [p[1] for p in q]
        lo_x = int(math.floor(min(xs) * div_pix)) + num_pixel // 2 + 1
        hi_x = int(math.floor(max(xs) * div_pix)) + num_pixel // 2 + 1
        lo_y = int(math.floor(min(ys) * div_pix)) + num_pixel // 2 + 1
        hi_y = int(math.floor(max(ys) * div_pix)) + num_pixel // 2 + 1
        for i in range(lo_x, hi_x + 1):
            for j in range(lo_y, hi_y + 1):
                point = [
                    (i - num_pixel // 2 - 1) * (pixel_size / 2.0) + pixel_size / 2.0,
                    (j - num_pixel // 2 - 1) * (pixel_size / 2.0) + pixel_size / 2.0,
                ]
                if IsContained(q, point):
                    px[i, j] = 255

    grid = Grid(pixel_size, 10.0)
    arr = grid.blank(127)

    def new_fill(q: Any) -> None:
        fill_quad(arr, list(q), grid)

    out.append(("occupancy quad fill", quads, legacy_fill if IsContained else None, new_fill))
    return out


def time_per_input(fn: Callable[[Any], Any], inputs: list[Any], repeat: int) -> float:
    """Median over repeats of the mean time per input, in seconds."""
    for a in inputs[: min(3, len(inputs))]:
        fn(a)  # warm-up (numba compile, caches)
    runs = []
    for _ in range(repeat):
        t0 = time.perf_counter()
        for a in inputs:
            fn(a)
        runs.append((time.perf_counter() - t0) / len(inputs))
    return statistics.median(runs)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", type=int, default=5)
    opts = parser.parse_args()
    sys.path[1:1] = [str(SRC / "modules"), str(SRC / "modules" / "nelmin")]
    data = load()
    print(f"{'case':34s} {'legacy us':>11s} {'new us':>11s} {'ratio':>7s}")
    for label, inputs, legacy, new in cases(data):
        lt = time_per_input(legacy, inputs, opts.repeat) if legacy else None
        nt = time_per_input(new, inputs, opts.repeat) if new else None
        ratio = f"{nt / lt:7.2f}" if lt and nt else f"{'-':>7s}"
        lts = f"{lt * 1e6:11.2f}" if lt else f"{'-':>11s}"
        nts = f"{nt * 1e6:11.2f}" if nt else f"{'-':>11s}"
        print(f"{label:34s} {lts} {nts} {ratio}")


if __name__ == "__main__":
    main()
