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

    fn_case("IsContained (per call)", "func", "IsContained", None)
    fn_case("computeMatchErrorP", "icp", "computeMatchErrorP", None)
    fn_case("matchPairs", "icp", "matchPairs", None)
    fn_case("ICPmin", "nelminICP", "ICPmin", None)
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
