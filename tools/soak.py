"""Long runs to find failures that bounded runs and tests miss. Run it yourself; it takes long.

Runs ``darkmapper run`` in a subprocess for each map and seed (``DARKMAPPER_SEED``), with a
timeout per run, and writes ``runs/soak/<timestamp>/summary.json``: per run the map, seed,
status (ok, error, timeout), node count, wall time, the command to reproduce it, and on a
failure the traceback and the last log lines. Each run's directory keeps its full output.

    .venv/bin/python tools/soak.py --max-poses 300 --seeds 0 1 2 --timeout 3600
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "darkmapper" / "data"
MAPS = ["curve_junction.txt", "short_dead_end.txt", "short_junction.txt"]
TRACEBACK = "Traceback (most recent call last):"


def run_one(map_file: str, seed: int, args: argparse.Namespace, out: Path) -> dict:
    run_dir = out / f"{Path(map_file).stem}_seed{seed}"
    argv = [sys.executable, "-m", "darkmapper.cli", "run", "--map", str(DATA / map_file)]
    argv += ["--max-poses", str(args.max_poses), "--out", str(run_dir), "--robot", args.robot]
    env = {**os.environ, "DARKMAPPER_SEED": str(seed), "MPLBACKEND": "Agg", "PYTHONUNBUFFERED": "1"}
    start = time.perf_counter()
    log = out / f"{run_dir.name}.log"
    with log.open("w") as f:
        try:
            proc = subprocess.run(
                argv, env=env, stdout=f, stderr=subprocess.STDOUT, timeout=args.timeout
            )
            status = "ok" if proc.returncode == 0 else "error"
        except subprocess.TimeoutExpired:
            status = "timeout"
    lines = log.read_text().splitlines()
    tb = lines[lines.index(TRACEBACK) :] if TRACEBACK in lines else []
    return {
        "map": map_file,
        "seed": seed,
        "status": status,
        "nodes": len(list(run_dir.glob("node*.json"))),
        "seconds": round(time.perf_counter() - start, 1),
        "reproduce": f"DARKMAPPER_SEED={seed} " + " ".join(argv),
        "traceback": tb,
        "last_lines": [] if status == "ok" else lines[-40:],
    }


def main() -> None:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--maps", nargs="+", default=MAPS, help="map files in src/darkmapper/data")
    p.add_argument("--seeds", nargs="+", type=int, default=[0, 1, 2])
    p.add_argument("--max-poses", type=int, default=300)
    p.add_argument("--timeout", type=float, default=3600.0, help="seconds per run")
    p.add_argument("--robot", default="arm", choices=["arm", "snake"])
    default_out = ROOT / "runs" / "soak" / time.strftime("%Y%m%d-%H%M%S")
    p.add_argument("--out", type=Path, default=default_out)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    results = []
    for map_file in args.maps:
        for seed in args.seeds:
            r = run_one(map_file, seed, args, args.out)
            results.append(r)
            print(f"{r['status']:8} {map_file} seed {seed}: {r['nodes']} nodes, {r['seconds']} s")
            if r["traceback"]:
                print("    " + r["traceback"][-1])
            (args.out / "summary.json").write_text(json.dumps(results, indent=2))
    failed = [r for r in results if r["status"] != "ok"]
    print(f"{len(results) - len(failed)} ok, {len(failed)} failed: {args.out / 'summary.json'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
