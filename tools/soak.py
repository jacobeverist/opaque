"""Long runs to find failures that bounded runs and tests miss. Run it yourself; it takes long.

Runs ``darkmapper run`` in a subprocess for each map and seed (``DARKMAPPER_SEED``), with a
timeout per run, and writes ``runs/soak/<timestamp>/summary.json``: per run the map, seed,
status (ok, error, os_error, timeout), node count, the fallback counts by kind (the run's
``fallbacks.json``), wall time, the command to reproduce it, and on a failure the traceback and
the last log lines. A run that times out writes every thread's stack to its log first
(``DARKMAPPER_HANG_DUMP``). ``--strict`` runs with ``DARKMAPPER_STRICT=1``: every fallback
raises, so each one shows as an error with its traceback. The soak stops before a run when the
disk has less than ``--min-free-gb`` free: a full disk fails every later run.

Each run's directory keeps its full output, except that a run that ends ok keeps only its last
saved mapper state (``--keep-states`` keeps them all).

    .venv/bin/python tools/soak.py --max-poses 300 --seeds 0 1 2 --timeout 3600
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "darkmapper" / "data"
MAPS = ["curve_junction.txt", "short_dead_end.txt", "short_junction.txt"]
TRACEBACK = "Traceback (most recent call last):"
OS_ERROR_EXIT = 3  # darkmapper.cli.OS_ERROR_EXIT
HANG_MARGIN = 0.9  # stacks are dumped at this fraction of the timeout


def kill_tree(proc: subprocess.Popen) -> None:
    """Stop a run and its process pool workers.

    Killing only the run left its spawned pool workers running after a timeout, each still
    using a core, which slowed every later run of the soak.
    """
    if os.name == "nt":
        subprocess.run(
            ["taskkill", "/T", "/F", "/PID", str(proc.pid)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
    else:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    proc.kill()
    proc.wait()


def prune_states(run_dir: Path) -> None:
    """Keep only the last stop's saved mapper state of a run that ended well.

    ``stateSave_<stop>.json`` and ``mapStateSave_<hyp>_<stop>.json`` are written at every
    stop, about 600 MB in a 300-pose run; a failed run keeps them all for debugging.
    """
    saves = sorted(run_dir.glob("stateSave_*.json"))
    if not saves:
        return
    last = saves[-1].stem.split("_")[-1]
    for path in saves[:-1]:
        path.unlink()
    for path in run_dir.glob("mapStateSave_*.json"):
        if path.stem.split("_")[-1] != last:
            path.unlink()


def read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return {}


def free_gb(path: Path) -> float:
    return shutil.disk_usage(path).free / 1e9


def run_one(map_file: str, seed: int, args: argparse.Namespace, out: Path) -> dict:
    run_dir = out / f"{Path(map_file).stem}_seed{seed}"
    argv = [sys.executable, "-m", "darkmapper.cli", "run", "--map", str(DATA / map_file)]
    argv += ["--max-poses", str(args.max_poses), "--out", str(run_dir), "--robot", args.robot]
    if args.config:
        argv += ["--config", str(args.config.resolve())]
    env = {
        **os.environ,
        "DARKMAPPER_SEED": str(seed),
        "MPLBACKEND": "Agg",
        "PYTHONUNBUFFERED": "1",
        "DARKMAPPER_HANG_DUMP": str(HANG_MARGIN * args.timeout),
        "DARKMAPPER_STRICT": "1" if args.strict else "0",
    }
    start = time.perf_counter()
    log = out / f"{run_dir.name}.log"
    with log.open("w") as f:
        # A new process group, so a timeout can stop the run's pool workers with it.
        proc = subprocess.Popen(
            argv, env=env, stdout=f, stderr=subprocess.STDOUT, start_new_session=os.name != "nt"
        )
        try:
            code = proc.wait(timeout=args.timeout)
            status = {0: "ok", OS_ERROR_EXIT: "os_error"}.get(code, "error")
        except subprocess.TimeoutExpired:
            kill_tree(proc)
            status = "timeout"
    if status == "ok" and not args.keep_states:
        prune_states(run_dir)
    lines = log.read_text().splitlines()
    tb = lines[lines.index(TRACEBACK) :] if TRACEBACK in lines else []
    return {
        "map": map_file,
        "seed": seed,
        "status": status,
        "nodes": len(list(run_dir.glob("node*.json"))),
        "fallbacks": read_json(run_dir / "fallbacks.json").get("counts", {}),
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
    p.add_argument("--robot", default="arm", choices=["arm", "ideal", "longarm", "snake"])
    p.add_argument("--strict", action="store_true", help="every fallback raises")
    p.add_argument(
        "--config", type=Path, help="run config, e.g. with [arm.randomize] enabled = true"
    )
    p.add_argument("--min-free-gb", type=float, default=2.0, help="stop below this much free disk")
    p.add_argument(
        "--keep-states",
        action="store_true",
        help="keep every stop's saved mapper state of runs that end ok (default: the last only)",
    )
    default_out = ROOT / "runs" / "soak" / time.strftime("%Y%m%d-%H%M%S")
    p.add_argument("--out", type=Path, default=default_out)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    results = []
    for map_file in args.maps:
        for seed in args.seeds:
            if free_gb(args.out) < args.min_free_gb:
                print(f"stopping: {free_gb(args.out):.1f} GB free, below --min-free-gb")
                break
            r = run_one(map_file, seed, args, args.out)
            results.append(r)
            fb = ", ".join(f"{k} {v}" for k, v in sorted(r["fallbacks"].items()))
            print(
                f"{r['status']:8} {map_file} seed {seed}: {r['nodes']} nodes, {r['seconds']} s"
                + (f"; fallbacks: {fb}" if fb else "")
            )
            if r["traceback"]:
                print("    " + r["traceback"][-1])
            (args.out / "summary.json").write_text(json.dumps(results, indent=2))
    failed = [r for r in results if r["status"] != "ok"]
    print(f"{len(results) - len(failed)} ok, {len(failed)} failed: {args.out / 'summary.json'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
