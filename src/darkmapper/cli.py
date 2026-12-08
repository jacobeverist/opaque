"""Command line: ``darkmapper run``.

Builds the robot (``ROBOTS``) in a wall map and steps the simulation until
the map has more than ``max_poses`` nodes. Plots and map state files are written into a run
directory (``runs/<timestamp>/`` by default) together with the config used.
"""

from __future__ import annotations

import argparse
import logging
import os
import sys
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

from darkmapper import config as cfg_mod
from darkmapper import output as run_output
from darkmapper.config import RunConfig
from darkmapper.robots import arm, ideal, snake

ROBOTS = {"arm": arm.build, "ideal": ideal.build, "snake": snake.build}


def build(cfg: RunConfig) -> Any:
    """The navigator of ``cfg.robot_type`` in the walls of ``cfg.map_file``. Its ``frames()``
    steps the simulator; ``body`` and ``truth`` are its ``darkmapper.robot.Body`` and
    ``GroundTruth``; ``sim`` and ``camera_body`` are for the viewer. The robot packages import
    the controller lazily: it pulls in matplotlib, which must get its backend first."""
    return ROBOTS[cfg.robot_type](cfg)


def run(navigator: Any, visualizers: list) -> None:
    """Step until the navigator ends the run (``RunFinished`` after ``max_poses`` nodes).
    ``navigator.frames()`` steps the simulator once per item and yields the joint errors."""
    from darkmapper.robot import RunFinished

    try:
        for errors in navigator.frames():
            for vis in visualizers:
                vis.update(errors)
    except RunFinished:
        print("finished: max_poses reached")
    finally:
        for vis in visualizers:
            vis.close()


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="darkmapper", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("run", help="explore a wall map and build a map")
    p.add_argument("--config", type=Path, help="TOML run config (see darkmapper.config)")
    p.add_argument("--map", dest="map_file", help="wall map file (default: the junction map)")
    p.add_argument("--max-poses", type=int, help="stop after this many nodes (+1)")
    p.add_argument("--num-particles", type=int, help="pose particles per map hypothesis")
    p.add_argument("--bloom", action=argparse.BooleanOptionalAction, default=None)
    p.add_argument("--bend", action=argparse.BooleanOptionalAction, default=None)
    p.add_argument("--start-offset", type=float, help="probe start displacement (m)")
    p.add_argument("--robot", dest="robot_type", choices=sorted(ROBOTS), help="default arm")
    p.add_argument("--out", type=Path, help="run directory (default runs/<timestamp>)")
    p.add_argument("--viewer", action="store_true", help="live MuJoCo viewer (macOS: mjpython)")
    p.add_argument("--realtime", action="store_true", help="with --viewer, simulated speed")
    p.add_argument("--record", help="write a video of the run (.mp4 or .gif)")
    p.add_argument("--record-every", type=int, default=4, help="video frame stride")
    p.add_argument("--rerun", help='rerun.io logging: "spawn" or a path to an .rrd file')
    p.add_argument("--plots", action="store_true", help="write debug plots and map snapshots")
    p.add_argument(
        "-v", "--verbose", action="store_true", help="print the mapping and control trace"
    )
    return parser


def config_from_args(args: argparse.Namespace) -> RunConfig:
    cfg = cfg_mod.load(args.config) if args.config else RunConfig()
    overrides = {
        k: getattr(args, k)
        for k in (
            "map_file",
            "max_poses",
            "num_particles",
            "bloom",
            "bend",
            "start_offset",
            "robot_type",
        )
        if getattr(args, k) is not None
    }
    if overrides.get("map_file"):
        overrides["map_file"] = str(Path(overrides["map_file"]).resolve())
    cfg = replace(cfg, **overrides)
    if cfg.robot_type not in ROBOTS:
        raise SystemExit(f"robot_type {cfg.robot_type!r}: not one of {sorted(ROBOTS)}")
    return cfg


def main(argv: list[str] | None = None) -> None:
    """Console entry point: ``darkmapper`` with ``argv``."""
    run_main(argv)


def run_main(argv: list[str] | None = None) -> Any:
    """Run ``darkmapper`` with ``argv``; returns the navigator (its ``mapGraph`` holds the map)."""
    args = _parser().parse_args(argv)
    cfg = config_from_args(args)
    # plots are only saved to files; a GUI backend fails when mjpython runs this off the main
    # thread for --viewer
    import matplotlib

    matplotlib.use("Agg")
    sys.setrecursionlimit(10000)
    run_output.set_plots(args.plots)

    out = args.out or Path("runs") / time.strftime("%Y%m%d-%H%M%S")
    record = str(Path(args.record).resolve()) if args.record else None
    rerun = args.rerun
    if rerun and rerun != "spawn":
        rerun = str(Path(rerun).resolve())
    out.mkdir(parents=True, exist_ok=True)
    os.chdir(out)  # the mapper writes plots and state files into the cwd
    Path("config.toml").write_text(cfg_mod.to_toml(cfg))
    # before the process pool starts: its workers take the level from the environment
    run_output.setup_logging(logging.DEBUG if args.verbose else logging.INFO, "run.log")
    print("run directory:", Path.cwd())

    navigator = build(cfg)
    visualizers: list = []
    sim, track = navigator.sim, navigator.camera_body
    if args.viewer:
        from darkmapper.viz import LiveViewer

        visualizers.append(LiveViewer(sim, realtime=args.realtime, segment=track))
    if record:
        from darkmapper.viz import VideoRecorder

        visualizers.append(VideoRecorder(sim, record, every=args.record_every, segment=track))
    if rerun:
        from darkmapper.viz.rerun_log import RerunLog

        visualizers.append(RerunLog(navigator, navigator.truth.walls(), rerun))
    run(navigator, visualizers)
    return navigator


if __name__ == "__main__":
    main()
