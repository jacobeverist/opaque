"""Command line: ``darkmapper run``.

Builds the robot (``ROBOTS``) in a wall map and steps the simulation until
the map has more than ``max_poses`` nodes. Plots and map state files are written into a run
directory (``runs/<timestamp>/`` by default) together with the config used.

The run ends with ``run_status.json`` (``finished``, ``error``, ``os_error`` or ``interrupted``,
with the exception) and ``fallbacks.json`` (``darkmapper.fallbacks``). A bug ends the run with
its traceback and exit code 1; an OS error (a full disk, a lost pool worker, no memory) with exit
code 3.
"""

from __future__ import annotations

import argparse
import faulthandler
import json
import logging
import os
import sys
import time
import traceback
from concurrent.futures.process import BrokenProcessPool
from dataclasses import asdict, is_dataclass, replace
from pathlib import Path
from typing import Any

from darkmapper import config as cfg_mod
from darkmapper import fallbacks
from darkmapper import output as run_output
from darkmapper.config import RunConfig
from darkmapper.robots import arm, ideal, longarm, snake

ROBOTS = {"arm": arm.build, "ideal": ideal.build, "longarm": longarm.build, "snake": snake.build}

logger = logging.getLogger(__name__)

OS_ERRORS = (OSError, MemoryError, BrokenProcessPool)
OS_ERROR_EXIT = 3
# seconds; when set, every thread's stack is written to stderr after this long, so a run that a
# supervisor (tools/soak.py) kills for taking too long leaves where it was
HANG_DUMP_ENV = "DARKMAPPER_HANG_DUMP"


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
    e = sub.add_parser(
        "export-model", help="write the arm robot's MuJoCo model (MJCF, no walls) to a file"
    )
    e.add_argument("--robot", dest="robot_type", choices=["arm", "longarm"], default="arm")
    e.add_argument("--config", type=Path, help="TOML run config (its [arm] or [longarm] table)")
    e.add_argument("--out", type=Path, required=True, help="MJCF file to write")
    v = sub.add_parser(
        "evidence", help="show the evidence and truth a run saved (node<k>_*.npz) in rerun"
    )
    v.add_argument("run_dir", type=Path, help="run directory")
    v.add_argument(
        "--rerun", default="spawn", help='"spawn" (desktop viewer, default) or a .rrd file'
    )
    p = sub.add_parser("run", help="explore a wall map and build a map")
    p.add_argument("--config", type=Path, help="TOML run config (see darkmapper.config)")
    p.add_argument("--map", dest="map_file", help="wall map file (default: the junction map)")
    p.add_argument(
        "--tree",
        dest="tree_file",
        help="behaviour tree file, BehaviorTree.CPP v4 XML as Groot2 saves it "
        "(default: darkmapper/data/explore.xml)",
    )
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
    p.add_argument(
        "--rerun",
        help='rerun.io logging: "spawn" (desktop viewer), "web" (web viewer, in the --control '
        "page when given) or a path to an .rrd file",
    )
    p.add_argument(
        "--control",
        action="store_true",
        help="a browser page to pause and step the run (starts paused; darkmapper.viz.control)",
    )
    p.add_argument("--plots", action="store_true", help="write debug plots and map snapshots")
    p.add_argument(
        "--strict", action="store_true", help="raise instead of recovering (darkmapper.fallbacks)"
    )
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
            "tree_file",
            "max_poses",
            "num_particles",
            "bloom",
            "bend",
            "start_offset",
            "robot_type",
        )
        if getattr(args, k) is not None
    }
    for k in ("map_file", "tree_file"):
        if overrides.get(k):
            overrides[k] = str(Path(overrides[k]).resolve())
    cfg = replace(cfg, **overrides)
    if cfg.robot_type not in ROBOTS:
        raise SystemExit(f"robot_type {cfg.robot_type!r}: not one of {sorted(ROBOTS)}")
    if cfg.cortex.enabled and cfg.robot_type == "snake":
        raise SystemExit("[cortex] needs a robot with one base pose per stop, not the snake")
    return cfg


def main(argv: list[str] | None = None) -> None:
    """Console entry point: ``darkmapper`` with ``argv``."""
    run_main(argv)


def run_main(argv: list[str] | None = None) -> Any:
    """Run ``darkmapper`` with ``argv``; returns the navigator (its ``mapGraph`` holds the map)."""
    args = _parser().parse_args(argv)
    if args.command == "export-model":
        return export_model(args)
    if args.command == "evidence":
        from darkmapper.viz.rerun_log import view_run

        return view_run(args.run_dir, args.rerun)
    cfg = config_from_args(args)
    # plots are only saved to files; a GUI backend fails when mjpython runs this off the main
    # thread for --viewer
    import matplotlib

    matplotlib.use("Agg")
    sys.setrecursionlimit(10000)
    run_output.set_plots(args.plots)
    if args.strict:
        fallbacks.set_strict(True)
    fallbacks.clear()

    out = args.out or Path("runs") / time.strftime("%Y%m%d-%H%M%S")
    record = str(Path(args.record).resolve()) if args.record else None
    rerun = args.rerun
    if rerun and rerun not in ("spawn", "web"):
        rerun = str(Path(rerun).resolve())
    out.mkdir(parents=True, exist_ok=True)
    os.chdir(out)  # the mapper writes plots and state files into the cwd
    Path("config.toml").write_text(cfg_mod.to_toml(cfg))
    # before the process pool starts: its workers take the level from the environment
    run_output.setup_logging(logging.DEBUG if args.verbose else logging.INFO, "run.log")
    print("run directory:", Path.cwd())
    hang = os.environ.get(HANG_DUMP_ENV)
    if hang:
        faulthandler.dump_traceback_later(float(hang), exit=False)

    navigator = None
    try:
        navigator = build(cfg)
        _write_sim_params(navigator)
        run(navigator, _visualizers(navigator, args, record, rerun))
    except OS_ERRORS as err:
        logger.error("run stopped by an OS error: %s", err, exc_info=True)
        write_status("os_error", navigator, err)
        from darkmapper.mapping import pool

        pool.shutdown()
        raise SystemExit(OS_ERROR_EXIT) from err
    except KeyboardInterrupt as err:
        write_status("interrupted", navigator, err)
        raise
    except Exception as err:  # recorded, then re-raised: a bug ends the run
        write_status("error", navigator, err)
        raise
    finally:
        faulthandler.cancel_dump_traceback_later()
    write_status("finished", navigator)
    return navigator


def export_model(args: argparse.Namespace) -> Path:
    """Write the MJCF of ``args.robot_type`` at the origin without walls, as configured (the
    model a ``mujoco_ros2_control`` setup loads; ``doc/ros2.md``)."""
    from darkmapper.sim.mujoco_arm import build_mjcf

    cfg = cfg_mod.load(args.config) if args.config else RunConfig()
    cfg = replace(cfg, robot_type=args.robot_type, map_file="")
    arm_sim, _ = arm.make_arm(cfg, getattr(cfg, args.robot_type))
    args.out.write_text(build_mjcf(arm_sim.params, [], (0.0, 0.0, 0.0)))
    print("wrote", args.out)
    return args.out


def _write_sim_params(navigator: Any) -> None:
    """``sim_params.json``: the simulated arm's parameters as drawn for this run (after
    ``[arm.randomize]``); the snake has none."""
    params = getattr(getattr(navigator, "arm", None), "params", None)
    if is_dataclass(params) and not isinstance(params, type):
        Path("sim_params.json").write_text(json.dumps(asdict(params), indent=1))


def write_status(status: str, navigator: Any, err: BaseException | None = None) -> None:
    """``run_status.json`` and ``fallbacks.json`` in the run directory. Best effort: after an
    OS error the disk may be full, so a failed write is reported on stderr, not raised."""
    graph = getattr(navigator, "mapGraph", None)
    data: dict[str, Any] = {
        "status": status,
        "nodes": getattr(graph, "numNodes", 0),
        "fallbacks": fallbacks.counts(),
    }
    if err is not None:
        data["error"] = type(err).__name__
        data["message"] = str(err)
        data["traceback"] = traceback.format_exception(err)
    for name, write in (
        ("run_status.json", lambda p: Path(p).write_text(json.dumps(data, indent=1))),
        ("fallbacks.json", fallbacks.write),
    ):
        try:
            write(name)
        except OSError as werr:
            print(f"could not write {name}: {werr}", file=sys.stderr)


def _visualizers(navigator: Any, args: argparse.Namespace, record: Any, rerun: Any) -> list:
    visualizers: list = []
    sim, track = navigator.sim, navigator.camera_body
    if args.viewer:
        from darkmapper.viz import LiveViewer

        visualizers.append(LiveViewer(sim, realtime=args.realtime, segment=track))
    if record:
        from darkmapper.viz import VideoRecorder

        visualizers.append(VideoRecorder(sim, record, every=args.record_every, segment=track))
    web_url = None
    log = None
    if rerun:
        from darkmapper.viz.rerun_log import RerunLog

        control = getattr(args, "control", False)
        log = RerunLog(navigator, navigator.truth.walls(), rerun, hold=not control)
        visualizers.append(log)
        web_url = getattr(log, "web_url", None)
    if getattr(args, "control", False):
        from darkmapper.viz.control import Control

        # last, so a paused run has shown its frame in the other visualizers
        on_pause = log.inspect if log is not None else None
        visualizers.append(Control(navigator, viewer_url=web_url, on_pause=on_pause))
    elif web_url:
        import webbrowser

        webbrowser.open(web_url)
    return visualizers


if __name__ == "__main__":
    main()
