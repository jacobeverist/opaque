"""Record arm sweeps for the contact-methods comparison, with sensor and truth data in separate
files.

For each case of a case list (JSON: name, map file in tools/analysis/contact_methods/maps or
src/darkmapper/data, or null, base start, split), builds the arm from a run config (default settings, or ``--config run.toml`` for an
actuator preset or wall friction), sweeps the front arm then the back arm (sequential, no reset,
as in the contact localization study) and writes to ``--out``:

- ``sensors.npz``: what a method may read. Per frame: ``run`` (integer id), ``frame``,
  ``target``, ``time``, ``command`` (the targets in force during the step), ``actual`` (measured
  angles after it), ``effort`` (``arm_efforts()``, read before ``mj_forward``), ``odometry``.
  Per target end: ``end_run``, ``end_target``, ``end_frame``, ``end_outcome`` (``Outcome``
  value). Per run: ``run_face`` (True front), ``run_anchor`` (estimated root pose at sweep
  start, ``ArmBody.est_root_pose``). No map, case or wall names.
- ``truth.npz``: evaluation only. Per frame: ``base`` pose, ``links`` (12 x (x, y, heading)),
  ``link_contact`` (12 bools, ``link_wall_contacts``), ``base_contact``. Native contact points:
  ``point_index`` (frame row), ``point_link`` (-1 base), ``point_xy``.
- ``manifest.json``: run id to case, face, split and whether the case has walls (no-wall
  cases calibrate detection thresholds); the nominal servo and geometry parameters the methods
  read (``servo``, ``params``) and, apart, those the simulator ran (``plant``, different with
  ``[arm.randomize]``); the actuator and control parameters the
  servo-law torque needs; settings, source revision, versions.

Sweep and ArmBody see the simulator only through ``SensorOnly`` (tools/analysis/
contact_localization.py), which denies contact labels, poses and model data.

    .venv/bin/python tools/analysis/contact_methods/record.py --out DIR
        [--cases cases.json] [--config run.toml]
"""

from __future__ import annotations

import argparse
import copy
import json
import platform
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path

import mujoco
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # tools/analysis, for the study module

from contact_localization import SensorOnly, read_contacts  # noqa: E402

from darkmapper import config  # noqa: E402
from darkmapper.config import RunConfig  # noqa: E402
from darkmapper.robots.arm import make_arm  # noqa: E402
from darkmapper.robots.arm.behaviors import Sweep, fan  # noqa: E402
from darkmapper.robots.arm.body import ArmBody  # noqa: E402

DATA = Path(config.__file__).parent / "data"
MAPS = Path(__file__).resolve().parent / "maps"  # scenarios.py; looked up before DATA
ROOT = HERE.parents[2]
SENSOR_KEYS = ("run", "frame", "target", "time", "command", "actual", "effort", "odometry")


def sweep_case(cfg: RunConfig, case: dict, first_run: int) -> tuple[dict, dict, list[dict]]:
    """Front then back sweep of one case: sensor rows, truth rows, run descriptions."""
    cfg = copy.deepcopy(cfg)
    # a case without walls starts far from the walls of a short map: reach is under 1.1 m
    name = case["map"] or "short_dead_end.txt"
    cfg.map_file = str(MAPS / name if (MAPS / name).exists() else DATA / name)
    cfg.start_offset = 0.0
    cfg.arm.start = list(case["start"])
    sim, _ = make_arm(cfg)
    sensor = SensorOnly(sim)
    body = ArmBody(sensor)
    n = sim.params.num_links
    mujoco.mj_forward(sim.model, sim.data)
    if read_contacts(sim, 0, 0, case["name"]):
        raise ValueError(f"case {case['name']}: the robot starts in contact with a wall")
    sens = {k: [] for k in SENSOR_KEYS} | {
        "end_run": [], "end_target": [], "end_frame": [], "end_outcome": [], "mount_force": []
    }
    mounts = [mujoco.mj_name2id(sim.model, mujoco.mjtObj.mjOBJ_BODY, f"link{i}") for i in (0, n)]
    truth = {k: [] for k in ("base", "links", "link_contact", "base_contact")} | {
        "point_index": [], "point_link": [], "point_xy": []
    }
    runs = []
    frame_row = 0
    for k, face in enumerate((True, False)):
        run = first_run + k
        runs.append(dict(run=run, case=case["name"], face=face, split=case["split"],
                         no_walls=case["map"] is None,
                         anchor=[float(v) for v in body.est_root_pose()]))
        motion = Sweep(sensor, fan(face, n), lambda: None, lambda: None)
        gen = motion.run()
        next(gen)
        frame = 0
        done = False
        while not done:
            target = motion.index
            frame += 1
            command = sim.arm_targets().copy()
            sim.step()
            effort = sim.arm_efforts().copy()  # before mj_forward, which recomputes it
            mujoco.mj_forward(sim.model, sim.data)
            mujoco.mj_rnePostConstraint(sim.model, sim.data)  # cfrc_int
            yaw = sim.base_pose()[2]  # the sensor turns with the base
            rot = np.array([[np.cos(yaw), np.sin(yaw)], [-np.sin(yaw), np.cos(yaw)]])
            sens["mount_force"].append(np.concatenate(
                [rot @ -sim.data.cfrc_int[b, 3:5] for b in mounts]))
            for key, v in zip(SENSOR_KEYS, (run, frame, target, sim.time, command,
                                            sim.arm_angles().copy(), effort, sim.odometry())):
                sens[key].append(v)
            contacts = read_contacts(sim, frame, target, run)
            truth["base"].append(sim.base_pose())
            truth["links"].append(sim.link_poses().copy())
            touching = sim.link_wall_contacts()
            truth["link_contact"].append([i in touching for i in range(2 * n)])
            truth["base_contact"].append(any(r["link"] < 0 for r in contacts))
            for r in contacts:
                truth["point_index"].append(frame_row)
                truth["point_link"].append(r["link"])
                truth["point_xy"].append((r["x_m"], r["y_m"]))
            frame_row += 1
            try:
                next(gen)
            except StopIteration:
                done = True
            if motion.index != target:
                sens["end_run"].append(run)
                sens["end_target"].append(target)
                sens["end_frame"].append(frame)
                sens["end_outcome"].append(motion.last_end.value)
    return sens, truth, runs


def revision() -> str:
    try:
        out = subprocess.run(["git", "-C", str(ROOT), "describe", "--always", "--dirty"],
                             capture_output=True, text=True, check=True)
        return out.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cases", type=Path, default=HERE / "cases.json")
    ap.add_argument("--config", type=Path, help="run config TOML ([arm] settings)")
    ap.add_argument("--robot", choices=["arm", "longarm"], default="arm",
                    help="longarm sweeps with the [longarm] settings (LongArmConfig)")
    args = ap.parse_args()
    if args.out.exists():
        sys.exit(f"{args.out} exists: choose a new output directory")
    cfg = config.load(str(args.config)) if args.config else RunConfig()
    if args.robot == "longarm":
        cfg.arm = cfg.longarm
    cases = json.loads(args.cases.read_text())
    sens: dict = {}
    truth: dict = {}
    runs: list[dict] = []
    offset = 0
    for case in cases:
        s, t, r = sweep_case(cfg, case, len(runs))
        for k, v in t.items():
            if k == "point_index":
                v = [i + offset for i in v]
            truth.setdefault(k, []).extend(v)
        for k, v in s.items():
            sens.setdefault(k, []).extend(v)
        offset += len(s["frame"])
        runs.extend(r)
        print(f"{case['name']}: {len(s['frame'])} frames, ends "
              f"{ {o: s['end_outcome'].count(o) for o in sorted(set(s['end_outcome']))} }")
    face = np.array([r["face"] for r in runs])
    anchor = np.array([r["anchor"] for r in runs])
    args.out.mkdir(parents=True)
    np.savez_compressed(args.out / "sensors.npz", run_face=face, run_anchor=anchor,
                        **{k: np.asarray(v) for k, v in sens.items()})
    np.savez_compressed(args.out / "truth.npz", **{k: np.asarray(v) for k, v in truth.items()})
    plant = make_arm(cfg)[0].params
    # the methods read the nominal parameters: with [arm.randomize] the plant differs from them
    # (model mismatch); ``plant`` holds what the simulator ran
    nominal = copy.deepcopy(cfg)
    nominal.arm.randomize.enabled = False
    p = make_arm(nominal)[0].params
    manifest = dict(
        robot=args.robot,
        plant={k: v for k, v in asdict(plant).items()},
        revision=revision(),
        config=str(args.config) if args.config else None,
        cases=str(args.cases),
        seed=config.seed(),
        runs=runs,
        servo=dict(kp=p.kp, kv=p.kv, damping=p.joint_damping, max_torque=p.max_torque,
                   latency=p.latency, dt=p.control_dt, encoder_counts=p.encoder_counts,
                   effort_noise=p.effort_noise, frictionloss=p.frictionloss,
                   controller=p.controller, ki=p.ki, torque_constant=p.torque_constant,
                   current_quantum=p.current_quantum),
        params={k: v for k, v in asdict(p).items()},
        python=platform.python_version(),
        platform=platform.platform(),
        versions={m: __import__(m).__version__ for m in ("numpy", "mujoco", "shapely")},
    )
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    print(f"wrote {args.out}: {offset} frames, {len(runs)} sweeps")


if __name__ == "__main__":
    main()
