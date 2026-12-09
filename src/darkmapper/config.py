"""Run settings: dataclasses with defaults, read from and written to TOML.

Tuning thresholds of the algorithms stay module constants (for example
``darkmapper.mapping.constants``); this holds what changes between runs.
"""

from __future__ import annotations

import os
import tomllib
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path
from typing import Any

from darkmapper.sim.worlds import load_map_file

DEFAULT_MAP = Path(__file__).parent / "data" / "curve_junction.txt"


@dataclass
class RobotConfig:
    num_segs: int = 40
    seg_length: float = 0.15
    seg_height: float = 0.1
    seg_width: float = 0.15
    max_torque: float = 1000.0
    friction: float = 1.0
    quat: list[float] = field(default_factory=lambda: [0.0, 1.0, 0.0, -1.62920684943e-07])
    pos: list[float] = field(default_factory=lambda: [1.65, 0.04, 0.0])


@dataclass
class ArmConfig:
    """The base + arm robot (``darkmapper.sim.mujoco_arm``); ``start`` is the base's x, y, yaw."""

    base_radius: float = 0.12
    num_links: int = 6
    link_length: float = 0.15
    link_width: float = 0.0375
    max_torque: float = 2.0
    odom_noise: float = 0.02
    control_dt: float = 1.0 / 60.0  # control period (s)
    timestep: float = 1.0 / 240.0  # physics step (s); must divide control_dt
    latency: int = 0  # control steps between a command and the actuators receiving it
    start: list[float] = field(default_factory=lambda: [1.65, 0.0, 0.0])
    # sweeps per stop, in order: True the front arm, False the back arm. The first must be the
    # front arm (the stop's anchor) and both arms must sweep; a repeated arm adds to its node
    faces: list[bool] = field(default_factory=lambda: [True, False])


@dataclass
class LongArmConfig(ArmConfig):
    """The arm robot with a few long links per arm (``darkmapper.robots.longarm``): 2 links of
    0.45 m reach as far as the arm robot's 6 links of 0.15 m with a third of the joints."""

    num_links: int = 2
    link_length: float = 0.45
    link_width: float = 0.05


@dataclass
class RunConfig:
    max_poses: int = 300
    num_particles: int = 40
    bloom: bool = True
    bend: bool = False
    start_offset: float = 0.0
    # wall file; empty means the junction map shipped in darkmapper/data
    map_file: str = ""
    # behaviour tree file (BehaviorTree.CPP v4 XML); empty means darkmapper/data/explore.xml
    tree_file: str = ""
    # "arm", "ideal" (the arm robot with ideal sweeps, its settings in [arm]), "longarm" (its
    # settings in [longarm]) or "snake"
    robot_type: str = "arm"
    robot: RobotConfig = field(default_factory=RobotConfig)
    arm: ArmConfig = field(default_factory=ArmConfig)
    longarm: LongArmConfig = field(default_factory=LongArmConfig)


def load(path: str | Path) -> RunConfig:
    data = tomllib.loads(Path(path).read_text())
    robot = RobotConfig(**data.pop("robot", {}))
    arm = ArmConfig(**data.pop("arm", {}))
    longarm = LongArmConfig(**data.pop("longarm", {}))
    known = {f.name for f in fields(RunConfig)}
    unknown = set(data) - known
    if unknown:
        raise ValueError(f"unknown config keys: {sorted(unknown)}")
    return RunConfig(**data, robot=robot, arm=arm, longarm=longarm)


def to_toml(cfg: RunConfig) -> str:
    def value(v: Any) -> str:
        if isinstance(v, bool):
            return "true" if v else "false"
        if isinstance(v, str):
            return '"' + v.replace("\\", "\\\\").replace('"', '\\"') + '"'
        if isinstance(v, list):
            return "[" + ", ".join(value(x) for x in v) + "]"
        return repr(v)

    d = asdict(cfg)
    tables = {name: d.pop(name) for name in ("robot", "arm", "longarm")}
    lines = [f"{k} = {value(v)}" for k, v in d.items()]
    for name, table in tables.items():
        lines += ["", f"[{name}]"] + [f"{k} = {value(v)}" for k, v in table.items()]
    return "\n".join(lines) + "\n"


def seed() -> int:
    """The run's random seed: ``DARKMAPPER_SEED``, 0 when unset, so a run is reproducible by
    default. It seeds the arm's odometry noise and the particle draws."""
    return int(os.environ.get("DARKMAPPER_SEED", "0"))


def load_walls(map_file: str = "") -> list:
    """Wall polylines of ``map_file``, or of the junction map shipped in darkmapper/data."""
    return load_map_file(map_file or DEFAULT_MAP)
