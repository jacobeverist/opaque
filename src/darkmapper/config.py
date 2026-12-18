"""Run settings: dataclasses with defaults, read from and written to TOML.

Tuning thresholds of the algorithms stay module constants (for example
``darkmapper.mapping.constants``); this holds what changes between runs.
"""

from __future__ import annotations

import os
import tomllib
from dataclasses import asdict, dataclass, field, fields, replace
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
class ActuatorConfig:
    """The arm's joint servos (``darkmapper.sim.mujoco_arm``). ``preset`` gives the defaults
    (``ACTUATOR_PRESETS``); the table's other keys override them."""

    preset: str = "ideal"
    max_torque: float = 2.0  # torque limit (N m)
    kp: float = 20.0  # position gain (N m / rad)
    kv: float = 0.0  # velocity gain of the position servo (N m s / rad)
    damping: float = 0.5  # joint damping (N m s / rad)
    armature: float = 0.0  # reflected rotor inertia (kg m^2)
    frictionloss: float = 0.0  # dry friction (N m)
    encoder_counts: int = 0  # angle readings quantized to this many counts per turn; 0 exact
    effort_noise: float = 0.0  # standard deviation of the torque reading (N m)
    # "position": MuJoCo's P servo (kp, kv); "pid": a PID on the measured angle, run in Python at
    # every physics step, as the Dynamixel's position mode (ki its integral gain)
    controller: str = "position"
    ki: float = 0.0  # integral gain of the "pid" controller (N m / (rad s))
    torque_constant: float = 0.0  # N m / A; with it the effort reading is a motor current
    current_quantum: float = 0.0  # A per count of the current reading; 0 unquantized
    # D1's threshold (N m) on the effort reading, shown by ``darkmapper run --rerun``
    # (``robots.arm.contacts``): above the largest static torque at the target ends of no-wall
    # sweeps on this plant (CONTACT_METHODS.md, Stages 2 and 3, and "PID servo")
    contact_d1: float = 0.4

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> ActuatorConfig:
        preset = d.get("preset", "ideal")
        if preset not in ACTUATOR_PRESETS:
            raise ValueError(f"actuator preset {preset!r}: one of {sorted(ACTUATOR_PRESETS)}")
        return replace(ACTUATOR_PRESETS[preset], **d)


# Dynamixel XM430-W350 at 12 V (ROBOTIS e-Manual): stall torque 4.1 N m, no-load speed 46 rpm
# (4.82 rad/s), gear ratio 353.5:1, 4096 counts per turn, current reading about 2.69 mA per count
# (about 0.005 N m at 4.1 N m / 2.3 A). The damping is the motor's torque-speed slope (4.1 / 4.82
# N m s / rad), which also limits the joint speed to the no-load speed. kp, kv, armature,
# frictionloss and effort_noise are not on the datasheet: initial guesses, unfitted until a
# system identification on hardware.
ACTUATOR_PRESETS = {
    "ideal": ActuatorConfig(),
    "xm430": ActuatorConfig(
        preset="xm430",
        max_torque=4.1,
        kp=40.0,
        kv=0.0,
        damping=0.85,
        armature=0.0125,  # about 1e-7 kg m^2 of rotor times 353.5^2
        frictionloss=0.05,
        encoder_counts=4096,
        effort_noise=0.02,
        contact_d1=0.1,
    ),
}
# The XM430's position mode: a PID on the encoder angle whose output sets the motor current
# (e-Manual, Position P/I/D Gain at addresses 84/82/80; Present Current at 126, 2.69 mA per
# count). The torque constant is the stall torque over the stall current, 4.1 N m / 2.3 A, taken
# as linear. ki is a guess like kp.
ACTUATOR_PRESETS["xm430_pid"] = replace(
    ACTUATOR_PRESETS["xm430"],
    preset="xm430_pid",
    controller="pid",
    ki=40.0,
    torque_constant=4.1 / 2.3,
    current_quantum=0.00269,
    contact_d1=1.3,
)


@dataclass
class RandomizeConfig:
    """Per-run randomization of the arm's simulated plant (domain randomization), drawn once per
    run from the run's seed (``seed()``). Spreads are relative: a value is multiplied by a
    uniform draw in [1 - spread, 1 + spread], so a value of 0 stays 0;
    ``odom_scale_error`` is absolute (added) and ``latency`` adds 0 to that many control steps."""

    enabled: bool = False
    link_mass: float = 0.2
    kp: float = 0.2
    max_torque: float = 0.1
    damping: float = 0.3
    armature: float = 0.3
    frictionloss: float = 0.5
    wall_friction: float = 0.5
    odom_noise: float = 0.5
    odom_scale_error: float = 0.02
    latency: int = 2


@dataclass
class ArmConfig:
    """The base + arm robot (``darkmapper.sim.mujoco_arm``); ``start`` is the base's x, y, yaw."""

    base_radius: float = 0.12
    num_links: int = 6
    link_length: float = 0.15
    link_width: float = 0.0375
    odom_noise: float = 0.02
    odom_scale_error: float = 0.0  # fixed relative error of the odometry's distances (wheel radius)
    wall_friction: float = 0.0  # friction of robot-wall contacts; 0 frictionless
    base_max_accel: float = 0.0  # base acceleration limit (m/s^2, rad/s^2); 0 none
    base_max_speed: float = 0.0  # base speed limit (m/s); 0 none
    control_dt: float = 1.0 / 60.0  # control period (s)
    timestep: float = 1.0 / 240.0  # physics step (s); must divide control_dt
    latency: int = 0  # control steps between a command and the actuators receiving it
    start: list[float] = field(default_factory=lambda: [1.65, 0.0, 0.0])
    # sweeps per stop, in order: True the front arm, False the back arm. The first must be the
    # front arm (the stop's anchor) and both arms must sweep; a repeated arm adds to its node
    faces: list[bool] = field(default_factory=lambda: [True, False])
    # a force sensor between the base and each arm (``MuJoCoArm.mount_force``), its noise per
    # component (N) and the weight (m) of its rows against the joint torques in the contact fit
    # (``robots.arm.contacts``; CONTACT_METHODS.md, "A force sensor at the arm mount": 0.05 on
    # the ideal plant, 0.02 on xm430_pid)
    mount_force: bool = False
    mount_force_noise: float = 0.1
    mount_force_ell: float = 0.05
    # probes after a sweep target end with a wide contact answer (``robots.arm.probes``): any of
    # "shift" (T4), "bend" (T3) and "pair_shift"; none by default
    probes: list[str] = field(default_factory=list)
    actuator: ActuatorConfig = field(default_factory=ActuatorConfig)
    randomize: RandomizeConfig = field(default_factory=RandomizeConfig)


@dataclass
class LongArmConfig(ArmConfig):
    """The arm robot with a few long links per arm (``darkmapper.robots.longarm``): 2 links of
    0.45 m reach as far as the arm robot's 6 links of 0.15 m with a third of the joints."""

    num_links: int = 2
    link_length: float = 0.45
    link_width: float = 0.05


@dataclass
class CortexConfig:
    """DCC circuits learning from the run's sweeps (``darkmapper.cortex``); output only, the
    mapper and the tree do not read them. Arm, ideal and longarm robots."""

    enabled: bool = False
    forward: bool = True  # forward model of the swept arm's free motion (arm robots only)
    views: bool = True  # stop views and their recognition
    view_range: float = 1.2  # largest view radius (m): the profile's code range
    # the view learner's context (cortex.ViewModel): "place" (a grid code of the odometry
    # pose), "prev" (the previous view and the drive) or "both"
    view_context: str = "place"
    dcc_python: str = ""  # directory holding the dcc package; empty: DCC_PYTHON or the default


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
    cortex: CortexConfig = field(default_factory=CortexConfig)


def load(path: str | Path) -> RunConfig:
    data = tomllib.loads(Path(path).read_text())
    robot = RobotConfig(**data.pop("robot", {}))
    arm = _arm(ArmConfig, data.pop("arm", {}))
    longarm = _arm(LongArmConfig, data.pop("longarm", {}))
    cortex = CortexConfig(**data.pop("cortex", {}))
    known = {f.name for f in fields(RunConfig)}
    unknown = set(data) - known
    if unknown:
        raise ValueError(f"unknown config keys: {sorted(unknown)}")
    return RunConfig(**data, robot=robot, arm=arm, longarm=longarm, cortex=cortex)


def _arm(cls: type, d: dict[str, Any]) -> Any:
    d = dict(d)
    act = dict(d.pop("actuator", {}))
    if "max_torque" in d:
        # configs written before the [arm.actuator] table (every earlier run's config.toml) have
        # the torque limit in [arm]; the actuator table's own value wins
        act.setdefault("max_torque", d.pop("max_torque"))
    actuator = ActuatorConfig.from_dict(act)
    randomize = RandomizeConfig(**d.pop("randomize", {}))
    return cls(**d, actuator=actuator, randomize=randomize)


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
    tables = {name: d.pop(name) for name in ("robot", "arm", "longarm", "cortex")}
    lines = [f"{k} = {value(v)}" for k, v in d.items()]
    for name, table in tables.items():
        subs = {k: table.pop(k) for k, v in list(table.items()) if isinstance(v, dict)}
        lines += ["", f"[{name}]"] + [f"{k} = {value(v)}" for k, v in table.items()]
        for sub, t in subs.items():
            lines += ["", f"[{name}.{sub}]"] + [f"{k} = {value(v)}" for k, v in t.items()]
    return "\n".join(lines) + "\n"


def seed() -> int:
    """The run's random seed: ``DARKMAPPER_SEED``, 0 when unset, so a run is reproducible by
    default. It seeds the arm's odometry noise and the particle draws."""
    return int(os.environ.get("DARKMAPPER_SEED", "0"))


def load_walls(map_file: str = "") -> list:
    """Wall polylines of ``map_file``, or of the junction map shipped in darkmapper/data."""
    return load_map_file(map_file or DEFAULT_MAP)
