"""The base + two-arm robot: ``build`` makes the MuJoCo model in the walls and its
``ArmNavigator``."""

from __future__ import annotations

import dataclasses
from typing import Any

import numpy as np

from darkmapper import config as cfg_mod


def build(cfg: Any) -> Any:
    from darkmapper.robots.arm.navigator import ArmNavigator

    arm, walls = make_arm(cfg)
    return ArmNavigator(arm, walls, cfg)


def make_arm(cfg: Any, a: Any = None) -> tuple[Any, list]:
    """The ``MuJoCoArm`` of ``a`` (an ``ArmConfig``, default ``cfg.arm``) at its start pose in the
    walls of ``cfg.map_file``, and the walls; the ideal-sensor and long-link robots
    (``darkmapper.robots.ideal``, ``darkmapper.robots.longarm``) use it too."""
    from darkmapper.sim.mujoco_arm import ArmParams, MuJoCoArm

    a = cfg.arm if a is None else a
    if a.num_links < 1:
        raise ValueError(f"num_links {a.num_links}: must be at least 1")
    if not a.faces or a.faces[0] is not True or False not in a.faces:
        raise ValueError(f"arm.faces {a.faces}: must start with true and contain false")
    params = ArmParams(
        base_radius=a.base_radius,
        num_links=a.num_links,
        link_length=a.link_length,
        link_width=a.link_width,
        max_torque=a.actuator.max_torque,
        kp=a.actuator.kp,
        kv=a.actuator.kv,
        joint_damping=a.actuator.damping,
        armature=a.actuator.armature,
        frictionloss=a.actuator.frictionloss,
        encoder_counts=a.actuator.encoder_counts,
        effort_noise=a.actuator.effort_noise,
        controller=a.actuator.controller,
        ki=a.actuator.ki,
        torque_constant=a.actuator.torque_constant,
        current_quantum=a.actuator.current_quantum,
        odom_noise=a.odom_noise,
        odom_scale_error=a.odom_scale_error,
        wall_friction=a.wall_friction,
        base_max_accel=a.base_max_accel,
        base_max_speed=a.base_max_speed,
        control_dt=a.control_dt,
        timestep=a.timestep,
        latency=a.latency,
        mount_force=a.mount_force,
        mount_force_noise=a.mount_force_noise,
    )
    walls = cfg_mod.load_walls(cfg.map_file)
    seed = cfg_mod.seed()
    if a.randomize.enabled:
        params = randomized(params, a.randomize, seed)
    start = [a.start[0] + cfg.start_offset, a.start[1], a.start[2]]
    return MuJoCoArm(params, walls, start, seed=seed), walls


RELATIVE = ("link_mass", "kp", "max_torque", "armature", "frictionloss", "wall_friction")


def randomized(params: Any, r: Any, seed: int) -> Any:
    """``params`` (``ArmParams``) with the plant drawn within the spreads of ``r`` (a
    ``RandomizeConfig``) from a stream of ``seed`` apart from the odometry noise's, so the same
    seed gives the same plant and the odometry draws do not shift."""
    rng = np.random.default_rng([seed, 1])

    def scale(spread: float) -> float:
        return float(rng.uniform(1.0 - spread, 1.0 + spread))

    changes = {name: getattr(params, name) * scale(getattr(r, name)) for name in RELATIVE}
    changes["joint_damping"] = params.joint_damping * scale(r.damping)
    changes["odom_noise"] = params.odom_noise * scale(r.odom_noise)
    changes["odom_scale_error"] = params.odom_scale_error + float(
        rng.uniform(-r.odom_scale_error, r.odom_scale_error)
    )
    changes["latency"] = params.latency + int(rng.integers(0, r.latency + 1))
    return dataclasses.replace(params, **changes)
