"""The base + two-arm robot: ``build`` makes the MuJoCo model in the walls and its
``ArmNavigator``."""

from __future__ import annotations

from typing import Any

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
        odom_noise=a.odom_noise,
        odom_scale_error=a.odom_scale_error,
        wall_friction=a.wall_friction,
        base_max_accel=a.base_max_accel,
        base_max_speed=a.base_max_speed,
        control_dt=a.control_dt,
        timestep=a.timestep,
        latency=a.latency,
    )
    walls = cfg_mod.load_walls(cfg.map_file)
    seed = cfg_mod.seed()
    start = [a.start[0] + cfg.start_offset, a.start[1], a.start[2]]
    return MuJoCoArm(params, walls, start, seed=seed), walls
