"""Planar mobile base with two articulated arms in MuJoCo.

- The base is a disk on slide x, slide y and hinge yaw joints, driven by force-limited velocity
  actuators, so it stops against a wall instead of passing through it.
- Two arms, each a chain of ``num_links`` boxes hinged about +z: the front arm from the front
  edge of the base pointing forward, the back arm from the back edge pointing backward. Joint
  arrays hold the front arm's joints then the back arm's. A positive joint angle turns the next
  link counter-clockwise: heading[i] = yaw + mount + sum(angle[:i+1]) within an arm, with mount
  0 for the front arm and pi for the back arm. Joints are force-limited position servos, so a
  link pressed against a wall stops short of its target and the joint error (target - angle)
  is the contact signal. The servo model (gains, torque limit, armature, friction, encoder
  quantization, torque reading noise) comes from ``darkmapper.config.ActuatorConfig``; the
  defaults are an ideal servo.
- The robot collides with itself and with walls (robot contype 2, conaffinity 3; walls 1 and 2).
  MuJoCo leaves out contacts between a body and its parent, so links that share a joint, and
  the base and each arm's first link, do not collide; the joint limits stand in for the
  hardware's joint clearance. There is no gravity and no ground, as in the snake model.
  Contacts are frictionless unless ``wall_friction`` is set.
- The base's velocity command can be limited in acceleration and speed.
- Odometry integrates the base's actual displacement per frame in the base frame, with Gaussian
  noise proportional to it and a fixed scale error, from the start pose.

A control step (``step``, one frame) is ``control_dt`` (default 1/60 s, as in ``mujoco_snake``)
of physics steps of ``timestep`` (default a quarter of it). Commands reach the actuators
``latency`` control steps after they are set: the round-trip delay of a servo bus.
"""

from __future__ import annotations

import math
from collections import deque
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import mujoco as _mujoco
import numpy as np

from .robot import FRAME_DT, SUBSTEPS
from .walls import wall_geoms

mujoco: Any = _mujoco  # the mujoco bindings ship no type information for pyright

HOLD_GAIN = 20.0  # 1/s, velocity command per unit pose error while holding
ROBOT_CONTACT = ' contype="2" conaffinity="3" condim="1"'
WALL_CONTACT = ' contype="1" conaffinity="2" condim="1"'


@dataclass
class ArmParams:
    base_radius: float = 0.12
    base_mass: float = 5.0
    num_links: int = 6
    link_length: float = 0.15
    link_width: float = 0.0375
    link_mass: float = 0.2
    joint_limit: float = math.radians(150.0)  # all but each arm's first joint, which turns freely
    max_torque: float = 2.0  # arm joint torque limit (N m)
    kp: float = 20.0  # arm position servo gain (N m / rad)
    joint_damping: float = 0.5
    base_force: float = 40.0  # base actuator force limit (N)
    base_torque: float = 5.0  # base yaw actuator torque limit (N m)
    base_kv: float = 100.0
    yaw_kv: float = 10.0
    odom_noise: float = 0.0  # odometry noise, standard deviation per metre (and per radian)
    control_dt: float = FRAME_DT  # control period (s), one ``step``
    timestep: float = FRAME_DT / SUBSTEPS  # physics step (s); must divide control_dt
    latency: int = 0  # control steps between setting a command and the actuators receiving it
    kv: float = 0.0  # arm position servo velocity gain (N m s / rad)
    armature: float = 0.0  # arm joint reflected rotor inertia (kg m^2)
    frictionloss: float = 0.0  # arm joint dry friction (N m)
    encoder_counts: int = 0  # arm angle readings quantized to this many counts per turn; 0 exact
    effort_noise: float = 0.0  # standard deviation of the arm torque readings (N m)
    wall_friction: float = 0.0  # friction coefficient of robot-wall contacts; 0 frictionless
    base_max_accel: float = 0.0  # base command acceleration limit per axis (m/s^2, rad/s^2); 0 none
    base_max_speed: float = 0.0  # base translational speed limit (m/s); 0 none
    odom_scale_error: float = 0.0  # fixed relative error of odometry distances
    controller: str = "position"  # "position" (MuJoCo P servo) or "pid" (``MuJoCoArm._pid``)
    ki: float = 0.0  # integral gain of the "pid" controller (N m / (rad s))
    torque_constant: float = 0.0  # N m / A; with it the effort reading is a quantized current
    current_quantum: float = 0.0  # A per count of the current reading; 0 unquantized
    # a force sensor between the base and each arm (``MuJoCoArm.mount_force``); off by default
    mount_force: bool = False
    mount_force_noise: float = 0.1  # standard deviation per force component (N)

    @property
    def substeps(self) -> int:
        """Physics steps per control step."""
        n = round(self.control_dt / self.timestep)
        if n < 1 or abs(n * self.timestep - self.control_dt) > 1e-9 * self.control_dt:
            raise ValueError(
                f"timestep {self.timestep} does not divide control_dt {self.control_dt}"
            )
        return n

    @property
    def num_joints(self) -> int:
        """Joints of both arms."""
        return 2 * self.num_links

    @property
    def num_segs(self) -> int:
        """Bodies coloured by the viewer: the base and the links (``viz.mujoco_view``)."""
        return self.num_joints + 1

    def joint_names(self) -> list[str]:
        """Arm joint (and actuator) names, front arm then back arm, from the base outward."""
        n = self.num_links
        return [f"front_j{j}" for j in range(n)] + [f"back_j{j}" for j in range(n)]


def build_mjcf(params: ArmParams, walls: Sequence[np.ndarray], start: Sequence[float]) -> str:
    p = params
    hl, hw, hz = p.link_length / 2, p.link_width / 2, 0.05
    lim = math.degrees(p.joint_limit)
    names = p.joint_names()
    extra = (f' armature="{p.armature}"' if p.armature else "") + (
        f' frictionloss="{p.frictionloss}"' if p.frictionloss else ""
    )
    kv = f' kv="{p.kv}"' if p.kv else ""
    robot_contact, wall_contact = ROBOT_CONTACT, WALL_CONTACT
    if p.wall_friction > 0.0:
        friction = f' condim="3" friction="{p.wall_friction} 0.005 0.0001"'
        robot_contact = ROBOT_CONTACT.replace(' condim="1"', friction)
        wall_contact = WALL_CONTACT.replace(' condim="1"', friction)
    arm = ""
    for side, (x0, yaw0) in enumerate(((p.base_radius, 0), (-p.base_radius, 180))):
        for j in range(p.num_links):
            i = side * p.num_links + j
            pos = f'{x0} 0 0" euler="0 0 {yaw0}' if j == 0 else f"{p.link_length} 0 0"
            limit = "" if j == 0 else f' limited="true" range="{-lim} {lim}"'
            site = f'<site name="mount{side}"/>' if j == 0 and p.mount_force else ""
            arm += (
                f'<body name="link{i}" pos="{pos}">'
                f'<joint name="{names[i]}" type="hinge" axis="0 0 1" damping="{p.joint_damping}"'
                f"{extra}{limit}/>{site}"
                f'<geom type="box" pos="{hl} 0 0" size="{hl} {hw} {hz}" mass="{p.link_mass}" '
                f'rgba="0.2 0.5 0.8 1"{robot_contact}/>'
            )
        arm += "</body>" * p.num_links
    base = (
        '<body name="base" pos="0 0 0">'
        '<joint name="base_x" type="slide" axis="1 0 0"/>'
        '<joint name="base_y" type="slide" axis="0 1 0"/>'
        '<joint name="base_yaw" type="hinge" axis="0 0 1"/>'
        f'<geom type="cylinder" size="{p.base_radius} {hz}" mass="{p.base_mass}" '
        f'rgba="0.8 0.5 0.2 1"{robot_contact}/>' + arm + "</body>"
    )
    act = (
        f'<velocity name="vx" joint="base_x" kv="{p.base_kv}" forcelimited="true" '
        f'forcerange="{-p.base_force} {p.base_force}"/>'
        f'<velocity name="vy" joint="base_y" kv="{p.base_kv}" forcelimited="true" '
        f'forcerange="{-p.base_force} {p.base_force}"/>'
        f'<velocity name="wz" joint="base_yaw" kv="{p.yaw_kv}" forcelimited="true" '
        f'forcerange="{-p.base_torque} {p.base_torque}"/>'
    )
    # the force between each arm and the base, at the arm's mount, in the site's (link 0's) frame
    sensors = (
        '<sensor><force name="mount0" site="mount0"/><force name="mount1" site="mount1"/></sensor>'
        if p.mount_force
        else ""
    )
    if p.controller not in ("position", "pid"):
        raise ValueError(f"controller {p.controller!r}: 'position' or 'pid'")
    if p.controller == "pid":
        # torque motors driven by MuJoCoArm._pid
        act += "".join(
            f'<motor name="{names[i]}" joint="{names[i]}" ctrllimited="true" '
            f'ctrlrange="{-p.max_torque} {p.max_torque}"/>'
            for i in range(p.num_joints)
        )
    else:
        act += "".join(
            f'<position name="{names[i]}" joint="{names[i]}" kp="{p.kp}"{kv} forcelimited="true" '
            f'forcerange="{-p.max_torque} {p.max_torque}"/>'
            for i in range(p.num_joints)
        )
    return f"""<mujoco model="arm">
  <option timestep="{p.timestep}" gravity="0 0 0" integrator="implicitfast"/>
  <visual>
    <headlight ambient="0.4 0.4 0.4" diffuse="0.6 0.6 0.6"/>
    <global offwidth="1280" offheight="720"/>
  </visual>
  <asset>
    <texture name="grid" type="2d" builtin="checker" rgb1="0.92 0.92 0.92" rgb2="0.85 0.85 0.85"
      width="300" height="300"/>
    <material name="grid" texture="grid" texrepeat="40 40"/>
  </asset>
  <worldbody>
    <geom name="floor" type="plane" size="20 20 0.1" pos="0 0 {-hz}" material="grid"
      contype="0" conaffinity="0"/>
    {"".join(wall_geoms(walls, wall_contact))}
    {base}
  </worldbody>
  <actuator>{act}</actuator>
  {sensors}
</mujoco>"""


class MuJoCoArm:
    """The base and arm, ``darkmapper.robots.arm.io.SimArm``. ``start`` is the base's (x, y, yaw);
    ``seed`` seeds the odometry noise."""

    def __init__(
        self,
        params: ArmParams | None = None,
        walls: Sequence[np.ndarray] = (),
        start: Sequence[float] = (0.0, 0.0, 0.0),
        seed: int = 0,
    ) -> None:
        self.params = params or ArmParams()
        self.dt = self.params.control_dt
        self._substeps = self.params.substeps
        if self.params.latency < 0:
            raise ValueError(f"latency {self.params.latency}: must be at least 0")
        # commands set but not yet at the actuators: (arm targets, base command, hold reset)
        self._pending: deque[tuple[np.ndarray, np.ndarray, bool]] = deque()
        self._reset_hold = False
        self.model = mujoco.MjModel.from_xml_string(build_mjcf(self.params, walls, start))
        self.data = mujoco.MjData(self.model)
        jid = [self.model.joint(n).id for n in ("base_x", "base_y", "base_yaw")]
        self._base_q = np.array([self.model.jnt_qposadr[j] for j in jid])
        self._base_v = np.array([self.model.jnt_dofadr[j] for j in jid])
        aid = [self.model.joint(name).id for name in self.params.joint_names()]
        self._arm_q = np.array([self.model.jnt_qposadr[j] for j in aid])
        self._arm_v = np.array([self.model.jnt_dofadr[j] for j in aid])
        self._pid_mode = self.params.controller == "pid"
        self._cmd = np.zeros(self.params.num_joints)  # targets at the actuators ("pid")
        self._integral = np.zeros(self.params.num_joints)  # integral of the angle error ("pid")
        self._links = np.array(
            [self.model.body(f"link{i}").id for i in range(self.params.num_joints)]
        )
        # the base then the links, for the viewer (``viz.mujoco_view``)
        self._bodies = np.concatenate([[self.model.body("base").id], self._links])
        self.data.qpos[self._base_q] = start
        self._base_cmd = np.zeros(3)  # base frame (vx, vy, wz)
        self._hold: tuple[float, float, float] | None = None  # pose held while the command is zero
        self._targets = np.zeros(self.params.num_joints)
        self._rng = np.random.default_rng(seed)
        self._sensor_rng = np.random.default_rng([seed, 2])  # a stream apart from the odometry's
        # sensor noise of the current control period, drawn once per step (``_draw_noise``), so
        # a reading is the same however often it is read (a visualizer reading it does not
        # change the run)
        self._effort_noise = np.zeros(self.params.num_joints)
        self._mount_noise = np.zeros(4)
        self._base_vel = np.zeros(3)  # base velocity command after the limits
        self._odom = np.array(start, dtype=float)
        mujoco.mj_forward(self.model, self.data)
        self.time = 0.0

    # control -------------------------------------------------------------------------------
    def set_base_velocity(self, vx: float, vy: float, wz: float) -> None:
        """Base velocity command in the base frame (m/s, m/s, rad/s)."""
        self._base_cmd[:] = (vx, vy, wz)
        self._reset_hold = True

    def set_arm_targets(self, angles: Sequence[float]) -> None:
        self._targets[:] = angles

    def step(self) -> None:
        # scalar arithmetic: this runs every substep, and numpy calls on 3-vectors cost more than
        # the sums (same operations and order as the array forms, so the results are identical)
        qpos = self.data.qpos
        ix, iy, iyaw = (int(i) for i in self._base_q)
        x0, y0, yaw0 = float(qpos[ix]), float(qpos[iy]), _wrap(float(qpos[iyaw]))
        n = self.params.num_joints
        self._pending.append((self._targets.copy(), self._base_cmd.copy(), self._reset_hold))
        self._reset_hold = False
        targets, base_cmd, reset_hold = (
            self._pending.popleft()
            if len(self._pending) > self.params.latency
            else (self._at_actuators(), np.zeros(3), False)
        )
        if reset_hold:
            self._hold = None
        if self._pid_mode:
            self._cmd[:] = targets
        else:
            self.data.ctrl[3 : 3 + n] = targets
        vx, vy, wz = self._limit_base(base_cmd)
        holding = vx == 0.0 and vy == 0.0 and wz == 0.0
        for _ in range(self._substeps):
            yaw = float(qpos[iyaw])
            if holding:
                # a zero command holds the pose where the base stopped against arm reactions
                if self._hold is None:
                    self._hold = (float(qpos[ix]), float(qpos[iy]), _wrap(yaw))
                hx, hy, hyaw = self._hold
                self.data.ctrl[:3] = (
                    HOLD_GAIN * (hx - float(qpos[ix])),
                    HOLD_GAIN * (hy - float(qpos[iy])),
                    HOLD_GAIN * _wrap(hyaw - _wrap(yaw)),
                )
            else:
                c, s = math.cos(yaw), math.sin(yaw)
                self.data.ctrl[:3] = (c * vx - s * vy, s * vx + c * vy, wz)
            if self._pid_mode:
                self.data.ctrl[3 : 3 + n] = self._pid()
            mujoco.mj_step(self.model, self.data)
        mujoco.mj_kinematics(self.model, self.data)
        self._integrate_odometry(
            x0, y0, yaw0, float(qpos[ix]), float(qpos[iy]), _wrap(float(qpos[iyaw]))
        )
        self.time += self.dt
        self._draw_noise()

    def _draw_noise(self) -> None:
        p = self.params
        if p.effort_noise:
            self._effort_noise = self._sensor_rng.normal(0.0, p.effort_noise, p.num_joints)
        if p.mount_force and p.mount_force_noise:
            self._mount_noise = self._sensor_rng.normal(0.0, p.mount_force_noise, 4)

    def _at_actuators(self) -> np.ndarray:
        """The arm targets the actuators hold now."""
        n = self.params.num_joints
        return self._cmd.copy() if self._pid_mode else self.data.ctrl[3 : 3 + n].copy()

    def _pid(self) -> np.ndarray:
        """Motor torques of the "pid" controller for one physics step: kp on the measured
        (quantized) angle error, ki on its integral, kv on the joint speed, limited to max_torque.
        The integral is clamped so ki times it stays within max_torque (anti-windup)."""
        p = self.params
        err = self._cmd - self.arm_angles()
        if p.ki:
            self._integral += err * p.timestep
            lim = p.max_torque / p.ki
            np.clip(self._integral, -lim, lim, out=self._integral)
        tau = p.kp * err + p.ki * self._integral - p.kv * self.data.qvel[self._arm_v]
        return np.clip(tau, -p.max_torque, p.max_torque)

    def _limit_base(self, cmd: np.ndarray) -> tuple[float, float, float]:
        """The base command after the acceleration and speed limits."""
        p = self.params
        if not p.base_max_accel and not p.base_max_speed:
            return float(cmd[0]), float(cmd[1]), float(cmd[2])
        v = self._base_vel
        if p.base_max_accel:
            # ponytail: per-axis limit, a vector limit if the base's diagonal acceleration matters
            dv = p.base_max_accel * self.dt
            v += np.clip(cmd - v, -dv, dv)
        else:
            v[:] = cmd
        speed = math.hypot(v[0], v[1])
        if p.base_max_speed and speed > p.base_max_speed:
            v[:2] *= p.base_max_speed / speed
        return float(v[0]), float(v[1]), float(v[2])

    def _integrate_odometry(
        self, x0: float, y0: float, yaw0: float, x1: float, y1: float, yaw1: float
    ) -> None:
        # displacement in the base frame at the start of the frame
        c, s = math.cos(yaw0), math.sin(yaw0)
        dx, dy = x1 - x0, y1 - y0
        d0, d1, d2 = c * dx + s * dy, -s * dx + c * dy, _wrap(yaw1 - yaw0)
        if self.params.odom_scale_error:
            k = 1.0 + self.params.odom_scale_error
            d0, d1 = k * d0, k * d1
        sigma = self.params.odom_noise
        if sigma > 0.0:
            n0, n1, n2 = self._rng.normal(0.0, 1.0, 3).tolist()
            d0 += n0 * sigma * abs(d0)
            d1 += n1 * sigma * abs(d1)
            d2 += n2 * sigma * abs(d2)
        o = self._odom
        c, s = math.cos(float(o[2])), math.sin(float(o[2]))
        o += (c * d0 - s * d1, s * d0 + c * d1, d2)
        o[2] = _wrap(float(o[2]))

    # state ---------------------------------------------------------------------------------
    def base_pose(self) -> np.ndarray:
        """Actual (x, y, yaw) of the base; evaluation and visualization only."""
        q = self.data.qpos[self._base_q]  # fancy indexing copies
        q[2] = _wrap(q[2])
        return q

    def odometry(self) -> np.ndarray:
        """Odometry estimate of the base (x, y, yaw), starting at the start pose."""
        return self._odom.copy()

    def arm_angles(self) -> np.ndarray:
        """Measured arm angles, quantized to the encoder's counts when it has a count."""
        q = self.data.qpos[self._arm_q]  # fancy indexing copies
        counts = self.params.encoder_counts
        if counts:
            res = 2.0 * math.pi / counts
            q = np.round(q / res) * res
        return q

    def arm_targets(self) -> np.ndarray:
        return self._targets.copy()

    def joint_names(self) -> list[str]:
        return self.params.joint_names()

    def arm_efforts(self) -> np.ndarray:
        """Arm joint torques from the servos (N m), with the effort noise drawn for this control
        period."""
        n = self.params.num_joints
        effort = self.data.actuator_force[3 : 3 + n] + self._effort_noise
        kt, quantum = self.params.torque_constant, self.params.current_quantum
        if kt and quantum:
            # the reading is a motor current in counts, returned as torque
            effort = np.round(effort / kt / quantum) * quantum * kt
        return effort

    def mount_force(self) -> np.ndarray | None:
        """The wall force on each arm in the base frame (N): front (x, y) then back (x, y), as a
        force sensor between the base and the arm reads it, with Gaussian noise of
        ``mount_force_noise`` per component drawn for this control period; None without the
        sensors (``mount_force`` off).
        MuJoCo's force sensor gives the force the base exerts on the arm in link 0's frame; at
        rest and without gravity in the plane the wall force is its opposite."""
        p = self.params
        if not p.mount_force:
            return None
        yaw = float(self.data.qpos[self._base_q[2]])
        c, s = math.cos(yaw), math.sin(yaw)
        out = []
        for side in (0, 1):
            f = self.data.sensor(f"mount{side}").data
            world = self.data.site(f"mount{side}").xmat.reshape(3, 3) @ f
            out += [-(c * world[0] + s * world[1]), -(-s * world[0] + c * world[1])]
        return np.array(out) + self._mount_noise

    def arm_errors(self) -> np.ndarray:
        """|target - angle| per arm joint; large where a link is held off its target."""
        return np.abs(self._targets - self.arm_angles())

    def base_speed(self) -> float:
        v = self.data.qvel[self._base_v]
        return float(math.hypot(v[0], v[1]))

    def link_wall_contacts(self) -> set[int]:
        """Indices of the arm links touching a wall; evaluation only (labels for the contact
        detector, ``tools/contact_pr.py``)."""
        return {int(k) for k in self.wall_contacts()[:, 0] if k >= 0}

    def wall_contacts(self) -> np.ndarray:
        """The robot's wall contacts, one row each: the arm link (front arm first, -1 the
        base) and the contact point (x, y) in the world; evaluation only."""
        m, d = self.model, self.data
        link = {int(b): i for i, b in enumerate(self._links)} | {int(self._bodies[0]): -1}
        rows = []
        for c in d.contact[: d.ncon]:
            b1, b2 = int(m.geom_bodyid[c.geom1]), int(m.geom_bodyid[c.geom2])
            for b, other in ((b1, c.geom2), (b2, c.geom1)):
                if b in link and m.geom_contype[other] == 1:
                    rows.append((link[b], c.pos[0], c.pos[1]))
        return np.array(rows, float).reshape(-1, 3)

    def link_poses(self) -> np.ndarray:
        """Actual (x, y, heading) of each link's joint."""
        pos = self.data.xpos[self._links]
        mat = self.data.xmat[self._links]
        return np.column_stack([pos[:, 0], pos[:, 1], np.arctan2(mat[:, 3], mat[:, 0])])


def _wrap(a: float) -> float:
    return (a + math.pi) % (2.0 * math.pi) - math.pi
