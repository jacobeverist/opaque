"""Planar snake robot in MuJoCo.

Reproduces the legacy Bullet model (``src/modules/bulletprobe/BulletSnake.cpp``):

- segments are boxes chained by vertical hinges at their ends, limits +/- joint_limit;
- the ground is frictionless in Bullet, so the model is planar (slide x, slide y, hinge z on the
  first segment) with no ground and no gravity;
- the hinge motor is a velocity servo: once per 1/60 s frame the target velocity is set to
  (target - angle) / servo_time, held for four 1/240 s substeps and capped by a per-joint motor
  impulse. Bullet solves it as a constraint together with the contacts, so a rigid joint holds its
  angle while the walls stay solid. Here joints with a limit of at least ``RIGID_IMPULSE`` follow
  a joint equality constraint whose setpoint ramps at the target velocity, solved with the
  contacts; contacts are given higher impedance so walls win when both conflict. Compliant joints
  (the 0.1 and 0.005 limits used by the behaviors) use a force-limited velocity actuator instead,
  so they yield to wall contact like Bullet's weak motors;
- Bullet's per-body linear damping is applied as an external force each substep;
- walls are boxes on the outer side of each polyline edge (Bullet uses zero-thickness meshes).

Map coordinates (x, y) are MuJoCo (x, y); headings are yaw. The hinge axis is -z, so a positive
joint angle turns the next segment clockwise: heading[i + 1] = heading[i] - angle[i], as in the
legacy probe.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any

import mujoco as _mujoco
import numpy as np
import shapely

from .robot import FRAME_DT, SUBSTEPS, RobotParams, impulse_to_torque

mujoco: Any = _mujoco  # the mujoco bindings ship no type information for pyright

# compliant joints: velocity servo gain; matches the Bullet compliant-joint calibration response
KV = 50.0
# joints whose motor limit (Bullet impulse) is at least this are driven by an equality constraint
RIGID_IMPULSE = 1.0
JOINT_SOLREF = "0.01 1"
JOINT_SOLIMP = "0.9 0.95 0.001"
LIMIT_SOLREF = "0.005 1"
# the constraint trails its setpoint by about its time constant; the setpoint leads by this (s)
SETPOINT_LEAD = 0.01
WALL_THICKNESS = 0.1  # Bullet walls are zero-thickness meshes; thin boxes let segments tunnel
WALL_HALF_HEIGHT = 0.1  # the model is planar, so height only affects rendering
CONTACT_SOLREF = "0.01 1"
CONTACT_SOLIMP = "0.99 0.999 0.001"


def build_mjcf(
    params: RobotParams,
    walls: Sequence[np.ndarray],
    start: tuple[float, float, float] = (1.65, 0.0, math.pi),
) -> str:
    """MJCF for the snake in a world of wall polylines. ``start`` is segment 0's (x, y, heading)."""
    p = params
    hx, hy, hz = p.seg_length / 2, p.seg_width / 2, p.seg_height / 2
    fr = f"{p.friction} 0.005 0.0001"
    lim = math.degrees(p.joint_limit)

    # walls are boxes along each polyline edge, shifted outward so the inner face lies on the
    # edge; "outward" is the side away from the free space enclosed by the first polyline
    free = shapely.Polygon(walls[0]) if len(walls) and len(walls[0]) >= 3 else None
    half_t = WALL_THICKNESS / 2
    wall_geoms = []
    for k, poly in enumerate(walls):
        pts = np.asarray(poly, dtype=float)
        for e, (a, b) in enumerate(zip(pts[:-1], pts[1:], strict=True)):
            d = b - a
            length = float(np.hypot(*d))
            if length < 1e-9:
                continue
            n = np.array([d[1], -d[0]]) / length
            mid = (a + b) / 2
            if free is not None and free.contains(shapely.Point(*(mid + 0.01 * n))):
                n = -n
            c = mid + n * (WALL_THICKNESS / 2 if free is not None else 0.0)
            yaw = math.degrees(math.atan2(d[1], d[0]))
            wall_geoms.append(
                f'<geom name="wall{k}_{e}" type="box" pos="{c[0]} {c[1]} 0" euler="0 0 {yaw}" '
                f'size="{length / 2 + half_t} {half_t} {WALL_HALF_HEIGHT}" rgba="0.55 0.6 0.7 1"/>'
            )

    seg_geom = (
        f'<geom type="box" size="{hx} {hy} {hz}" mass="{p.seg_mass}" friction="{fr}" '
        f'rgba="0.8 0.5 0.2 1"/>'
    )
    x0, y0, h0 = start
    body = (
        f'<body name="seg0" pos="{x0} {y0} 0" euler="0 0 {math.degrees(h0)}">'
        '<joint name="root_x" type="slide" axis="1 0 0"/>'
        '<joint name="root_y" type="slide" axis="0 1 0"/>'
        '<joint name="root_yaw" type="hinge" axis="0 0 1"/>' + seg_geom
    )
    for i in range(1, p.num_segs):
        body += (
            f'<body name="seg{i}" pos="{p.seg_length} 0 0">'
            f'<joint name="j{i - 1}" type="hinge" axis="0 0 -1" pos="{-hx} 0 0" '
            f'limited="true" range="{-lim} {lim}" solreflimit="{LIMIT_SOLREF}"/>' + seg_geom
        )
    body += "</body>" * p.num_segs

    actuators = "".join(
        f'<velocity name="m{i}" joint="j{i}" kv="{KV}" forcelimited="true" forcerange="-1 1"/>'
        for i in range(p.num_joints)
    )
    equalities = "".join(
        f'<joint name="e{i}" joint1="j{i}" polycoef="0 0 0 0 0" solref="{JOINT_SOLREF}" '
        f'solimp="{JOINT_SOLIMP}"/>'
        for i in range(p.num_joints)
    )
    return f"""<mujoco model="snake">
  <option timestep="{FRAME_DT / SUBSTEPS}" gravity="0 0 0" integrator="implicitfast"/>
  <visual>
    <headlight ambient="0.4 0.4 0.4" diffuse="0.6 0.6 0.6"/>
    <global offwidth="1280" offheight="720"/>
  </visual>
  <asset>
    <texture name="grid" type="2d" builtin="checker" rgb1="0.92 0.92 0.92" rgb2="0.85 0.85 0.85"
      width="300" height="300"/>
    <material name="grid" texture="grid" texrepeat="40 40"/>
  </asset>
  <default>
    <geom friction="{fr}" solref="{CONTACT_SOLREF}" solimp="{CONTACT_SOLIMP}" condim="3"/>
  </default>
  <worldbody>
    <geom name="floor" type="plane" size="20 20 0.1" pos="0 0 {-hz}" material="grid"
      contype="0" conaffinity="0"/>
    {"".join(wall_geoms)}
    {body}
  </worldbody>
  <actuator>{actuators}</actuator>
  <equality>{equalities}</equality>
</mujoco>"""


class MuJoCoSnake:
    """MuJoCo implementation of ``SnakeRobot``."""

    def __init__(
        self,
        params: RobotParams | None = None,
        walls: Sequence[np.ndarray] = (),
        start: tuple[float, float, float] = (1.65, 0.0, math.pi),
    ) -> None:
        self.params = params or RobotParams()
        self.model = mujoco.MjModel.from_xml_string(build_mjcf(self.params, walls, start))
        self.data = mujoco.MjData(self.model)
        n = self.params.num_joints
        self._qadr = np.array(
            [self.model.jnt_qposadr[self.model.joint(f"j{i}").id] for i in range(n)]
        )
        self._vadr = np.array(
            [self.model.jnt_dofadr[self.model.joint(f"j{i}").id] for i in range(n)]
        )
        self._bodies = np.array(
            [self.model.body(f"seg{i}").id for i in range(self.params.num_segs)]
        )
        self._eq = np.array([self.model.equality(f"e{i}").id for i in range(n)])
        self._mass = self.model.body_mass[self._bodies]
        self._damp = -math.log(1.0 - self.params.linear_damping)  # per-second decay rate
        self._targets = np.zeros(n)
        self._limits = np.full(n, self.params.max_torque)
        self.set_joint_force_limits(self._limits)
        mujoco.mj_forward(self.model, self.data)
        self.time = 0.0

    # control -------------------------------------------------------------------------------
    def set_joint_targets(self, targets: np.ndarray) -> None:
        self._targets[:] = targets

    def set_joint_target(self, i: int, angle: float) -> None:
        self._targets[i] = angle

    def set_joint_force_limits(self, limits: np.ndarray) -> None:
        self._limits[:] = limits
        self._update_drive()

    def set_joint_force_limit(self, i: int, impulse: float) -> None:
        self._limits[i] = impulse
        self._update_drive()

    def _update_drive(self) -> None:
        rigid = self._limits >= RIGID_IMPULSE
        self.data.eq_active[self._eq] = rigid
        torque = np.where(rigid, 0.0, np.asarray(impulse_to_torque(self._limits)))
        self.model.actuator_forcerange[:, 0] = -torque
        self.model.actuator_forcerange[:, 1] = torque

    def step(self) -> None:
        lim = self.params.joint_limit
        target = np.clip(self._targets, -lim, lim)
        q0 = self.joint_angles()
        vel = (target - q0) / self.params.servo_time
        self.data.ctrl[:] = vel
        h = self.model.opt.timestep
        for k in range(SUBSTEPS):
            # rigid joints: setpoint moves at the servo velocity from the angle at frame start
            self.model.eq_data[self._eq, 0] = q0 + vel * (h * (k + 1) + SETPOINT_LEAD)
            self._apply_damping()
            mujoco.mj_step(self.model, self.data)
        # mj_step leaves positions-derived quantities one substep behind qpos
        mujoco.mj_kinematics(self.model, self.data)
        mujoco.mj_comPos(self.model, self.data)
        self.time += FRAME_DT

    def _apply_damping(self) -> None:
        # linear velocity of each segment's centre of mass from the root-subtree spatial velocity
        cvel = self.data.cvel[self._bodies]
        root_com = self.data.subtree_com[0]
        r = self.data.xipos[self._bodies] - root_com
        v = cvel[:, 3:] + np.cross(cvel[:, :3], r)
        self.data.xfrc_applied[self._bodies, :3] = -self._damp * self._mass[:, None] * v

    # state ---------------------------------------------------------------------------------
    def joint_angles(self) -> np.ndarray:
        return self.data.qpos[self._qadr].copy()

    def joint_velocities(self) -> np.ndarray:
        return self.data.qvel[self._vadr].copy()

    def joint_targets(self) -> np.ndarray:
        return self._targets.copy()

    def joint_force_limits(self) -> np.ndarray:
        return self._limits.copy()

    def link_poses(self) -> np.ndarray:
        pos = self.data.xpos[self._bodies]
        mat = self.data.xmat[self._bodies]
        yaw = np.arctan2(mat[:, 3], mat[:, 0])
        return np.column_stack([pos[:, 0], pos[:, 1], yaw])
