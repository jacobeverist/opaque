"""Contact detection and localization methods for one swept arm, from sensor data only.

Each function takes measured joint angles, commands or efforts of the swept arm (a recording's
``sensors.npz``, ``record.py``) and the arm's known geometry. None reads simulator truth.

Frames: points are in the root frame of ``darkmapper.robots.arm.body`` (base centre, x toward
the back, so the front arm starts at (-r, 0) heading pi). Joint i of an arm turns links i..n-1
about +z, so a force f at point p on link k loads joints 0..k with torque cross(p - o_i, f).

Torque: the cited methods assume a measured joint-torque residual. Here the external torque on
each joint is estimated from the position servo law (this project's adaptation):

    tau_ext = -(clip(kp * (command - angle) - kv * velocity, +-max_torque) - damping * velocity)

with the command delayed by the servo latency, or with the actuator force ``arm_efforts()`` in
place of the clipped servo term (the effort track). It holds at rest or in slow motion for P
servos with known gains and no gravity; it leaves out link inertia.
"""

from __future__ import annotations


import numpy as np

from darkmapper.robots.arm.contacts import (  # noqa: F401  (moved to src; re-exported here)
    CORNER_STEP_DEG,
    SURFACE_STEP,
    _line_fit,
    arm_geometry,
    candidates,
    fit_contact,
    fit_pair,
    links,
    pair_candidates,
    pair_residuals,
    point_torques,
    residual_link,
    surface,
    torque_error,
)


def servo_act(command, angles, velocity, servo) -> np.ndarray:
    """The servo's output torque from its own law, rows of frames by joints: kp on the angle
    error, kv on the speed and, when ``servo["ki"]`` is set (the "pid" controller, as the
    XM430's position mode), a replica of its integral term, summed at the control period with the
    integral clamped so ki times it stays within the torque limit. The simulated servo sums the
    integral at every physics step, so the replica is an approximation at control rate; it starts
    at zero at the first row."""
    err = command - angles
    act = servo["kp"] * err - servo["kv"] * velocity
    ki = servo.get("ki", 0.0)
    if ki:
        lim = servo["max_torque"] / ki
        integral = np.zeros(err.shape[1])
        for t in range(len(err)):
            integral = np.clip(integral + err[t] * servo["dt"], -lim, lim)
            act[t] += ki * integral
    return np.clip(act, -servo["max_torque"], servo["max_torque"])


def servo_torque(command, angles, velocity, servo, effort=None) -> np.ndarray:
    """External joint torque estimate (N m), rows of frames by joints; see the module doc."""
    if effort is None:
        act = servo_act(command, angles, velocity, servo)
    else:
        act = effort
    return -(act - servo["damping"] * velocity)


def momentum_residual(params, angles, odometry, command, servo, k_obs: float,
                      effort=None) -> np.ndarray:
    """D2, generalized-momentum observer (Haddadin, De Luca & Albu-Schaeffer 2017, Sec. III-C,
    eqs. 29-31): r = K (p(t) - p(0) - integral(tau_act + tau_passive - bias + Mdot qdot + r)),
    with p = M(q) qdot, evaluated on the robot's own model without walls (``build_mjcf``) at the
    measured arm angles and the odometry base pose. Velocities are backward differences;
    ``Mdot qdot`` is (M_k - M_k-1) / dt qdot_k. ``tau_act`` is the servo law (or ``effort``);
    joint dry friction is not modelled. Returns r for the 12 arm joints, rows of frames, in the
    sign of ``servo_torque`` (the torque the wall applies)."""
    import mujoco

    from darkmapper.sim.mujoco_arm import build_mjcf

    model = mujoco.MjModel.from_xml_string(build_mjcf(params, [], (0.0, 0.0, 0.0)))
    data = mujoco.MjData(model)
    n = params.num_links
    names = ["base_x", "base_y", "base_yaw"] + [f"front_j{k}" for k in range(n)] + \
        [f"back_j{k}" for k in range(n)]
    qadr = np.array([model.joint(x).qposadr[0] for x in names])
    vadr = np.array([model.joint(x).dofadr[0] for x in names])
    arm = vadr[3:]
    dt = servo["dt"]
    pos = np.column_stack([odometry, angles])
    pos[:, 2] = np.unwrap(pos[:, 2])
    vel = velocity(pos, dt)
    if effort is None:
        act = servo_act(delayed(command, servo["latency"]), angles, vel[:, 3:], servo)
    else:
        act = effort
    r = np.zeros_like(angles)
    integral = np.zeros(len(arm))
    mfull = np.zeros((model.nv, model.nv))
    m_prev = None
    p0 = None
    for t in range(len(pos)):
        data.qpos[qadr] = pos[t]
        data.qvel[vadr] = vel[t]
        mujoco.mj_forward(model, data)
        mujoco.mj_fullM(model, data, mfull)
        p = (mfull @ data.qvel)[arm]
        mdot_v = np.zeros(len(arm)) if m_prev is None else ((mfull - m_prev) @ data.qvel)[arm] / dt
        m_prev = mfull.copy()
        if p0 is None:
            p0 = p
        integral += (act[t] + data.qfrc_passive[arm] - data.qfrc_bias[arm] + mdot_v + r[t - 1]
                     if t else act[t] + data.qfrc_passive[arm] - data.qfrc_bias[arm]) * dt
        r[t] = k_obs * (p - p0 - integral)
    return r


def velocity(angles: np.ndarray, dt: float) -> np.ndarray:
    """Joint velocity by backward differences, rows of frames (first row zero)."""
    v = np.zeros_like(angles)
    v[1:] = np.diff(angles, axis=0) / dt
    return v


def delayed(command: np.ndarray, latency: int) -> np.ndarray:
    """Commands as the actuators see them: ``latency`` control steps late."""
    if latency == 0:
        return command
    out = np.empty_like(command)
    out[latency:] = command[:-latency]
    out[:latency] = command[0]
    return out


