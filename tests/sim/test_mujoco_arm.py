"""Base motion, arm contact and odometry of the MuJoCo base + arm model."""

import math

import numpy as np
import pytest

from darkmapper.sim.mujoco_arm import ArmParams, MuJoCoArm, build_mjcf


def drive(arm: MuJoCoArm, target: np.ndarray, frames: int = 600) -> None:
    for _ in range(frames):
        x, y, yaw = arm.base_pose()
        dx, dy = target[0] - x, target[1] - y
        c, s = math.cos(yaw), math.sin(yaw)
        dyaw = (target[2] - yaw + math.pi) % (2 * math.pi) - math.pi
        arm.set_base_velocity(2.0 * (c * dx + s * dy), 2.0 * (-s * dx + c * dy), 2.0 * dyaw)
        arm.step()


def test_base_reaches_commanded_pose() -> None:
    arm = MuJoCoArm()
    target = np.array([0.5, -0.3, 0.8])
    drive(arm, target)
    x, y, yaw = arm.base_pose()
    assert math.hypot(x - target[0], y - target[1]) < 0.01
    assert abs(yaw - target[2]) < math.radians(1.0)


def test_arm_stops_at_wall_with_joint_error() -> None:
    # wall 0.5 m to the left of the base; the front arm (0.9 m) swings into it
    wall = [np.array([[-2.0, 0.5], [2.0, 0.5]])]
    arm = MuJoCoArm(walls=wall)
    free = MuJoCoArm()
    for a in (arm, free):
        a.set_arm_targets([math.pi / 2, 0, 0, 0, 0, 0] + [0.0] * 6)  # front arm, back straight
        for _ in range(300):
            a.step()
    assert free.arm_errors().max() < 0.05
    assert arm.arm_errors().max() > 0.3  # the outer joints yield and fold along the wall
    assert arm.link_poses()[:, 1].max() < 0.5


def test_odometry_noise() -> None:
    def run(noise: float) -> float:
        arm = MuJoCoArm(ArmParams(odom_noise=noise), seed=1)
        drive(arm, np.array([1.0, 0.0, 0.0]), frames=300)
        drive(arm, np.array([1.0, 0.5, 1.5]), frames=300)
        return float(np.hypot(*(arm.odometry()[:2] - arm.base_pose()[:2])))

    assert run(0.0) < 1e-6
    assert run(0.2) > 1e-3


def test_control_period_does_not_change_the_physics() -> None:
    """A held target reached in 1 s at 60 Hz and at 120 Hz control (same physics step)."""
    target = [0.5] + [0.0] * 11
    angles = []
    for control_dt, steps in ((1 / 60, 60), (1 / 120, 120)):
        arm = MuJoCoArm(ArmParams(control_dt=control_dt))
        arm.set_arm_targets(target)
        for _ in range(steps):
            arm.step()
        assert arm.time == pytest.approx(1.0)
        angles.append(arm.arm_angles())
    assert np.allclose(angles[0], angles[1], atol=1e-9)


def test_timestep_must_divide_control_period() -> None:
    with pytest.raises(ValueError, match="does not divide"):
        MuJoCoArm(ArmParams(control_dt=1 / 100))


def test_latency_delays_commands() -> None:
    def first_motion(latency: int) -> int:
        arm = MuJoCoArm(ArmParams(latency=latency))
        arm.set_arm_targets([0.5] + [0.0] * 11)
        for k in range(1, 20):
            arm.step()
            if arm.arm_angles()[0] > 1e-6:
                return k
        raise AssertionError("joint did not move")

    assert first_motion(3) == first_motion(0) + 3


def test_arm_efforts_hold_against_a_wall() -> None:
    wall = [np.array([[-2.0, 0.5], [2.0, 0.5]])]
    arm = MuJoCoArm(walls=wall)
    arm.set_arm_targets([math.pi / 2] + [0.0] * 11)
    for _ in range(300):
        arm.step()
    assert np.abs(arm.arm_efforts()).max() > 0.5  # servos push against the wall


def test_ideal_servo_adds_nothing_to_the_model() -> None:
    xml = build_mjcf(ArmParams(), [], (0.0, 0.0, 0.0))
    for attr in ("armature", "frictionloss", 'condim="3"'):
        assert attr not in xml
    assert 'kp="20.0" forcelimited' in xml  # no velocity gain on the position servos


def test_encoder_quantizes_angles() -> None:
    arm = MuJoCoArm(ArmParams(encoder_counts=4096))
    arm.set_arm_targets([0.3] + [0.0] * 11)
    for _ in range(30):
        arm.step()
    counts = arm.arm_angles() / (2 * math.pi / 4096)
    assert np.allclose(counts, np.round(counts), atol=1e-9)


def test_wall_friction_uses_frictional_contacts() -> None:
    xml = build_mjcf(ArmParams(wall_friction=0.5), [np.array([[0.0, 1.0], [1.0, 1.0]])], (0, 0, 0))
    assert 'condim="1"' not in xml and 'friction="0.5 0.005 0.0001"' in xml


def test_base_acceleration_and_speed_limits() -> None:
    arm = MuJoCoArm(ArmParams(base_max_accel=0.6, base_max_speed=0.2))
    arm.set_base_velocity(1.0, 0.0, 0.0)
    arm.step()
    assert arm._base_vel[0] == pytest.approx(0.6 / 60)
    for _ in range(60):
        arm.step()
    assert arm._base_vel[0] == pytest.approx(0.2)
    assert arm.base_speed() == pytest.approx(0.2, abs=0.01)


def test_odometry_scale_error() -> None:
    arm = MuJoCoArm(ArmParams(odom_scale_error=0.1))
    drive(arm, np.array([0.5, 0.0, 0.0]), frames=300)
    assert arm.odometry()[0] == pytest.approx(1.1 * arm.base_pose()[0], rel=1e-6)


def _xm430_pid(**kw: float) -> ArmParams:
    from darkmapper.config import ACTUATOR_PRESETS

    a = ACTUATOR_PRESETS["xm430_pid"]
    d = dict(
        max_torque=a.max_torque,
        kp=a.kp,
        joint_damping=a.damping,
        armature=a.armature,
        frictionloss=a.frictionloss,
        encoder_counts=a.encoder_counts,
        controller=a.controller,
        ki=a.ki,
        torque_constant=a.torque_constant,
        current_quantum=a.current_quantum,
    )
    return ArmParams(**{**d, **kw})


def test_pid_servo_removes_the_steady_error() -> None:
    # dry friction leaves a P servo short of its target; the integral term closes the gap
    target = [0.4] + [0.0] * 11
    p_only, pid = MuJoCoArm(_xm430_pid(ki=0.0)), MuJoCoArm(_xm430_pid())
    for a in (p_only, pid):
        a.set_arm_targets(target)
        for _ in range(600):
            a.step()
    assert 'motor name="front_j0"' in build_mjcf(pid.params, [], (0.0, 0.0, 0.0))
    assert pid.arm_errors().max() <= 2 * math.pi / 4096 + 1e-12  # within one encoder count
    assert p_only.arm_errors().max() > pid.arm_errors().max()


def test_pid_servo_winds_up_to_the_torque_limit_at_a_wall() -> None:
    wall = [np.array([[-2.0, 0.5], [2.0, 0.5]])]
    arm = MuJoCoArm(_xm430_pid(), walls=wall)
    arm.set_arm_targets([math.pi / 2] + [0.0] * 11)
    for _ in range(600):
        arm.step()
    efforts = arm.arm_efforts()
    assert abs(efforts[0]) == pytest.approx(arm.params.max_torque, abs=0.01)  # windup, clamped
    # the reading is a current in counts of 2.69 mA
    counts = efforts / arm.params.torque_constant / arm.params.current_quantum
    assert np.allclose(counts, np.round(counts), atol=1e-6)


def _self_contacts(arm: MuJoCoArm, angles: list[float]) -> int:
    """Robot-robot contacts with the arms at ``angles`` (front joints then back joints)."""
    from darkmapper.sim.mujoco_arm import mujoco

    m, d = arm.model, arm.data
    for name, q in zip(arm.params.joint_names(), angles, strict=True):
        d.qpos[m.jnt_qposadr[m.joint(name).id]] = q
    mujoco.mj_forward(m, d)
    robot = 2
    return sum(
        1
        for c in d.contact[: d.ncon]
        if m.geom_contype[c.geom1] == robot and m.geom_contype[c.geom2] == robot
    )


def test_links_collide_with_each_other() -> None:
    arm = MuJoCoArm()
    n = arm.params.num_links
    # every joint of the front arm bent 2.5 rad one way: the coil overlaps itself
    assert _self_contacts(arm, [0.0] + [2.5] * (n - 1) + [0.0] * n) > 0


@pytest.mark.parametrize(
    "params", [ArmParams(), ArmParams(num_links=2, link_length=0.45, link_width=0.05)]
)
def test_sweep_targets_keep_the_arm_clear_of_itself(params: ArmParams) -> None:
    from darkmapper.robots.arm.behaviors import fan

    arm = MuJoCoArm(params)
    n = params.num_links
    for direction in (True, False):
        prev = np.zeros(2 * n)
        for target in fan(direction, n):
            t = np.array(target)
            for s in np.linspace(0.0, 1.0, 11):
                assert _self_contacts(arm, list(prev + s * (t - prev))) == 0, (direction, target)
            prev = t
