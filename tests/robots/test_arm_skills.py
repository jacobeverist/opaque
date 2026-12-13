"""The arm's event detectors and skills (``robots/arm/detectors.py``, ``robots/arm/skills.py``)."""

from pathlib import Path

import numpy as np
import pytest
from py_trees.common import Status

from darkmapper import config
from darkmapper import skills as core
from darkmapper.config import RunConfig
from darkmapper.robots.arm import make_arm, skills
from darkmapper.robots.arm.behaviors import DriveTo, Sweep, fan
from darkmapper.robots.arm.body import ArmBody
from darkmapper.robots.arm.detectors import BaseStallDetector, JointContactDetector, frames_at
from darkmapper.sim.mujoco_arm import ArmParams, MuJoCoArm
from darkmapper.skills import Outcome

DEAD_END = str(Path(config.__file__).parent / "data" / "short_dead_end.txt")
WALLS = config.load_walls(DEAD_END)


def make(start=(1.5, 0.0, 0.0), robot: str = "arm") -> tuple[MuJoCoArm, ArmBody]:
    """``robot`` is ``arm`` or ``longarm`` (the same model with 2 long links per arm)."""
    cfg = RunConfig(robot_type=robot, map_file=DEAD_END)
    arm_cfg = getattr(cfg, robot)
    arm_cfg.start = list(start)
    arm, _ = make_arm(cfg, arm_cfg)
    return arm, ArmBody(arm)


def test_contact_needs_the_arm_stopped_with_an_error() -> None:
    d = JointContactDetector(np.zeros(2), frames=3)
    big, small = np.array([0.5, 0.0]), np.array([0.1, 0.0])
    # moving: tracking lag, not a contact
    assert not any(d.update(np.array([0.01 * i, 0.0]), big) for i in range(1, 10))
    # stopped with a small error: settled, not a contact
    assert not any(d.update(np.array([0.09, 0.0]), small) for _ in range(10))
    # stopped with a large error: a contact on the third frame
    assert [d.update(np.array([0.09, 0.0]), big) for _ in range(3)] == [False, False, True]


def test_contact_detector_reset_waits_out_the_command_delay() -> None:
    """After a contact, a new target that leaves the arm still for the command delay is not a
    contact at once: ``reset`` restarts the count and skips ``grace`` still frames."""
    d = JointContactDetector(np.zeros(2), frames=3)
    still, big = np.zeros(2), np.array([0.5, 0.0])
    assert [d.update(still, big) for _ in range(3)][-1]  # a contact
    d.reset(grace=2)
    assert [d.update(still, big) for _ in range(5)] == [False] * 4 + [True]


def test_sweep_with_latency_reports_no_contact_in_free_space() -> None:
    """Commands delayed by 6 control steps, more than the detector's stall frames: a sweep that
    touches nothing reports no contact."""
    arm = MuJoCoArm(ArmParams(latency=6))
    sweep = Sweep(arm, fan(True, num_links=6), lambda: None, lambda: None)
    for _ in sweep.run():
        arm.step()
    assert sweep.contacts == 0


def test_base_stall_waits_for_warmup() -> None:
    d = BaseStallDetector(frames=3, warmup=5)
    assert [d.update(0.0) for _ in range(6)] == [False] * 5 + [True]
    assert not d.update(0.2)  # moving again


def finish(gen, arm) -> int:
    frames = 0
    for _ in gen:
        arm.step()
        frames += 1
    return frames


@pytest.mark.parametrize("robot", ["arm", "longarm"])
def test_skill_runs_the_same_frames_as_its_motion(robot: str) -> None:
    a1, _ = make((1.0, 0.0, 0.0), robot)
    a2, _ = make((1.0, 0.0, 0.0), robot)
    targets = fan(True, a1.params.num_links)
    alone = finish(Sweep(a1, targets, lambda: None, lambda: None).run(), a1)
    skill = skills.sweep(a2, targets, lambda: None, lambda: None)
    assert finish(core.tick(skill), a2) == alone
    assert skill.status == Status.SUCCESS and skill.outcome is Outcome.DONE
    assert np.array_equal(a1.arm_angles(), a2.arm_angles())
    assert skill.motion.ends[Outcome.CONTACT] == skill.motion.contacts > 0


def test_drive_outcomes() -> None:
    arm, body = make((1.0, 0.0, 0.0))
    reach = skills.drive_to(arm, (1.3, 0.0), body.est_base_pose)
    finish(core.tick(reach), arm)
    assert reach.status == Status.SUCCESS and reach.outcome is Outcome.REACHED
    # the straight front arm meets the end wall at x = 2.6
    wall = skills.drive_to(arm, (3.0, 0.0), body.est_base_pose)
    finish(core.tick(wall), arm)
    assert wall.status == Status.FAILURE and wall.outcome is Outcome.STALLED


def test_precondition_failure_never_starts_the_motion() -> None:
    arm, body = make()
    skill = skills.drive_to(arm, (float("nan"), 0.0), body.est_base_pose)
    assert finish(core.tick(skill), arm) == 0
    assert skill.status == Status.FAILURE and skill.outcome is Outcome.PRECONDITION_FAILED
    assert skill.motion is None
    bad = skills.sweep(arm, [[0.0] * 3], lambda: None, lambda: None)
    finish(core.tick(bad), arm)
    assert bad.outcome is Outcome.PRECONDITION_FAILED


def test_invariant_failure_ends_the_skill() -> None:
    arm, _ = make()
    frames = [0]

    def invariant() -> str | None:
        frames[0] += 1
        return "broken" if frames[0] > 3 else None

    skill = core.Skill(
        "sweep",
        lambda: Sweep(arm, fan(True, arm.params.num_links), lambda: None, lambda: None),
        success=[Outcome.DONE],
        invariant=invariant,
    )
    assert finish(core.tick(skill), arm) == 4
    assert skill.status == Status.FAILURE and skill.outcome is Outcome.INVARIANT_VIOLATED


def test_interrupt_halts_the_base() -> None:
    arm = MuJoCoArm(walls=WALLS, start=(1.0, 0.0, 0.0))
    skill = skills.drive_to(arm, (1.3, 0.0), lambda: list(arm.odometry()))
    for _ in range(5):
        skill.tick_once()
        arm.step()
    assert np.abs(arm._base_cmd).max() > 0
    skill.stop(Status.INVALID)
    assert np.abs(arm._base_cmd).max() == 0
    assert isinstance(skill.motion, DriveTo)


@pytest.mark.parametrize("robot", ["arm", "longarm"])
def test_contact_detector_precision_against_the_simulator(robot: str) -> None:
    """Every contact the detector reports has a link of the front arm touching a wall in the
    detector's window (``tools/contact_pr.py`` measures precision and recall over more cases)."""
    arm, _ = make(robot=robot)
    n = arm.params.num_links
    sweep = Sweep(arm, fan(True, n), lambda: None, lambda: None)
    recent: list[bool] = []
    detected = []
    index = 0
    for _ in sweep.run():
        arm.step()
        recent = [*recent[-4:], any(i < n for i in arm.link_wall_contacts())]
        if sweep.index != index:
            index = sweep.index
            if sweep.last_end is Outcome.CONTACT:
                detected.append(any(recent))
            recent = []
    assert detected and all(detected)


def test_frame_counts_scale_with_the_control_period() -> None:
    assert frames_at(120, 1 / 60) == 120
    assert frames_at(120, 1 / 120) == 240
    assert frames_at(5, 1 / 10) == 1
