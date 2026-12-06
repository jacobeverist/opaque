"""The probe in the junction map: movement, estimation without ground truth, behaviors.

The tests share one probe and run in file order, each continuing from the state the previous
one left (as the former src/tests/smoke_test.py did). A few seconds in all.
"""

import math
from typing import Any

import pytest

from darkmapper.config import RunConfig, load_walls
from darkmapper.estimation.contacts import AverageContacts
from darkmapper.robots.snake.behaviors.front_extend import FrontExtend
from darkmapper.robots.snake.behaviors.hold_position import HoldPosition
from darkmapper.robots.snake.probe import MuJoCoProbe

STATE: dict[str, Any] = {}


@pytest.fixture(scope="module")
def probe() -> MuJoCoProbe:
    r = RunConfig().robot
    p = MuJoCoProbe(
        r.quat, r.pos, r.num_segs, r.seg_length, r.seg_height, r.seg_width, r.max_torque, r.friction
    )
    p.setWalls(load_walls())
    return p


def test_servos_bend_the_body(probe: MuJoCoProbe) -> None:
    start = probe.getActualJointPose(9)
    for i in range(probe.getNumJoints()):
        probe.setServo(i, 20.0 if i < 10 else 0.0)
    for _ in range(300):
        probe.frameStarted()
    bent = [probe.getServo(i) for i in range(5)]
    rest = [probe.getServo(i) for i in range(20, 25)]
    # walls of the 0.4 m tube stop some joints short of the 20 degree command
    assert sum(bent) / len(bent) > math.radians(5.0), bent
    assert all(abs(r) < math.radians(5.0) for r in rest), rest
    end = probe.getActualJointPose(9)
    assert all(math.isfinite(v) for v in end) and end != start


def test_estimator_reads_no_ground_truth(probe: MuJoCoProbe, monkeypatch: Any) -> None:
    insertion = probe.getActualJointPose(19)

    def no_ground_truth(*args: Any) -> None:
        raise AssertionError("estimator read ground truth")

    monkeypatch.setattr(probe, "getActualJointPose", no_ground_truth)
    contacts = AverageContacts(probe, insertion)
    contacts.setMask([1.0] * probe.getNumJoints())
    for _ in range(50):
        probe.frameStarted()
        contacts.step(probe.getProbeState())
    contacts.resetPose(contacts.getAveragePose(19))
    est = contacts.getAveragePose(19)
    assert all(math.isfinite(v) for v in est)
    assert math.hypot(est[0] - insertion[0], est[1] - insertion[1]) < 0.5, (est, insertion)
    STATE["contacts"] = contacts


def _run(probe: MuJoCoProbe, behavior: Any, frames: int) -> bool:
    contacts = STATE["contacts"]
    for _ in range(frames):
        state = probe.getProbeState()
        contacts.step(state)
        done = behavior.step(state)
        for i, angle in enumerate(behavior.getJoints()):
            if angle is not None:
                probe.setServo(i, angle)
        probe.frameStarted()
        if done:
            return True
    return False


def test_hold_position_holds(probe: MuJoCoProbe) -> None:
    hold = HoldPosition(probe.robotParam)
    hold.reset(probe.getProbeState())
    n = probe.getNumJoints()
    before = [probe.getServo(i) for i in range(n)]
    assert not _run(probe, hold, 50)
    after = [probe.getServo(i) for i in range(n)]
    assert max(abs(a - b) for a, b in zip(before, after, strict=True)) < math.radians(2.0)


def test_front_extend_moves_tip(probe: MuJoCoProbe) -> None:
    contacts = STATE["contacts"]
    extend = FrontExtend(probe.robotParam, contacts, True)
    extend.reset(probe.getProbeState(), True)
    tip0 = contacts.getAveragePose(0)
    _run(probe, extend, 300)
    tip1 = contacts.getAveragePose(0)
    assert all(math.isfinite(v) for v in tip1)
    assert math.hypot(tip1[0] - tip0[0], tip1[1] - tip0[1]) > 0.05
