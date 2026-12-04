"""MuJoCo snake against the Bullet calibration responses (tests/fixtures/bullet_response.npz)."""

import math
import time
from pathlib import Path

import numpy as np
import pytest
import shapely

from darkmapper.sim import calibration
from darkmapper.sim.mujoco_snake import MuJoCoSnake
from darkmapper.sim.robot import RobotParams
from darkmapper.sim.worlds import load_map_file

ROOT = Path(__file__).resolve().parents[2]
WALLS = load_map_file(ROOT / "src" / "testData" / "curveEnv" / "mapFile0004.txt")


class Adapter:
    num_joints = 39

    def __init__(self) -> None:
        self.m = MuJoCoSnake(walls=WALLS)

    def set_target(self, i: int, angle: float) -> None:
        self.m.set_joint_target(i, angle)

    def set_limit(self, i: int, impulse: float) -> None:
        self.m.set_joint_force_limit(i, impulse)

    def step(self) -> None:
        self.m.step()

    def angle(self, i: int) -> float:
        return float(self.m.joint_angles()[i])

    def seg_pose(self, i: int) -> tuple[float, float, float]:
        x, y, h = self.m.link_poses()[i]
        return float(x), float(y), float(h)


@pytest.fixture(scope="module")
def runs() -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], float]:
    with np.load(ROOT / "tests" / "fixtures" / "bullet_response.npz") as f:
        bullet = {k: f[k] for k in f.files}
    start = time.perf_counter()
    mj = calibration.run_all(Adapter)
    return mj, bullet, time.perf_counter() - start


def wrap(a: np.ndarray) -> np.ndarray:
    return np.angle(np.exp(1j * a))


def test_world_loader() -> None:
    assert [w.shape for w in WALLS] == [(202, 2), (2, 2)]
    assert shapely.Polygon(WALLS[0]).is_valid


def test_start_pose_matches_bullet(runs) -> None:
    mj, bullet, _ = runs
    for key in ("start_seg_poses", "settled_seg_poses"):
        assert np.allclose(mj[key][:, :2], bullet[key][:, :2], atol=1e-3)
        assert np.allclose(wrap(mj[key][:, 2] - bullet[key][:, 2]), 0, atol=1e-3)


def test_heading_rule(runs) -> None:
    mj, _, _ = runs
    poses, angles = mj["wave_seg_poses"], mj["wave_trace"][-1]
    # heading[i + 1] = heading[i] - angle[i], as in the legacy probe
    assert np.allclose(wrap(poses[1:, 2] - poses[:-1, 2] + angles), 0, atol=1e-9)
    # hinges at the segment ends: centres are seg_length * cos(angle / 2) apart
    spacing = np.linalg.norm(np.diff(poses[:, :2], axis=0), axis=1)
    assert np.allclose(spacing, RobotParams().seg_length * np.cos(angles / 2), atol=1e-6)


def test_free_joints_track_like_bullet(runs) -> None:
    mj, bullet, _ = runs
    err = np.degrees(np.abs(mj["free_trace"] - bullet["free_trace"]))
    assert err.max() < 3.0
    final = np.degrees(mj["free_trace"][-1])
    assert np.allclose(final, calibration.FREE_TARGETS_DEG, atol=0.5)


def test_mid_joint_blocked_by_walls(runs) -> None:
    mj, bullet, _ = runs
    rigid = np.degrees(mj["mid_rigid_trace"])
    assert np.abs(rigid - np.degrees(bullet["mid_rigid_trace"])).max() < 3.0
    assert 25.0 < rigid[-1] < 29.9  # walls stop it short of the 30 deg target
    compliant = np.degrees(mj["mid_compliant_trace"])
    assert np.abs(compliant - np.degrees(bullet["mid_compliant_trace"])).max() < 5.0
    assert compliant[-1] > -20.0  # weak motor cannot reach -30 deg against the body


def test_wave_stays_inside_walls(runs) -> None:
    mj, bullet, _ = runs
    poses = mj["wave_seg_poses"]
    assert shapely.contains_xy(shapely.Polygon(WALLS[0]), poses[:, 0], poses[:, 1]).all()
    assert np.abs(mj["wave_trace"]).max() <= math.pi / 2 + math.radians(1.0)
    err = np.degrees(np.abs(mj["wave_trace"][-1] - mj["wave_targets"]))
    bullet_err = np.degrees(np.abs(bullet["wave_trace"][-1] - bullet["wave_targets"]))
    assert abs(err.mean() - bullet_err.mean()) < 5.0


def test_held_posture_does_not_drift() -> None:
    # Bullet holds the wave posture against the walls with 0.003 m drift over 480 frames
    m = MuJoCoSnake(walls=WALLS)
    m.set_joint_targets(np.radians([70.0 * math.cos(i * 2 * math.pi / 8) for i in range(39)]))
    for _ in range(120):
        m.step()
    start = m.link_poses()[19, :2]
    for _ in range(480):
        m.step()
    assert np.hypot(*(m.link_poses()[19, :2] - start)) < 0.01


def test_compliant_joint_switches_drive() -> None:
    m = MuJoCoSnake(walls=WALLS)
    m.set_joint_force_limit(5, 0.005)
    assert not m.data.eq_active[m._eq[5]] and m.data.eq_active[m._eq[6]]
    m.set_joint_force_limit(5, 1000.0)
    assert m.data.eq_active[m._eq[5]]


def test_speed(runs) -> None:
    _, _, seconds = runs
    assert seconds < 10.0  # about 0.2 s on an M-series laptop
