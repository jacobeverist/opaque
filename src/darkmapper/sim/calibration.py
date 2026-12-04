"""Calibration scenarios: recorded once on the legacy Bullet probe, run on MuJoCo in tests.

Each scenario starts from a fresh simulator in the standard start pose inside the junction map and
records joint-angle traces. ``tools/record_bullet_response.py`` (removed with the Bullet
extension; see git history) ran them on the legacy Bullet probe to produce
``tests/fixtures/bullet_response.npz``; ``tests/sim`` runs them on MuJoCo and compares.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import Protocol

import numpy as np


class CalibrationProbe(Protocol):
    """Minimal simulator interface used by the scenarios (angles in radians)."""

    num_joints: int

    def set_target(self, i: int, angle: float) -> None: ...

    def set_limit(self, i: int, impulse: float) -> None:
        """Motor limit as a Bullet impulse per 1/240 s substep (1000 rigid, 0.005 compliant)."""
        ...

    def step(self) -> None:
        """Advance one 1/60 s frame."""
        ...

    def angle(self, i: int) -> float: ...

    def seg_pose(self, i: int) -> tuple[float, float, float]:
        """Ground-truth segment centre and heading ``(x, y, heading)``."""
        ...


Factory = Callable[[], CalibrationProbe]

FREE_JOINTS = (0, 1, 37, 38)
FREE_TARGETS_DEG = (20.0, 10.0, -5.0, -20.0)
MID_JOINT = 19


def _trace(p: CalibrationProbe, joints: tuple[int, ...], frames: int) -> np.ndarray:
    out = np.empty((frames, len(joints)))
    for f in range(frames):
        p.step()
        out[f] = [p.angle(j) for j in joints]
    return out


def _seg_poses(p: CalibrationProbe) -> np.ndarray:
    return np.array([p.seg_pose(i) for i in range(p.num_joints + 1)])


def run_all(factory: Factory) -> dict[str, np.ndarray]:
    """Run every scenario; returns arrays keyed by scenario name."""
    out: dict[str, np.ndarray] = {}

    p = factory()
    out["start_seg_poses"] = _seg_poses(p)
    for _ in range(10):
        p.step()
    out["settled_seg_poses"] = _seg_poses(p)

    p = factory()
    for j, deg in zip(FREE_JOINTS, FREE_TARGETS_DEG, strict=True):
        p.set_target(j, math.radians(deg))
    out["free_trace"] = _trace(p, FREE_JOINTS, 120)

    p = factory()
    p.set_target(MID_JOINT, math.radians(30.0))
    out["mid_rigid_trace"] = _trace(p, (MID_JOINT,), 60)[:, 0]
    p.set_limit(MID_JOINT, 0.005)
    p.set_target(MID_JOINT, math.radians(-30.0))
    out["mid_compliant_trace"] = _trace(p, (MID_JOINT,), 120)[:, 0]

    p = factory()
    wave = np.radians([70.0 * math.cos(i * 2 * math.pi / 8) for i in range(p.num_joints)])
    for i, a in enumerate(wave):
        p.set_target(i, float(a))
    out["wave_targets"] = wave
    out["wave_trace"] = _trace(p, tuple(range(p.num_joints)), 120)
    out["wave_seg_poses"] = _seg_poses(p)
    return out
