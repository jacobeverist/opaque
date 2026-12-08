"""Pose against the legacy maps/Pose.py arithmetic, up to float rounding."""

import sys
from collections.abc import Callable
from pathlib import Path

import numpy as np

from darkmapper.geometry.pose import Pose

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from darkmapper.mapping.legacy_pose import Pose as LegacyPose  # noqa: E402


def test_pose_matches_legacy(close: Callable[..., bool]) -> None:
    rng = np.random.default_rng(0)
    for _ in range(100):
        pose = list(rng.normal(size=3) * 2)
        pts = rng.normal(size=(10, 2)) * 3
        old, new = LegacyPose(pose), Pose(pose)
        want = np.array([old.convertGlobalToLocal(list(p)) for p in pts])
        assert close(new.global_to_local(pts), want)
        want = np.array([old.convertLocalToGlobal(list(p)) for p in pts])
        assert close(new.local_to_global(pts), want)
        q = list(rng.normal(size=3))
        assert close(new.global_pose_to_local(q), old.convertGlobalPoseToLocal(q))
        assert close(new.local_offset_to_global(q), old.convertLocalOffsetToGlobal(q))


def test_local_points_to_global_is_local_to_global() -> None:
    rng = np.random.default_rng(1)
    for k in range(200):
        pose = [0.0, 0.0, 0.0] if k % 4 == 0 else list(rng.normal(size=3) * 2)
        pts = (rng.normal(size=(13, 2)) * 0.5).tolist()
        want = Pose(pose).local_to_global(np.array(pts)).tolist()
        assert Pose(pose).local_points_to_global(pts) == want
