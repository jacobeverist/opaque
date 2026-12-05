"""Pose against the legacy maps/Pose.py arithmetic, bitwise."""

import sys
from pathlib import Path

import numpy as np

from darkmapper.geometry.pose import Pose

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from darkmapper.mapping.legacy_pose import Pose as LegacyPose  # noqa: E402


def test_pose_matches_legacy() -> None:
    rng = np.random.default_rng(0)
    for _ in range(100):
        pose = list(rng.normal(size=3) * 2)
        pts = rng.normal(size=(10, 2)) * 3
        old, new = LegacyPose(pose), Pose(pose)
        want = np.array([old.convertGlobalToLocal(list(p)) for p in pts])
        assert (new.global_to_local(pts) == want).all()
        want = np.array([old.convertLocalToGlobal(list(p)) for p in pts])
        assert (new.local_to_global(pts) == want).all()
        q = list(rng.normal(size=3))
        assert new.global_pose_to_local(q) == old.convertGlobalPoseToLocal(q)
        assert new.local_offset_to_global(q) == old.convertLocalOffsetToGlobal(q)
