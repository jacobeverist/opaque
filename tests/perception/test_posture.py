"""GPAC pose and postures against the legacy node values.

Equal bitwise on the machine that recorded the fixtures; numpy selects its vectorized sin/cos by
CPU, so other machines differ in the last digits and the comparison has a tolerance."""

from typing import Any

import numpy as np

from darkmapper.perception.posture import gpac_pose, stabilized_root_pose, to_gpac


def close(a: Any, b: Any) -> None:
    np.testing.assert_allclose(np.asarray(a, float), np.asarray(b, float), rtol=0, atol=1e-9)


def test_gpac_matches_legacy(perception: dict[int, dict[str, Any]]) -> None:
    for rec in perception.values():
        pose = gpac_pose(rec["local_posture"])
        close(pose, rec["local_gpac_pose"])
        close(to_gpac(rec["local_posture"], pose), rec["gpac_posture"])
        close(to_gpac(rec["corrected_posture"], pose), rec["stable_gpac_posture"])


def test_stabilized_root_pose_matches_legacy(perception: dict[int, dict[str, Any]]) -> None:
    for rec in perception.values():
        occ = [data for kind, data in rec["events"] if kind == "occ"]
        for data in occ:
            pose = stabilized_root_pose(rec["local_posture"], data["posture"])
            close(pose, data["root_pose"])
