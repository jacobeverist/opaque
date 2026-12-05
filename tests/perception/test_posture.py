"""GPAC pose and postures against the legacy node values."""

from typing import Any

from darkmapper.perception.posture import gpac_pose, stabilized_root_pose, to_gpac


def test_gpac_matches_legacy(perception: dict[int, dict[str, Any]]) -> None:
    for rec in perception.values():
        pose = gpac_pose(rec["local_posture"])
        assert pose == rec["local_gpac_pose"]
        assert to_gpac(rec["local_posture"], pose) == rec["gpac_posture"]
        assert to_gpac(rec["corrected_posture"], pose) == rec["stable_gpac_posture"]


def test_stabilized_root_pose_matches_legacy(perception: dict[int, dict[str, Any]]) -> None:
    for rec in perception.values():
        occ = [data for kind, data in rec["events"] if kind == "occ"]
        for data in occ:
            pose = stabilized_root_pose(rec["local_posture"], data["posture"])
            assert pose == data["root_pose"]
