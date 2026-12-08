"""Skeleton of the recorded node hulls against the legacy computeFullSkeleton outputs."""

from collections.abc import Callable
from typing import Any

from darkmapper.perception.hull import gpac_hull
from darkmapper.perception.skeleton import compute_skeleton, is_featureless


def test_skeleton_matches_legacy(
    perception: dict[int, dict[str, Any]], close: Callable[..., bool]
) -> None:
    for node_id, rec in perception.items():
        p = rec["params"]
        posture = rec["stable_gpac_posture"]
        gpac = rec["local_gpac_pose"]
        first = compute_skeleton(
            gpac_hull(rec["a_vert"], gpac), posture, node_id, p["use_bloom"], p["use_bend"]
        )
        assert first.is_bowtie == rec["is_bowtie"]
        sk = first
        if first.is_bowtie:
            sk = compute_skeleton(
                gpac_hull(rec["c_vert"], gpac), posture, node_id, p["use_bloom"], p["use_bend"]
            )
        assert close(sk.long_paths, rec["long_paths"])
        assert close(sk.medial_long_paths, rec["medial_long_paths"])
        assert close(sk.medial_tail_cuts, rec["medial_tail_cuts"])
        # widths and features hold angDeriv2, a second finite difference, which magnifies rounding
        assert close(sk.medial_widths, rec["long_medial_widths"], rel=1e-6)
        assert close(sk.bowtie_values, rec["bowtie_values"])
        assert close(sk.spatial_features, rec["spatial_features"], rel=1e-6)
        assert close(sk.medial_long_paths[0], rec["medial_gpac"])


def test_leafs_and_featureless_match_legacy(perception: dict[int, dict[str, Any]]) -> None:
    for node_id, rec in perception.items():
        p = rec["params"]
        hull = rec["c_vert"] if rec["is_bowtie"] else rec["a_vert"]
        sk = compute_skeleton(
            gpac_hull(hull, rec["local_gpac_pose"]),
            rec["stable_gpac_posture"],
            node_id,
            p["use_bloom"],
            p["use_bend"],
        )
        if not rec["is_bowtie"]:
            assert sk.num_leafs == rec["num_leafs"]
        assert is_featureless(sk.medial_long_paths[0]) == rec["is_featureless"]


def test_extend_short_paths() -> None:
    """Skeleton paths of 3 or 4 pixels (small hulls) extend along their end steps; the averaged
    directions need 5 pixels."""
    from darkmapper.perception.skeleton import _extend

    for n in (3, 4, 6):
        path = [(float(i), 0.0) for i in range(n)]
        head, tail = _extend(path, 10)
        assert head == (-10.0, 0.0) and tail == (n - 1 + 10.0, 0.0)
