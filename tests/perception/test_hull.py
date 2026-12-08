"""Hulls from recorded maps and postures against the legacy node hulls."""

from collections.abc import Callable
from typing import Any

from darkmapper.perception.hull import gpac_hull, map_hull, static_hull
from darkmapper.perception.local_maps import Grid


def test_hulls_match_legacy(
    perception: dict[int, dict[str, Any]], close: Callable[..., bool]
) -> None:
    for rec in perception.values():
        p = rec["params"]
        grid = Grid(p["pixel_size"], p["map_size"])
        hull = map_hull(rec["occ_map"], grid)
        assert close(hull, rec["a_vert"])
        if rec["c_vert"]:
            static = static_hull(rec["corrected_posture"], p["seg_length"], p["seg_width"])
            assert close(static, rec["c_vert"])
        source = rec["c_vert"] if rec["is_bowtie"] else rec["a_vert"]
        assert close(gpac_hull(source, rec["local_gpac_pose"]), rec["hull_gpac"])
