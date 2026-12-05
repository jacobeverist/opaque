"""LocalMaps replayed on recorded map events against the legacy node maps."""

from typing import Any

import numpy as np

from darkmapper.perception.local_maps import Grid, LocalMaps


def replay(rec: dict[str, Any]) -> LocalMaps:
    p = rec["params"]
    grid = Grid(p["pixel_size"], p["map_size"])
    maps = LocalMaps(grid, p["seg_length"], p["seg_width"], p["face_dir"])
    for kind, data in rec["events"]:
        if kind == "occ":
            maps.update(data["servos"], data["root_node"], data["root_pose"])
        elif kind == "contact":
            maps.contact(data["servos"], data["root_node"], data["is_front"])
        elif kind == "synch":
            maps.synch()
        elif kind == "plot":
            maps.plot_obstacles()
    maps.build()
    return maps


def test_maps_match_legacy(perception: dict[int, dict[str, Any]]) -> None:
    for rec in perception.values():
        maps = replay(rec)
        np.testing.assert_array_equal(maps.occ, rec["occ_map"])
        np.testing.assert_array_equal(maps.sweep, rec["sweep_map"])
        np.testing.assert_array_equal(maps.boundary, rec["boundary_map"])
        np.testing.assert_array_equal(maps.obstacle, rec["obstacle_map"])
