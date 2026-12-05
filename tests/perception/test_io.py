"""Node state and maps survive a save/load round trip."""

from pathlib import Path
from typing import Any

import numpy as np

from darkmapper.perception.io import load_node, save_node


def test_round_trip(tmp_path: Path, perception: dict[int, dict[str, Any]]) -> None:
    rec = perception[1]
    state = {
        "localPosture": rec["local_posture"],
        "rootPose": [np.float64(v) for v in rec["root_pose"]],
        "faceDir": rec["params"]["face_dir"],
    }
    maps = {"occ": rec["occ_map"], "obstacle": rec["obstacle_map"]}
    save_node(tmp_path, 7, state, maps)
    loaded, loaded_maps = load_node(tmp_path, 7)
    assert loaded == state
    assert set(loaded_maps) == set(maps)
    for name, image in maps.items():
        np.testing.assert_array_equal(loaded_maps[name], image)
