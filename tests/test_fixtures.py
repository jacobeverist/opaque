"""Sanity checks on the reference fixtures recorded from the legacy code.

The fixtures are written by tools/record_fixtures.py. Later phases compare the new darkmapper
implementations against them with loose tolerances; these tests check that the fixtures hold the
expected data and the invariants the new code will also rely on.
"""

from pathlib import Path

import numpy as np
import pytest
import shapely

FIXTURES = Path(__file__).parent / "fixtures"


def load(name: str) -> dict[str, np.ndarray]:
    with np.load(FIXTURES / f"{name}.npz") as data:
        return {k: data[k] for k in data.files}


@pytest.fixture(scope="module")
def nodes() -> dict[str, np.ndarray]:
    return load("nodes")


def test_posture_sequence() -> None:
    p = load("posture_sequence")
    n_joints = int(p["num_segs"]) - 1
    assert p["joints"].shape[1] == n_joints
    assert p["commands"].shape == p["joints"].shape
    assert p["gnd_poses"].shape[1:] == (n_joints + 1, 3)
    assert np.all(np.isfinite(p["gnd_poses"]))
    # consecutive joints are one segment length apart
    spacing = np.linalg.norm(np.diff(p["gnd_poses"][:, :, :2], axis=1), axis=2)
    assert np.allclose(spacing, float(p["seg_length"]), rtol=0.15)


def test_nodes(nodes: dict[str, np.ndarray]) -> None:
    ids = nodes["node_ids"]
    assert len(ids) == 4
    for nid in ids:
        k = f"n{nid}_"
        posture = nodes[k + "local_posture"]
        assert posture.shape == (39, 3)
        seg = np.linalg.norm(np.diff(posture[:, :2], axis=0), axis=1)
        assert np.allclose(seg, 0.15, atol=0.01)

        hull = nodes[k + "hull_gpac"]
        assert np.allclose(hull[0], hull[-1])
        poly = shapely.Polygon(hull)
        assert poly.is_valid and 1.0 < poly.area < 3.0

        medial = nodes[k + "medial_gpac"]
        assert len(medial) > 50
        inside = shapely.contains_xy(poly.buffer(0.05), medial[:, 0], medial[:, 1])
        assert inside.mean() > 0.95

        for m in ("occ_map", "sweep_map", "obstacle_map"):
            assert nodes[k + m].shape == (401, 401)
        assert set(np.unique(nodes[k + "occ_map"])) <= {127, 255}
        assert set(np.unique(nodes[k + "obstacle_map"])) <= {0, 255}


def test_icp() -> None:
    icp = load("icp")
    count = int(icp["count"])
    assert count >= 1
    for i in range(count):
        result = icp[f"c{i}_result"]
        assert result.shape == (3,) and np.all(np.isfinite(result))
        assert icp[f"c{i}_medial1"].shape[1] == 2 and icp[f"c{i}_medial2"].shape[1] == 2


def test_arm_fixtures() -> None:
    """The arm set: 3 stops (6 nodes) on short_junction.txt, recorded with --robot arm."""
    arm = FIXTURES / "arm"
    with np.load(arm / "posture_sequence.npz") as p:
        assert p["joints"].shape[1] == int(p["num_joints"]) == p["commands"].shape[1]
        assert p["gnd_poses"].shape[1:] == (int(p["num_joints"]), 3)
    with np.load(arm / "nodes.npz") as n:
        assert len(n["node_ids"]) == 6
        for nid in n["node_ids"]:
            assert n[f"n{nid}_occ_map"].shape == (121, 121)  # the arm's smaller map_size
            assert set(np.unique(n[f"n{nid}_occ_map"])) <= {127, 255}
    with np.load(arm / "map_state.npz") as s:
        for hid in s["hyp_ids"]:
            assert s[f"h{hid}_node_poses"].shape == (6, 3)


def test_map_state() -> None:
    state = load("map_state")
    for hid in state["hyp_ids"]:
        h = f"h{hid}_"
        assert state[h + "node_poses"].shape == (4, 3)
        assert int(state[h + "num_particles"]) > 0
        for pid in state[h + "path_ids"]:
            pts = state[f"{h}p{pid}_points"]
            length = np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1))
            assert length > 3.0
