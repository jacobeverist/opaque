"""The evidence store (``darkmapper.evidence``)."""

from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

from darkmapper.evidence import Evidence, Truth


def sweep(shift: float, joints: int) -> Evidence:
    ev = Evidence()
    ev.add_sweep(
        SimpleNamespace(face=True, travel_dir=True, est_pose=[shift, 0, 0], odom_pose=None)
    )
    quad = [[0, 0], [1, 0], [1, 1], [0, 1]]
    piece = SimpleNamespace(part="base", item=-1, quad=quad)
    s = ev.add_sample([piece, piece], time=shift, root_node=[shift, 0, 0], angles=np.ones(joints))
    assert s == 0
    k = ev.add(
        "ends",
        sweep=0,
        time=1.0 + shift,
        outcome="contact",
        detected=True,
        link=2,
        angles=np.zeros(joints),
    )
    ev.add_points("m2", [[shift, 0.0], [shift, 1.0]], k)
    ev.add_points("m1_wall", [[shift, 2.0]], k)
    ev.add_points("m0", [[shift, 3.0]])
    return ev


def test_tables_join_with_their_references(tmp_path: Any) -> None:
    node = Evidence()
    node.extend(sweep(0.0, 4))
    node.extend(sweep(5.0, 2))  # a robot with fewer joints: padded
    assert node.rows("ends") == 2 and node.rows("footprints") == 4
    assert sorted(node.methods()) == ["m0", "m1_wall", "m2"]
    assert node.points("m2").tolist() == [[0, 0], [0, 1], [5, 0], [5, 1]]
    assert node.end_index("m2").tolist() == [0, 0, 1, 1]
    assert node.end_index("m0").tolist() == [-1, -1]
    assert node.points("m2p").shape == (0, 2)
    assert node.table("footprints")["sample"].tolist() == [0, 0, 1, 1]
    assert node.table("ends")["sweep"].tolist() == [0, 1]
    angles = node.table("samples")["angles"]
    assert angles.shape == (2, 4) and np.isnan(angles[1, 2:]).all()
    ends = node.table("ends")
    assert ends["link"].tolist() == [2, 2] and np.isnan(ends["force_end"]).all()
    assert np.isnan(node.table("sweeps")["pose_odom"]).all()

    node.save(tmp_path / "e.npz")
    back = Evidence.load(tmp_path / "e.npz")
    assert back.tables() == node.tables()
    for t in node.tables():
        for c, v in node.table(t).items():
            np.testing.assert_array_equal(back.table(t)[c], v)


def test_unknown_names_are_refused() -> None:
    with pytest.raises(ValueError, match="table"):
        Evidence().add_points("m9", [[0.0, 0.0]])
    with pytest.raises(ValueError, match="columns"):
        Evidence().add("ends", speed=1.0)
    with pytest.raises(ValueError, match="rows"):
        Evidence().add_rows("ends", 2, time=[1.0])


def test_truth_has_its_own_tables() -> None:
    """The truth store takes the simulator's columns and not the sensors' (and the reverse)."""
    gt = Truth()
    gt.add("ends", root_world=[0.0, 0.0, 0.0], touching=[True, False])
    with pytest.raises(ValueError, match="table"):
        gt.add("contact/m2", xy_node=[0.0, 0.0])
    with pytest.raises(ValueError, match="columns"):
        Evidence().add("ends", touching=[True])


def test_a_store_refuses_the_other_kind_of_file(tmp_path: Any) -> None:
    ev, gt = sweep(0.0, 3), Truth()
    gt.add("sweeps", root_world=[1.0, 2.0, 0.0])
    ev.save(tmp_path / "e.npz")
    gt.save(tmp_path / "t.npz")
    with pytest.raises(ValueError, match="holds evidence, not truth"):
        Truth.load(tmp_path / "e.npz")
    with pytest.raises(ValueError, match="holds truth, not evidence"):
        Evidence.load(tmp_path / "t.npz")
    assert Truth.load(tmp_path / "t.npz").table("sweeps")["root_world"].tolist() == [[1, 2, 0]]


def test_methods_name_their_source() -> None:
    ev = Evidence()
    ev.add_points("ideal", [[0.0, 0.0]])
    ev.add_points("m2", [[1.0, 0.0]])
    assert ev.methods(source="sensor") == ["m2"]
    assert ev.methods(source="simulator") == ["ideal"]
