"""Segment colouring and offscreen recording. The interactive viewer needs a display and is not
tested here."""

import math
from pathlib import Path

import imageio.v2 as imageio
import numpy as np
import pytest

from darkmapper.config import DEFAULT_MAP
from darkmapper.sim.mujoco_snake import MuJoCoSnake
from darkmapper.sim.worlds import load_map_file
from darkmapper.viz import VideoRecorder, color_by_error
from darkmapper.viz.mujoco_view import ERROR_RGBA, SEGMENT_RGBA

ROOT = Path(__file__).resolve().parents[2]
WALLS = load_map_file(DEFAULT_MAP)


def test_color_by_error() -> None:
    m = MuJoCoSnake(walls=WALLS)
    errors = np.zeros(39)
    errors[10] = 1.0  # joint 10 joins segments 10 and 11
    color_by_error(m, errors)
    rgba = m.model.geom_rgba[m.model.body_geomadr[m._bodies]]
    assert np.allclose(rgba[[10, 11]], ERROR_RGBA)
    assert np.allclose(rgba[[0, 9, 12, 39]], SEGMENT_RGBA)


def test_video_recorder(tmp_path: Path) -> None:
    m = MuJoCoSnake(walls=WALLS)
    try:
        rec = VideoRecorder(m, tmp_path / "run.gif", every=4, size=(120, 160))
    except Exception as exc:  # noqa: BLE001  no OpenGL context; the error type varies by backend
        pytest.skip(f"offscreen rendering unavailable: {exc}")
    m.set_joint_targets(np.radians([30.0 * math.sin(i * 0.4) for i in range(39)]))
    for _ in range(20):
        m.step()
        rec.update()
    rec.close()
    frames = imageio.mimread(tmp_path / "run.gif")
    assert rec.frames == 5 and len(frames) == 5
    assert frames[0].shape[:2] == (120, 160)
    assert frames[0].std() > 0  # not a blank image
