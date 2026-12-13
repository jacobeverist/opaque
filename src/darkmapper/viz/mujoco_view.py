"""Show the physics state of a ``MuJoCoSnake`` while it runs.

``LiveViewer`` opens the interactive MuJoCo viewer (on macOS the script must run under
``mjpython``). ``VideoRecorder`` renders offscreen and writes a video, for headless runs. Both
follow one segment with the camera and colour segments by joint error (|command - angle|), as the
legacy Ogre view did.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path
from typing import Any

import imageio.v2 as imageio
import mujoco as _mujoco
import numpy as np

from darkmapper.sim.mujoco_snake import MuJoCoSnake
from darkmapper.sim.robot import FRAME_DT

mujoco: Any = _mujoco  # the mujoco bindings ship no type information for pyright

SEGMENT_RGBA = np.array([0.8, 0.5, 0.2, 1.0])
ERROR_RGBA = np.array([0.85, 0.1, 0.1, 1.0])
ERROR_FULL = 0.3  # rad; AdaptiveStep treats a joint error above this as wall contact


def _segment_geoms(snake: MuJoCoSnake) -> np.ndarray:
    return snake.model.body_geomadr[snake._bodies]


def color_by_error(snake: MuJoCoSnake, errors: np.ndarray | None = None) -> None:
    # Blend each segment from orange to red by the larger error of its two joints.
    if errors is None:
        errors = np.abs(snake.joint_targets() - snake.joint_angles())
    e = np.asarray(errors, dtype=float)
    seg = np.zeros(snake.params.num_segs)
    seg[:-1] = e
    seg[1:] = np.maximum(seg[1:], e)
    w = np.clip(seg / ERROR_FULL, 0.0, 1.0)[:, None]
    snake.model.geom_rgba[_segment_geoms(snake)] = (1 - w) * SEGMENT_RGBA + w * ERROR_RGBA


def _track(cam: Any, snake: MuJoCoSnake, segment: int, distance: float) -> None:
    cam.type = mujoco.mjtCamera.mjCAMERA_TRACKING
    cam.trackbodyid = int(snake._bodies[segment])
    cam.distance = distance
    cam.elevation = -90.0  # top-down: the robot moves in the plane
    cam.azimuth = 90.0


class LiveViewer:
    """Interactive viewer that follows ``segment``; ``update`` once per control frame.

    Syncing is skipped when it would exceed ``max_fps`` so the viewer does not slow the run;
    ``realtime`` sleeps instead so the motion plays at simulated speed.
    """

    def __init__(
        self,
        snake: MuJoCoSnake,
        segment: int = 9,
        distance: float = 4.0,
        max_fps: float = 60.0,
        realtime: bool = False,
    ) -> None:
        import mujoco.viewer  # noqa: F401  (imports the viewer submodule)

        self.snake = snake
        try:
            self.handle = mujoco.viewer.launch_passive(
                snake.model, snake.data, show_left_ui=False, show_right_ui=False
            )
        except RuntimeError as exc:
            if sys.platform == "darwin":
                raise RuntimeError(
                    "the MuJoCo viewer needs the script to run under mjpython on macOS, "
                    "for example: .venv/bin/mjpython -m darkmapper.cli run --viewer"
                ) from exc
            raise
        with self.handle.lock():
            _track(self.handle.cam, snake, segment, distance)
        self.min_dt = 1.0 / max_fps
        self.realtime = realtime
        self._last = 0.0

    @property
    def running(self) -> bool:
        return self.handle.is_running()

    def update(self, errors: np.ndarray | None = None) -> None:
        if not self.running:
            return
        now = time.perf_counter()
        if self.realtime:
            wait = self._last + getattr(self.snake, "dt", FRAME_DT) - now
            if wait > 0:
                time.sleep(wait)
        elif now - self._last < self.min_dt:
            return
        with self.handle.lock():
            color_by_error(self.snake, errors)
        self.handle.sync()
        self._last = time.perf_counter()

    def close(self) -> None:
        self.handle.close()


class VideoRecorder:
    """Offscreen renderer writing every ``every``-th frame to ``path`` (mp4 or gif).

    The video plays at simulated speed: fps = 1 / (control period * every).
    """

    def __init__(
        self,
        snake: MuJoCoSnake,
        path: str | Path,
        every: int = 4,
        segment: int = 9,
        distance: float = 4.0,
        size: tuple[int, int] = (720, 1280),
    ) -> None:
        self.snake = snake
        self.every = every
        self.renderer = mujoco.Renderer(snake.model, height=size[0], width=size[1])
        self.cam = mujoco.MjvCamera()
        _track(self.cam, snake, segment, distance)
        fps = 1.0 / (getattr(snake, "dt", FRAME_DT) * every)
        self.path = Path(path)
        if self.path.suffix.lower() == ".gif":
            self.writer = imageio.get_writer(self.path, mode="I", duration=1000 / fps)
        else:
            self.writer = imageio.get_writer(self.path, fps=fps, macro_block_size=8)
        self.count = 0
        self.frames = 0

    def update(self, errors: np.ndarray | None = None) -> None:
        self.count += 1
        if (self.count - 1) % self.every:
            return
        color_by_error(self.snake, errors)
        self.renderer.update_scene(self.snake.data, self.cam)
        self.writer.append_data(self.renderer.render())
        self.frames += 1

    def close(self) -> None:
        self.writer.close()
        self.renderer.close()
