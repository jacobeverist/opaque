"""Visualization of the simulation: live MuJoCo viewer and offscreen video recording."""

from .mujoco_view import LiveViewer, VideoRecorder, color_by_error

__all__ = ["LiveViewer", "VideoRecorder", "color_by_error"]
