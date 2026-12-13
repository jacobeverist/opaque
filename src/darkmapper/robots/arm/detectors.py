"""Event detectors for the arm robot: they turn the sensor stream into events (a contact, a
stalled base), one ``update`` per simulator step. The behaviors decide what to do with an event;
the detectors decide only whether it happened, so they can be measured on their own against
the simulator's contacts (``MuJoCoArm.link_wall_contacts``, ``tools/contact_pr.py``).
"""

from __future__ import annotations

import numpy as np

# Frame counts and per-frame speeds are given at the reference control period REFERENCE_DT
# (60 Hz) and scaled to the arm's control period (``ArmIO.dt``) by ``frames_at``; at 60 Hz the
# scale is exactly 1.
REFERENCE_DT = 1.0 / 60.0

CONTACT_ERROR = 0.3  # rad of joint error that counts as a contact
STALL_SPEED = 0.002  # rad per reference frame; slower joints count as stopped
STALL_FRAMES = 5  # frames stopped with a joint error above CONTACT_ERROR: a contact

BASE_STALL_SPEED = 0.01  # m/s; a slower base counts as stopped
BASE_STALL_FRAMES = 30  # frames stopped (after as many frames of driving): stalled


def frames_at(frames: int, dt: float) -> int:
    """``frames`` reference frames as a count of control periods of ``dt``, at least 1."""
    return frames if dt == REFERENCE_DT else max(1, round(frames * REFERENCE_DT / dt))


class JointContactDetector:
    """A contact is a joint error above ``error`` left once the arm has stopped (no joint moved
    more than ``speed`` in a frame) for ``frames`` frames; while the arm moves toward a new
    target the error is tracking lag. Reports every frame the condition holds. ``speed`` and ``frames``
    are at the reference period; ``dt`` is the control period."""

    def __init__(
        self,
        angles: np.ndarray,
        error: float = CONTACT_ERROR,
        speed: float = STALL_SPEED,
        frames: int = STALL_FRAMES,
        dt: float = REFERENCE_DT,
    ):
        self.error = error
        self.speed = speed if dt == REFERENCE_DT else speed * dt / REFERENCE_DT
        self.frames = frames_at(frames, dt)
        self._prev = np.asarray(angles, dtype=float)
        self._stopped = 0

    def reset(self, grace: int = 0) -> None:
        """A new target: restart the stall count, and do not count the next ``grace`` frames
        in which the joints do not move (the command delay, before the actuators have the new
        target). Without it a target set after a contact, or a delayed command, reads as the
        arm stopped with a large error: a contact before the arm has moved."""
        self._stopped = -grace

    def update(self, angles: np.ndarray, errors: np.ndarray) -> bool:
        angles = np.asarray(angles, dtype=float)
        moving = np.abs(angles - self._prev).max() > self.speed
        self._prev = angles
        self._stopped = 0 if moving or errors.max() <= self.error else self._stopped + 1
        return self._stopped >= self.frames


class BaseStallDetector:
    """The base is stalled once it has been slower than ``speed`` for more than ``frames``
    frames, after more than ``warmup`` frames of driving (it starts from rest). The counts are at the reference period; ``dt`` is the control
    period."""

    def __init__(
        self,
        speed: float = BASE_STALL_SPEED,
        frames: int = BASE_STALL_FRAMES,
        warmup: int = BASE_STALL_FRAMES,
        dt: float = REFERENCE_DT,
    ):
        self.speed = speed
        self.frames = frames_at(frames, dt)
        self.warmup = frames_at(warmup, dt)
        self._seen = 0
        self._slow = 0

    def update(self, speed: float) -> bool:
        self._seen += 1
        self._slow = self._slow + 1 if speed < self.speed else 0
        return self._seen > self.warmup and self._slow > self.frames
