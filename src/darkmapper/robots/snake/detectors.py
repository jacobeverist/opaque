"""Event detectors for the snake: whether the way ahead is closed (from the probe errors of the
sweeps facing the travel direction) and whether a path step left the path (from the tips)."""

from __future__ import annotations

import enum
from collections.abc import Sequence

import numpy as np

from darkmapper.mapping.spline_fit import SplineFit

BLOCKED_ERROR = 1.1  # mean probe error of the travel face that counts as a wall ahead
DIVERGE_DIST = 1.0  # tip distance from the path (m) that counts as leaving it


class Ahead(enum.Enum):
    CLEAR = "clear"
    FIRST_HIT = "first_hit"  # a wall ahead once: the caller inverts the gait to get past it
    BLOCKED = "blocked"  # a wall ahead twice in a row


class WallAheadDetector:
    """One ``update`` per sweep facing the travel direction, with its probe errors. A sweep
    whose mean probe error reaches ``error`` is a hit; the second hit in a row is ``BLOCKED``
    and starts the count again."""

    def __init__(self, error: float = BLOCKED_ERROR):
        self.error = error
        self.hits = 0

    def update(self, probe_error: Sequence[float]) -> Ahead:
        if np.mean(probe_error) < self.error:
            self.hits = 0
            return Ahead.CLEAR
        if self.hits >= 1:
            self.hits = 0
            return Ahead.BLOCKED
        self.hits += 1
        return Ahead.FIRST_HIT


def path_divergence(path: list, tips: Sequence[Sequence[float]]) -> float:
    """The largest distance (m) of a tip from ``path``."""
    curve = SplineFit(path)
    return max(curve.findClosestPoint(p)[0] for p in tips)


def diverged(path: list, tips: Sequence[Sequence[float]], dist: float = DIVERGE_DIST) -> bool:
    """A tip is more than ``dist`` from ``path``."""
    return path_divergence(path, tips) > dist
