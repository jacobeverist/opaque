"""Joint-angle stability over a sliding window, all joints at once.

Replaces one C++ ``ValueStability`` per joint (Cython ``stability``): a joint is stable when its
last ``size`` samples are all present and their population variance is below ``thresh``. The C++
ignored its ``sample_size`` argument and always used 20 samples. One compiled call per frame
updates every joint, computing mean and variance in the same order as the C++.
"""

from __future__ import annotations

import numpy as np
from numba import njit
from numpy.typing import ArrayLike, NDArray

SAMPLES = 20
INVALID_VAR = 1e200  # the C++ value until the window is full


@njit(cache=True)
def _add(buf, idx, count, values, thresh, stable, var):  # noqa: ANN001, ANN202
    size, n = buf.shape
    for j in range(n):
        buf[idx[j], j] = values[j]
        idx[j] = (idx[j] + 1) % size
        if count[j] < size:
            count[j] += 1
        c = count[j]
        m = 0.0
        for i in range(c):
            m += buf[i, j]
        m /= c
        v = 0.0
        for i in range(c):
            d = buf[i, j] - m
            v += d * d
        v /= c
        if c < size:
            v = INVALID_VAR
        var[j] = v
        stable[j] = v < thresh


class JointStability:
    __slots__ = ("thresh", "size", "_buf", "_idx", "_count", "_stable", "_var")

    def __init__(self, num_joints: int, thresh: float, size: int = SAMPLES) -> None:
        self.thresh = float(thresh)
        self.size = size
        self._buf = np.zeros((size, num_joints))
        self._idx = np.zeros(num_joints, dtype=np.int64)
        self._count = np.zeros(num_joints, dtype=np.int64)
        self._stable = np.zeros(num_joints, dtype=np.bool_)
        self._var = np.full(num_joints, INVALID_VAR)

    def add(self, values: ArrayLike) -> None:
        """Add one sample per joint."""
        vals = np.asarray(values, dtype=float)
        _add(self._buf, self._idx, self._count, vals, self.thresh, self._stable, self._var)

    def reset(self, joint: int) -> None:
        self._idx[joint] = 0
        self._count[joint] = 0
        self._stable[joint] = False
        self._var[joint] = INVALID_VAR

    def variance(self) -> NDArray[np.float64]:
        """Variance of the window per joint; 1e200 until a joint has ``size`` samples."""
        return self._var.copy()

    def is_stable(self) -> NDArray[np.bool_]:
        return self._stable.copy()
