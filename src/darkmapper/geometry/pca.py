"""Principal axes of a covariance matrix by NIPALS (replaces ``pca_module.nipals_mat``).

The iteration, start column, stopping rule and deflation are those of pca_module 1.1.02, so
the loadings, including their signs, equal the legacy ones. An exact eigensolver would differ
by up to the iteration tolerance (about 1e-3 in the vectors), which changes the curve poses
computed from them.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

from darkmapper.errors import DegenerateInputError

MAX_ITER = 1000


def principal_axes(cov: ArrayLike, count: int = 2, threshold: float = 1e-6) -> NDArray[np.float64]:
    """Loadings (count, n), largest variance first; ``cov`` is (m, n) and mean centred.

    Raises ``DegenerateInputError`` when ``cov`` is zero or not finite (coincident points). A rank
    below ``count`` (collinear points) leaves the remaining loadings zero."""
    e = np.array(cov, dtype=float)
    rows, cols = e.shape
    count = min(count, rows, cols)
    loadings = np.zeros((count, cols))
    if not np.isfinite(e).all():
        raise DegenerateInputError("covariance is not finite")
    nonzero = [c for c in range(cols) if np.dot(e[:, c], e[:, c]) > 0]
    if not nonzero:
        raise DegenerateInputError("all column vectors are zero vectors")
    t = e[:, nonzero[0]].copy()
    for i in range(count):
        if not e.any():
            break  # rank below ``count`` (collinear points): the remaining loadings stay zero
        ready = False
        p = t
        old = 0.0
        with np.errstate(divide="ignore", invalid="ignore"):
            for _ in range(MAX_ITER):
                p = e.T.dot(t) / np.dot(t, t)
                p = p / np.sqrt(np.dot(p, p))
                t = e.dot(p) / np.dot(p, p)
                new = np.dot(t, t)
                if not np.isfinite(new) or (ready and (new - old) < threshold * new):
                    break
                ready = True
                old = new
        if not (np.isfinite(p).all() and np.isfinite(t).all()):
            if i == 0:
                raise DegenerateInputError("principal axis did not converge")
            break  # remaining variance at rounding level: the remaining loadings stay zero
        e = e - np.outer(t, p)
        loadings[i, :] = p
    return loadings
