"""principal_axes against an exact eigensolver."""

import numpy as np

from darkmapper.geometry.pca import principal_axes


def test_principal_axes_match_eigenvectors() -> None:
    rng = np.random.default_rng(0)
    for _ in range(50):
        x = rng.normal(size=20)
        y = 0.7 * x + rng.normal(size=20) * 0.3
        cov = np.cov(x, y)
        loadings = principal_axes(cov)
        _, vecs = np.linalg.eigh(cov)
        # NIPALS stops at a relative eigenvalue change of 1e-6, so vectors agree to about 1e-3
        assert abs(abs(loadings[0] @ vecs[:, 1]) - 1) < 1e-3
        assert abs(loadings[0] @ loadings[1]) < 1e-3
        # sign follows the first column of cov, as nipals_mat
        assert loadings[0] @ cov[:, 0] > 0


def test_principal_axes_of_collinear_points() -> None:
    # rank-1 covariance: the second loading is left zero instead of iterating on NaN
    x = np.linspace(-1.0, 1.0, 39)
    axes = principal_axes(np.cov(x, np.zeros_like(x)))
    assert np.allclose(np.abs(axes[0]), [1.0, 0.0]) and np.allclose(axes[1], 0.0)
