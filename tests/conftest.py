"""Hypothesis profiles: ``dev`` draws new examples each run; ``check`` (tools/check.sh) is
derandomized, so a run gives the same examples every time. Select with HYPOTHESIS_PROFILE.

Every test runs in strict mode (``darkmapper.fallbacks``): a recovery raises instead, so a test
fails where a run would have gone on with a cruder value. It is set here, at import, so the
process-pool workers inherit it; a test of a recovery sets ``DARKMAPPER_STRICT=0`` itself and
runs the recovery in this process.

The ``close`` fixture compares results with recorded or reference values: structure, bools,
ints and strings exactly, floats to a relative tolerance. Bitwise float equality holds only on
the platform that recorded the values: on Windows, numpy and libm round some results in the
last bit differently from macOS, and a batched numpy expression from its scalar form."""

import math
import os
from collections.abc import Callable, Mapping
from typing import Any, cast

import numpy as np
import pytest
from hypothesis import HealthCheck, settings

os.environ["DARKMAPPER_STRICT"] = "1"

settings.register_profile("dev", deadline=None)
settings.register_profile(
    "check", deadline=None, derandomize=True, suppress_health_check=[HealthCheck.too_slow]
)
settings.load_profile(os.environ.get("HYPOTHESIS_PROFILE", "dev"))

REL_TOL = 1e-9
ABS_TOL = 1e-12


def is_close(a: Any, b: Any, rel: float, abs_: float, path: str = "") -> str | None:
    """Where ``a`` and ``b`` differ beyond float rounding, or None if they match."""
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        a, b = np.asarray(a), np.asarray(b)
        if a.shape != b.shape:
            return f"{path}: shape {a.shape} != {b.shape}"
        if a.dtype.kind in "fc" or b.dtype.kind in "fc":
            ok = np.isclose(a, b, rtol=rel, atol=abs_, equal_nan=True)
            if not ok.all():
                i = tuple(np.argwhere(~ok)[0])
                return f"{path}{list(i)}: {a[i]!r} != {b[i]!r}"
            return None
        return None if np.array_equal(a, b) else f"{path}: {a!r} != {b!r}"
    if isinstance(a, Mapping) and isinstance(b, Mapping):
        if a.keys() != b.keys():
            return f"{path}: keys {sorted(map(str, a))} != {sorted(map(str, b))}"
        for k in a:
            if (d := is_close(a[k], b[k], rel, abs_, f"{path}[{k!r}]")) is not None:
                return d
        return None
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            return f"{path}: length {len(a)} != {len(b)}"
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            if (d := is_close(x, y, rel, abs_, f"{path}[{i}]")) is not None:
                return d
        return None
    if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)):
        return None if a == b else f"{path}: {a!r} != {b!r}"
    if isinstance(a, (float, np.floating)) or isinstance(b, (float, np.floating)):
        try:
            fa, fb = float(cast(Any, a)), float(cast(Any, b))
        except (TypeError, ValueError):
            return f"{path}: {a!r} != {b!r}"
        if math.isnan(fa) and math.isnan(fb):
            return None
        ok = math.isclose(fa, fb, rel_tol=rel, abs_tol=abs_)
        return None if ok else f"{path}: {a!r} != {b!r}"
    return None if a == b else f"{path}: {a!r} != {b!r}"


@pytest.fixture
def close() -> Callable[..., bool]:
    """``assert close(a, b)``: equal up to float rounding (``rel``, ``abs_`` to widen it for
    an ill-conditioned value); the message names the first difference."""

    def check(a: Any, b: Any, rel: float = REL_TOL, abs_: float = ABS_TOL) -> bool:
        diff = is_close(a, b, rel, abs_)
        assert diff is None, f"differs at {diff or '(top level)'}"
        return True

    return check
