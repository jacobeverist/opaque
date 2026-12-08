"""Hypothesis profiles: ``dev`` draws new examples each run; ``check`` (tools/check.sh) is
derandomized, so a run gives the same examples every time. Select with HYPOTHESIS_PROFILE.

Every test runs in strict mode (``darkmapper.fallbacks``): a recovery raises instead, so a test
fails where a run would have gone on with a cruder value. It is set here, at import, so the
process-pool workers inherit it; a test of a recovery sets ``DARKMAPPER_STRICT=0`` itself and
runs the recovery in this process."""

import os

from hypothesis import HealthCheck, settings

os.environ["DARKMAPPER_STRICT"] = "1"

settings.register_profile("dev", deadline=None)
settings.register_profile(
    "check", deadline=None, derandomize=True, suppress_health_check=[HealthCheck.too_slow]
)
settings.load_profile(os.environ.get("HYPOTHESIS_PROFILE", "dev"))
