"""Hypothesis profiles: ``dev`` draws new examples each run; ``check`` (tools/check.sh) is
derandomized, so a run gives the same examples every time. Select with HYPOTHESIS_PROFILE."""

import os

from hypothesis import HealthCheck, settings

settings.register_profile("dev", deadline=None)
settings.register_profile(
    "check", deadline=None, derandomize=True, suppress_health_check=[HealthCheck.too_slow]
)
settings.load_profile(os.environ.get("HYPOTHESIS_PROFILE", "dev"))
