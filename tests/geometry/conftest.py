import gzip
import pickle
from pathlib import Path
from typing import Any

import pytest

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "geometry_parity.pkl.gz"


@pytest.fixture(scope="session")
def parity() -> dict[str, Any]:
    with gzip.open(FIXTURE, "rb") as f:
        return pickle.load(f)
