"""Recoveries are recorded, strict mode raises them, pool workers' records reach the parent, and
a run ends with ``run_status.json`` saying how it ended (``darkmapper.fallbacks``,
``darkmapper.cli``)."""

import json
import logging
from pathlib import Path

import pytest

from darkmapper import cli, fallbacks
from darkmapper.errors import DegenerateInputError
from darkmapper.mapping import pool
from darkmapper.mapping.map_user import MapUser

DEAD_END = Path(cli.__file__).parent / "data" / "short_dead_end.txt"


@pytest.fixture
def lenient(monkeypatch):
    monkeypatch.setenv(fallbacks.ENV, "0")
    fallbacks.clear()
    yield
    fallbacks.clear()


def test_strict_mode_raises_the_error(monkeypatch) -> None:
    monkeypatch.setenv(fallbacks.ENV, "1")
    err = DegenerateInputError("two points")
    with pytest.raises(DegenerateInputError, match="two points"):
        fallbacks.fallback("skeleton", err, 3, "using the posture")


def test_a_fallback_is_logged_and_counted(lenient, caplog, monkeypatch) -> None:
    # an earlier in-process run (darkmapper.output.setup_logging) stops propagation to caplog
    monkeypatch.setattr(logging.getLogger("darkmapper"), "propagate", True)
    with caplog.at_level(logging.WARNING, logger="darkmapper"):
        fallbacks.fallback("skeleton", DegenerateInputError("two points"), 3, "using the posture")
        fallbacks.fallback("skeleton", DegenerateInputError("one point"), 5)
        fallbacks.event("particles_all_zero", 4)
    assert fallbacks.counts() == {"skeleton": 2, "particles_all_zero": 1}
    assert fallbacks.records()[0] == {
        "kind": "skeleton",
        "node": 3,
        "detail": "using the posture",
        "error": "DegenerateInputError",
        "message": "two points",
    }
    assert "node 3: skeleton (DegenerateInputError: two points), using the posture" in caplog.text


def test_an_event_does_not_raise_in_strict_mode(monkeypatch) -> None:
    monkeypatch.setenv(fallbacks.ENV, "1")
    fallbacks.clear()
    fallbacks.event("particles_all_zero", 4)
    assert fallbacks.drain()[0]["kind"] == "particles_all_zero"
    assert fallbacks.records() == []


def _job(n: int) -> int:
    """A pool job that records one event per odd job."""
    if n % 2:
        fallbacks.event("odd", n)
    return n * n


def test_pool_workers_records_reach_the_parent(lenient) -> None:
    assert pool.map_jobs(_job, range(8)) == [n * n for n in range(8)]
    assert sorted(r["node"] for r in fallbacks.records()) == [1, 3, 5, 7]


def _run(tmp_path: Path, monkeypatch) -> Path:
    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    monkeypatch.chdir(tmp_path)  # restored after the test; run_main changes into the run dir
    out = tmp_path / "run"
    argv = ["run", "--robot", "ideal", "--map", str(DEAD_END), "--max-poses", "1"]
    cli.run_main([*argv, "--out", str(out)])
    return out


def _status(out: Path) -> dict:
    return json.loads((out / "run_status.json").read_text())


@pytest.mark.slow
def test_a_finished_run_says_so(tmp_path: Path, monkeypatch) -> None:
    out = _run(tmp_path, monkeypatch)
    status = _status(out)
    assert status["status"] == "finished" and status["nodes"] == 2
    assert "counts" in json.loads((out / "fallbacks.json").read_text())


@pytest.mark.slow
def test_a_bug_is_recorded_and_raised(tmp_path: Path, monkeypatch) -> None:
    def broken(self):
        raise TypeError("list indices must be integers")

    monkeypatch.setattr(MapUser, "saveState", broken)
    with pytest.raises(TypeError):
        _run(tmp_path, monkeypatch)
    status = _status(tmp_path / "run")
    assert status["status"] == "error" and status["error"] == "TypeError"
    assert status["traceback"]


@pytest.mark.slow
def test_an_os_error_ends_the_run_with_exit_code_3(tmp_path: Path, monkeypatch) -> None:
    def full(self):
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(MapUser, "saveState", full)
    with pytest.raises(SystemExit) as exit_info:
        _run(tmp_path, monkeypatch)
    assert exit_info.value.code == cli.OS_ERROR_EXIT
    status = _status(tmp_path / "run")
    assert status["status"] == "os_error" and "No space left" in status["message"]
