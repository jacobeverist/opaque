"""Algorithm failures: a pool job that finds no answer is dropped from its batch, and a stop's
pose step that finds no answer keeps the poses from before it (``darkmapper.fallbacks``)."""

import json
from pathlib import Path

import pytest

from darkmapper import cli, fallbacks
from darkmapper.errors import DegenerateInputError, NoSolutionError
from darkmapper.estimation import particle_filter
from darkmapper.mapping import bayes_mapper, branches, pool

DEAD_END = Path(cli.__file__).parent / "data" / "short_dead_end.txt"


@pytest.fixture
def lenient(monkeypatch):
    monkeypatch.setenv(fallbacks.ENV, "0")
    fallbacks.clear()
    yield
    fallbacks.clear()


def _no_answer(n: int) -> int:
    if n == 2:
        raise NoSolutionError("no fit")
    return n


def test_a_job_without_an_answer_is_marked_and_recorded(lenient) -> None:
    results = [pool.run_job(_no_answer, "splice_fit", n) for n in range(4)]
    assert results[:2] == [0, 1] and results[3] == 3
    assert results[2] == pool.JobFailed("NoSolutionError", "no fit")
    assert fallbacks.counts() == {"splice_fit": 1}


def test_a_job_failure_raises_in_strict_mode_or_without_a_kind(monkeypatch) -> None:
    monkeypatch.setenv(fallbacks.ENV, "0")
    with pytest.raises(NoSolutionError):
        pool.run_job(_no_answer, None, 2)
    monkeypatch.setenv(fallbacks.ENV, "1")
    with pytest.raises(NoSolutionError):
        pool.run_job(_no_answer, "splice_fit", 2)


def test_a_bug_in_a_job_is_not_caught(lenient) -> None:
    def bug(n):
        raise TypeError("bug")

    with pytest.raises(TypeError):
        pool.run_job(bug, "splice_fit", 0)


class FakeHyp:
    def __init__(self):
        self.poseParticles = {"snapshots2": [["p0", "p1"]], "updateCount": 3}
        self.nodePoses = {4: [0.0, 0.0, 0.0], 5: [0.0, 0.0, 0.0]}
        self.nodeRawPoses = {4: [0.0, 0.0, 0.0], 5: [0.0, 0.0, 0.0]}
        self.pathClasses = {0: {"nodeSet": [4, 5]}}
        self.currMaxIndex = 0
        self.isNoLocalize = False
        self.regenerated = 0

    def generatePaths(self):
        self.regenerated += 1


def _move_then_fail(hyp, err):
    hyp.nodePoses[4] = [1.0, 0.0, 0.0]
    hyp.poseParticles["snapshots2"][0] = ["moved"]
    hyp.currMaxIndex = 1
    raise err


def test_a_pose_step_without_an_answer_keeps_the_earlier_poses(lenient) -> None:
    hyp = FakeHyp()
    bayes_mapper.pose_step(hyp, [4, 5], "localization", _move_then_fail, NoSolutionError("none"))
    assert hyp.nodePoses[4] == [0.0, 0.0, 0.0] and hyp.currMaxIndex == 0
    assert hyp.poseParticles["snapshots2"][0] == ["p0", "p1"] and hyp.regenerated == 1
    assert fallbacks.records()[0]["kind"] == "stop_pose_kept"
    assert fallbacks.records()[0]["node"] == 4


def test_a_pose_step_raises_on_a_bug_or_in_strict_mode(monkeypatch) -> None:
    monkeypatch.setenv(fallbacks.ENV, "0")
    with pytest.raises(TypeError):
        bayes_mapper.pose_step(FakeHyp(), [4, 5], "displacement", _move_then_fail, TypeError())
    monkeypatch.setenv(fallbacks.ENV, "1")
    with pytest.raises(DegenerateInputError):
        err = DegenerateInputError("two points")
        bayes_mapper.pose_step(FakeHyp(), [4, 5], "displacement", _move_then_fail, err)


def _serial(fn, jobs, failed_kind=None):
    """``map_jobs`` in this process, so a monkeypatched job function is the one that runs."""
    return [pool.run_job(fn, failed_kind, job) for job in jobs]


def _run(tmp_path: Path, monkeypatch) -> dict:
    """A 3-stop ideal-robot run in this process with 4 particles; the fallback counts."""
    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    monkeypatch.chdir(tmp_path)  # restored after the test; run_main changes into the run dir
    monkeypatch.setattr(particle_filter, "map_jobs", _serial)
    monkeypatch.setattr(branches, "map_jobs", _serial)
    out = tmp_path / "run"
    argv = ["run", "--robot", "ideal", "--map", str(DEAD_END), "--max-poses", "5"]
    cli.run_main([*argv, "--num-particles", "4", "--out", str(out)])
    assert json.loads((out / "run_status.json").read_text())["status"] == "finished"
    return json.loads((out / "fallbacks.json").read_text())["counts"]


@pytest.mark.slow
def test_a_particle_without_a_displacement_keeps_its_guess(tmp_path, monkeypatch, lenient):
    displace = particle_filter.displaceParticle

    def fails_for_particle_1(**job):
        if job["particleIndex"] == 1:
            raise NoSolutionError("no medial overlap")
        return displace(**job)

    monkeypatch.setattr(particle_filter, "displaceParticle", fails_for_particle_1)
    counts = _run(tmp_path, monkeypatch)
    assert counts["particle_displacement"] == 2  # particle 1 at each stop after the first
    assert "stop_pose_kept" not in counts


@pytest.mark.slow
def test_a_stop_without_a_localization_keeps_its_displaced_pose(tmp_path, monkeypatch, lenient):
    def no_fit(**job):
        raise NoSolutionError("splice fit diverged")

    monkeypatch.setattr(particle_filter, "multiParticleFitSplice", no_fit)
    counts = _run(tmp_path, monkeypatch)
    assert counts["stop_pose_kept"] == 3  # every stop, the first included
    assert counts["particle_localization"] >= 3
