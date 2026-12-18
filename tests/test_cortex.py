"""The DCC cortex (``darkmapper.cortex``): its models, and a run with it learns without
changing the map. Skipped when the dcc package does not import."""

import json
from pathlib import Path

import numpy as np
import pytest

from darkmapper import cli, config, cortex

try:
    cortex.load_dcc()
except RuntimeError:
    pytest.skip("dcc package not found (DCC_PYTHON)", allow_module_level=True)


def test_forward_model_scores_each_sample_against_persistence() -> None:
    rng = np.random.default_rng(0)
    t = np.linspace(0, 1, 200)[:, None]
    targets = np.hstack([np.sin(4 * t + k) for k in range(3)])
    angles = targets - 0.05 * rng.standard_normal(targets.shape)
    efforts = rng.standard_normal(targets.shape)
    model = cortex.ForwardModel(3, angles, targets, efforts, seed=0)
    surprise, base = model.sweep(angles, targets, efforts)
    assert surprise.shape == base.shape == (200,)
    assert np.isnan(surprise[0]) and np.isfinite(surprise[1:]).all()
    assert (surprise[1:] >= 0).all() and (surprise[1:] <= 1).all()


def test_view_model_matches_a_repeated_view() -> None:
    ang = np.linspace(-np.pi, np.pi, 36, endpoint=False)
    views = [0.3 + 0.5 * np.abs(np.sin(k * ang)) for k in (1, 2, 3, 4)]
    model = cortex.ViewModel(view_range=1.2, seed=0)
    for k, v in enumerate(views):
        model.stop(v, [0.3 * k, 0.0, 0.0])
    row = model.stop(views[1], [0.3, 0.0, 0.0])
    assert row["best_match"] == 1 and row["best_overlap"] == 1.0


@pytest.mark.slow
def test_a_run_with_the_cortex_maps_as_without(tmp_path: Path, monkeypatch, capsys) -> None:
    """Arm robot, 3 stops on the T-junction: cortex.npz has one row per stop and every
    sample of the swept arms, and the map states equal those of a run without it."""
    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    monkeypatch.chdir(tmp_path)
    junction = Path(config.__file__).parent / "data" / "short_junction.txt"
    cfg = tmp_path / "cortex.toml"
    cfg.write_text("[cortex]\nenabled = true\n")
    base = ["run", "--map", str(junction), "--max-poses", "5"]
    on_args = [
        "--out",
        str(tmp_path / "on"),
        "--config",
        str(cfg),
        "--rerun",
        str(tmp_path / "on.rrd"),
    ]
    cli.run_main([*base, *on_args])
    cli.run_main([*base, "--out", str(tmp_path / "off")])
    capsys.readouterr()

    with np.load(tmp_path / "on" / "cortex.npz") as f:
        stops, samples = f["stops/surprise"], f["samples/surprise"]
        assert len(stops) == len(list((tmp_path / "on").glob("node*.json"))) // 2
        assert np.isfinite(stops).all()
        assert len(samples) > 100 and np.isfinite(samples[1:]).any()
        # the SDRs: a row per stop and per sample, the learner's active columns the view code
        w = {k: int(f[f"sdr/width/{k}"]) for k in ("stops/view", "stops/learner", "samples/state")}
        view = np.unpackbits(f["sdr/stops/view"], axis=1, count=w["stops/view"]).astype(bool)
        cells = np.unpackbits(f["sdr/stops/learner"], axis=1, count=w["stops/learner"])
        assert len(view) == len(stops) and len(f["sdr/samples/state"]) == len(samples)
        assert (cells.reshape(len(view), view.shape[1], -1).any(axis=2) == view).all()
    assert not (tmp_path / "off" / "cortex.npz").exists()
    on = sorted((tmp_path / "on").glob("mapStateSave_*.json"))
    assert on and [state(p) for p in on] == [state(tmp_path / "off" / p.name) for p in on]


def state(path: Path) -> dict:
    """A saved map state without its path ends' IDs, which count on across the runs of one
    process (the second run's ends are numbered from where the first stopped)."""
    d = json.loads(path.read_text())
    d["pathTermsVisited"] = sorted(d["pathTermsVisited"].values())
    return d


def test_place_context_predicts_a_revisit_and_proposes_it_for_loop_closure() -> None:
    ang = np.linspace(-np.pi, np.pi, 36, endpoint=False)
    views = [0.3 + 0.5 * np.abs(np.sin(k * ang)) for k in (1, 2, 3, 4)]
    poses = [[0.6 * k, 0.0, 0.0] for k in range(4)]
    model = cortex.ViewModel(view_range=1.2, seed=0, context="place")
    first = [model.stop(v, p)["surprise"] for v, p in zip(views, poses, strict=True)]
    row = model.stop(views[1], poses[1]) | model.loop_closure(0.5)
    assert row["surprise"] < min(first[1:])  # the place is known, its view predicted
    assert row["loop_match"] == 1 and row["loop_score"] == 1.0
