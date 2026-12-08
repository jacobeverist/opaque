"""`darkmapper run` on the junction map for 4 nodes (in-process, about 15 s), and the config."""

from pathlib import Path

import pytest

from darkmapper import cli, config


def test_config_toml_round_trip(tmp_path: Path) -> None:
    cfg = config.RunConfig(max_poses=7, bend=True, map_file='a "b".txt')
    cfg.robot.pos = [1.0, 2.0, 3.0]
    p = tmp_path / "c.toml"
    p.write_text(config.to_toml(cfg))
    assert config.load(p) == cfg


def test_default_walls_are_closed() -> None:
    walls = config.load_walls()
    assert len(walls) > 1
    assert (walls[-1][0] == walls[0][0]).all() and (walls[-1][1] == walls[0][-1]).all()


@pytest.mark.slow
def test_run_builds_a_map(tmp_path: Path, monkeypatch, capsys) -> None:
    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    monkeypatch.chdir(tmp_path)  # restored after the test; main changes into the run directory
    out = tmp_path / "run"
    argv = [
        "run",
        "--robot",
        "snake",
        "--max-poses",
        "3",
        "--out",
        str(out),
        "--rerun",
        str(tmp_path / "run.rrd"),
    ]
    navigator = cli.run_main(argv)
    assert "finished: max_poses reached" in capsys.readouterr().out
    # max_poses 3 stops once the map has 4 nodes
    assert sorted(p.name for p in out.glob("node*.json")) == [f"node{i:04d}.json" for i in range(4)]
    assert (out / "stateSave_0003.json").exists()
    # debug plots and mapper snapshots only with --plots
    assert not list(out.glob("ICP_plot*.png")) and not list(out.glob("map_*.obj"))
    assert config.load(out / "config.toml") == config.RunConfig(max_poses=3, robot_type="snake")
    assert (tmp_path / "run.rrd").stat().st_size > 10_000
    # a hypothesis is copied when the map branches, which this run does not reach
    hyp = next(iter(navigator.mapGraph.mapAlgorithm.mapHyps.values()))
    child = hyp.copy(1)
    assert child.paths.keys() == hyp.paths.keys()
    assert child.shootIDs == hyp.shootIDs
    particles = child.poseParticles["snapshots2"][0]
    assert particles and all(p.mapStateID == 1 for p in particles)
    assert all(p.mapStateID == hyp.hypothesisID for p in hyp.poseParticles["snapshots2"][0])


@pytest.mark.slow
def test_arm_run_maps_the_side_branch(tmp_path: Path, monkeypatch, capsys) -> None:
    """The two-arm robot on the T-junction map for 10 poses (about 35 s) maps the side branch
    as a second path. Later stops move the branch node and merge the paths again (mapper path
    handling), so the check reads the saved state of every stop."""
    import json

    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    monkeypatch.chdir(tmp_path)
    junction = Path(config.__file__).parent / "data" / "short_junction.txt"
    out = tmp_path / "run"
    argv = ["run", "--map", str(junction), "--max-poses", "10", "--out", str(out)]
    argv += ["--rerun", str(tmp_path / "run.rrd")]
    cli.run_main(argv)
    assert "finished: max_poses reached" in capsys.readouterr().out
    assert len(list(out.glob("node*.json"))) == 12
    # some stop has a second path reaching up the side branch (x 2.4 to 2.8, y 0.2 to 1.6)
    states = [json.loads(f.read_text()) for f in sorted(out.glob("mapStateSave_*.json"))]
    assert any(
        len(st["paths"]) >= 2 and max(p[1] for path in st["paths"].values() for p in path) > 0.6
        for st in states
    )
    assert (tmp_path / "run.rrd").stat().st_size > 10_000
