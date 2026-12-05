"""`darkmapper run` on the junction map for 4 nodes (in-process, about 15 s), and the config."""

from pathlib import Path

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


def test_run_builds_a_map(tmp_path: Path, monkeypatch, capsys) -> None:
    monkeypatch.setenv("DARKMAPPER_SEED", "0")
    monkeypatch.chdir(tmp_path)  # restored after the test; main changes into the run directory
    out = tmp_path / "run"
    argv = ["run", "--max-poses", "3", "--out", str(out), "--rerun", str(tmp_path / "run.rrd")]
    navigator = cli.run_main(argv)
    assert "finished: max_poses reached" in capsys.readouterr().out
    # max_poses 3 stops once the map has 4 nodes
    assert sorted(p.name for p in out.glob("node*.json")) == [f"node{i:04d}.json" for i in range(4)]
    assert (out / "stateSave_0003.json").exists()
    # debug plots and mapper snapshots only with --plots
    assert not list(out.glob("ICP_plot*.png")) and not list(out.glob("map_*.obj"))
    assert config.load(out / "config.toml") == config.RunConfig(max_poses=3)
    assert (tmp_path / "run.rrd").stat().st_size > 10_000
    # a hypothesis is copied when the map branches, which this run does not reach
    hyp = next(iter(navigator.mapGraph.mapAlgorithm.mapHyps.values()))
    assert hyp.copy(1).paths.keys() == hyp.paths.keys()
