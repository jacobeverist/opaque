"""`darkmapper run` on the junction map for a few poses (about 20 s), and the config file."""

import os
import subprocess
import sys
from pathlib import Path

from darkmapper import config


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


def test_run_builds_a_map(tmp_path: Path) -> None:
    out = tmp_path / "run"
    env = dict(os.environ, DARKMAPPER_SEED="0", MPLBACKEND="Agg")
    cmd = [sys.executable, "-m", "darkmapper.cli", "run", "--max-poses", "3", "--out", str(out)]
    cmd += ["--rerun", str(tmp_path / "run.rrd")]
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    assert "finished: max_poses reached" in proc.stdout
    # max_poses 3 stops once the map has 4 nodes
    assert sorted(p.name for p in out.glob("node*.json")) == [f"node{i:04d}.json" for i in range(4)]
    assert (out / "stateSave_0003.json").exists()
    # debug plots and mapper snapshots only with --plots
    assert not list(out.glob("ICP_plot*.png")) and not list(out.glob("map_*.obj"))
    assert config.load(out / "config.toml") == config.RunConfig(max_poses=3)
    assert (tmp_path / "run.rrd").stat().st_size > 10_000
