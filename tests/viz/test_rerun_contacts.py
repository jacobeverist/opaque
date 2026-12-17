"""The contact layers a run logs to rerun (``darkmapper.viz.rerun_contacts``)."""

import re
from typing import Any

import pytest
import rerun as rr

from darkmapper import cli, config
from darkmapper.viz.rerun_contacts import log_run
from darkmapper.viz.rerun_log import RerunLog


@pytest.mark.slow
def test_long_arm_run_logs_every_layer_by_behavior(
    tmp_path: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A long-link run with the mount force sensor and every probe logs the sweep, probe and
    live layers under their behavior, per node, and the mount force readings."""
    cfg = config.RunConfig(
        map_file="src/darkmapper/data/short_junction.txt", robot_type="longarm", max_poses=6
    )
    cfg.longarm.mount_force = True
    cfg.longarm.probes = ["shift", "bend", "pair_shift"]
    nav = cli.build(cfg)
    paths: set[str] = set()
    log = rr.log

    def record(path: str, *args: Any, **kw: Any) -> None:
        paths.add(re.sub(r"/node\d+$", "", path))
        log(path, *args, **kw)

    monkeypatch.setattr(rr, "log", record)
    monkeypatch.chdir(tmp_path)  # the mapper writes its state files into the cwd
    cli.run(nav, [RerunLog(nav, nav.truth.walls(), str(tmp_path / "run.rrd"))])
    methods = {m for node in nav.mapGraph.localNodes for m in node.evidence.methods()}
    assert {"m0", "m1_wall", "m2"} <= methods
    for m in methods:  # each method of the evidence store has a layer of its own
        if m.startswith("probe_"):
            assert f"map/probe/{m[len('probe_') :]}/kept" in paths
        else:
            assert f"map/sweep/{m}" in paths
    for layer in ("free", "d1", "m1_link", "mount_force"):
        assert f"map/sweep/{layer}" in paths
    for layer in ("d1", "m2", "m2p", "m2_force", "m4_dropped", "probe_config", "probe_kept"):
        assert f"map/live/{layer}" in paths
    assert any(p.startswith("map/probe/") and p.endswith("/config") for p in paths)
    assert "sensors/mount_force/front_x" in paths
    assert {"map/truth/contacts", "world/truth/contacts"} <= paths

    # the saved stores give the same layers offline, with the footprints for free space
    paths.clear()
    cli._write_sim_params(nav)  # as run_main does: the arm geometry for the ends layers
    assert log_run(tmp_path) == len(nav.mapGraph.localNodes)
    for m in methods:
        if not m.startswith("probe_"):
            assert f"map/sweep/{m}" in paths
    assert {"map/sweep/footprints", "map/sweep/d1", "map/truth/contacts"} <= paths
