"""Run settings: TOML round trip and the arm's actuator presets."""

from pathlib import Path

import pytest

from darkmapper import config


def test_round_trip_with_actuator_preset(tmp_path: Path) -> None:
    path = tmp_path / "run.toml"
    path.write_text('[arm.actuator]\npreset = "xm430"\nkp = 55.0\n')
    cfg = config.load(path)
    assert cfg.arm.actuator.preset == "xm430"
    assert cfg.arm.actuator.kp == 55.0  # the override
    assert cfg.arm.actuator.max_torque == 4.1  # from the preset
    assert cfg.longarm.actuator == config.ActuatorConfig()  # untouched table: ideal
    path.write_text(config.to_toml(cfg))
    assert config.load(path) == cfg


def test_unknown_actuator_preset(tmp_path: Path) -> None:
    path = tmp_path / "run.toml"
    path.write_text('[arm.actuator]\npreset = "nope"\n')
    with pytest.raises(ValueError, match="preset"):
        config.load(path)


def test_randomized_plant_is_seeded() -> None:
    from darkmapper.robots.arm import randomized
    from darkmapper.sim.mujoco_arm import ArmParams

    base = ArmParams(odom_noise=0.02, frictionloss=0.05)
    r = config.RandomizeConfig(enabled=True)
    a, b, c = randomized(base, r, 0), randomized(base, r, 0), randomized(base, r, 1)
    assert a == b and a != c
    assert a.kp != base.kp and abs(a.kp / base.kp - 1) <= r.kp
    assert a.armature == 0.0  # relative spread of zero stays zero
    assert base.latency <= a.latency <= base.latency + r.latency


def test_randomize_off_by_default(tmp_path: Path) -> None:
    from darkmapper.robots.arm import make_arm

    path = tmp_path / "run.toml"
    path.write_text("[arm.randomize]\nkp = 0.5\n")
    cfg = config.load(path)
    assert not cfg.arm.randomize.enabled
    arm, _ = make_arm(cfg)
    assert arm.params.kp == cfg.arm.actuator.kp


def test_export_model(tmp_path: Path) -> None:
    from darkmapper.cli import run_main
    from darkmapper.sim.mujoco_arm import mujoco

    out = tmp_path / "longarm.xml"
    run_main(["export-model", "--robot", "longarm", "--out", str(out)])
    model = mujoco.MjModel.from_xml_path(str(out))
    assert model.njnt == 3 + 4 and model.joint("back_j1").id >= 0
