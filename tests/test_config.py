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
