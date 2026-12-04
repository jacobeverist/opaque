"""Record Bullet probe responses to the calibration scenarios in darkmapper.sim.calibration.

Writes tests/fixtures/bullet_response.npz, the reference the MuJoCo simulator is tuned against.
Needs the legacy Bullet extension (src/modules/bulletprobe) built. Runs in a few seconds:

    .venv/bin/python tools/record_bullet_response.py
"""

from __future__ import annotations

import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

from darkmapper.sim import calibration
from darkmapper.sim.worlds import load_map_file

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
MAP_FILE = SRC / "testData" / "curveEnv" / "mapFile0004.txt"
START_QUAT = [0.0, 1.0, 0.0, -1.62920684943e-07]
START_POS = [1.65, 0.04, 0.0]


class BulletAdapter:
    def __init__(self, probe: Any) -> None:
        self.probe = probe
        self.num_joints = probe.getNumJoints()

    def set_target(self, i: int, angle: float) -> None:
        self.probe.setServo(i, np.degrees(angle))

    def set_limit(self, i: int, impulse: float) -> None:
        self.probe.setJointTorque(i, impulse)

    def step(self) -> None:
        self.probe.frameStarted()

    def angle(self, i: int) -> float:
        return self.probe.getServo(i)

    def seg_pose(self, i: int) -> tuple[float, float, float]:
        x, y, h = self.probe.getActualSegPose(i)
        return x, y, h


def main() -> None:
    for p in ["modules", "modules/bulletprobe"]:
        sys.path.insert(1, str(SRC / p))
    sys.path.insert(1, str(SRC))
    from opaque.robot.BulletProbe import BulletProbe  # needs the legacy sys.path

    walls = [w.tolist() for w in load_map_file(MAP_FILE)]

    def factory() -> BulletAdapter:
        probe = BulletProbe(
            START_QUAT, START_POS, 40, 0.15, 0.1, 0.15, 1000.0, 1.0, physics="bullet"
        )
        probe.setWalls(walls)
        return BulletAdapter(probe)

    start = time.time()
    data = calibration.run_all(factory)
    out = ROOT / "tests" / "fixtures" / "bullet_response.npz"
    np.savez_compressed(out, **data)
    print(f"wrote {out} in {time.time() - start:.1f} s")
    for k, v in data.items():
        print(k, v.shape)


if __name__ == "__main__":
    main()
