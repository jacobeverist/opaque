"""Precision and recall of the arm's contact detector against the simulator's contacts.

Runs full sweeps (both arms) of the arm and long-link arm robots from several base poses in
the test maps, once per detector threshold, and labels each sweep target by whether a link of
the swept arm touches a wall (``MuJoCoArm.link_wall_contacts``) in any of its last ``WINDOW``
frames: a link at rest against a wall touches it in some frames and not others. A target
that ends with ``CONTACT`` is a detection; precision is the fraction of detections touching a
wall, recall the fraction of touching ends detected.

    .venv/bin/python tools/contact_pr.py [--robots arm longarm] [--errors 0.15 0.2 0.3 0.4 0.5]
        [--config run.toml]

``--config`` takes the robots' settings (``[arm]``, ``[longarm]``, their ``actuator`` tables) from
a run config, for example the ``xm430`` actuator preset.
"""

from __future__ import annotations

import argparse
import copy
from pathlib import Path

from darkmapper import config
from darkmapper.config import RunConfig
from darkmapper.robots.arm import make_arm
from darkmapper.robots.arm.behaviors import Sweep, fan
from darkmapper.robots.arm.detectors import STALL_FRAMES, JointContactDetector
from darkmapper.skills import Outcome

DATA = Path(config.__file__).parent / "data"
WINDOW = STALL_FRAMES  # frames before a target's end that label it
# (map, base start): in the tube, near the dead end, at the junction
CASES = [
    ("short_dead_end.txt", (1.0, 0.0, 0.0)),
    ("short_dead_end.txt", (1.5, 0.0, 0.0)),
    ("short_junction.txt", (1.0, 0.0, 0.0)),
    ("short_junction.txt", (2.0, 0.0, 0.0)),
]


def sweep_ends(
    robot: str, map_file: str, start: tuple, face: bool, error: float, base: RunConfig
) -> list[tuple[bool, bool]]:
    """(detected, touching) at the end of each target of one sweep of ``robot`` (``arm`` or
    ``longarm``)."""
    cfg = copy.deepcopy(base)
    cfg.robot_type, cfg.map_file, cfg.start_offset = robot, str(DATA / map_file), 0.0
    arm_cfg = getattr(cfg, robot)
    arm_cfg.start = list(start)
    arm, _ = make_arm(cfg, arm_cfg)
    n = arm.params.num_links
    links = range(0, n) if face else range(n, 2 * n)
    sweep = Sweep(arm, fan(face, n), lambda: None, lambda: None)
    sweep.detector = JointContactDetector(arm.arm_angles(), error=error, dt=arm.dt)
    ends = []
    index = sweep.index
    recent: list[bool] = []
    for _ in sweep.run():
        arm.step()
        recent = [*recent[-(WINDOW - 1) :], bool(arm.link_wall_contacts() & set(links))]
        if sweep.index != index:  # the step ended a target
            index = sweep.index
            ends.append((sweep.last_end is Outcome.CONTACT, any(recent)))
            recent = []
    return ends


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--robots", nargs="+", default=["arm", "longarm"])
    ap.add_argument("--errors", type=float, nargs="+", default=[0.15, 0.2, 0.3, 0.4, 0.5])
    ap.add_argument("--config", help="run config with the robots' settings")
    args = ap.parse_args()
    base = config.load(args.config) if args.config else RunConfig()
    head = ("robot", "error", "ends", "touch", "det", "prec", "recall")
    print("{:>8} {:>6} {:>5} {:>5} {:>4} {:>5} {:>6}".format(*head))
    for robot, error in ((r, e) for r in args.robots for e in args.errors):
        ends = [
            e
            for m, start in CASES
            for face in (True, False)
            for e in sweep_ends(robot, m, start, face, error, base)
        ]
        tp = sum(d and t for d, t in ends)
        det = sum(d for d, _ in ends)
        touch = sum(t for _, t in ends)
        prec = tp / det if det else float("nan")
        rec = tp / touch if touch else float("nan")
        print(f"{robot:>8} {error:6.2f} {len(ends):5d} {touch:5d} {det:4d} {prec:5.2f} {rec:6.2f}")


if __name__ == "__main__":
    main()
