"""Score the robot's own contact pipeline (``darkmapper.robots.arm``: ``contacts.end_contacts``,
the probes of ``[arm] probes`` and the mount force of ``[arm] mount_force``) on the geometry
cases, against the simulator's contact points.

Each case sweeps the front arm, then the back arm, through ``navigator.observe`` as a run
does, so the probes and the sensor are the ones in ``src``. Truth (``read_contacts``, the base
pose) is read at every control step and used only to score. Per detected end (D1) that touches
a wall:

- before: the end's answer (``EndContacts.single`` or ``.pair``, M4 kept; with the mount force
  when the sensor is on);
- after: the probe's points when a probe was used, else the end's answer.

Scores, as in ``evaluate.py`` and ``probe.py``: covered (every contacting link of the swept arm
has a candidate within 2 cm of one of its contact points), false (share of candidates more
than 5 cm from every contact point), extent (largest distance between candidates).

    .venv/bin/python tools/analysis/contact_methods/src_probe.py --robot longarm
        [--config FILE] [--probes shift bend pair_shift] [--mount-force] --out DIR
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))

import evaluate as E  # noqa: E402
import record as R  # noqa: E402
from contact_localization import inverse, read_contacts  # noqa: E402

from darkmapper import config  # noqa: E402
from darkmapper.config import RunConfig  # noqa: E402
from darkmapper.robots.arm import contacts as C  # noqa: E402
from darkmapper.robots.arm import make_arm  # noqa: E402
from darkmapper.robots.arm.detectors import STALL_FRAMES  # noqa: E402
from darkmapper.robots.arm.navigator import ArmNavigator  # noqa: E402

WINDOW = STALL_FRAMES  # frames before an end whose contacts label it, as in evaluate.py
FAR = 0.05  # m: a candidate farther than this from every contact point is false


def run_case(cfg: RunConfig, robot: str, case: dict) -> list[dict]:
    cfg = copy.deepcopy(cfg)
    name = case["map"] or "short_dead_end.txt"
    cfg.map_file = str(R.MAPS / name if (R.MAPS / name).exists() else R.DATA / name)
    cfg.start_offset = 0.0
    arm_cfg = cfg.longarm if robot == "longarm" else cfg.arm
    arm_cfg.start = list(case["start"])
    sim, walls = make_arm(cfg, arm_cfg)
    nav = ArmNavigator(sim, walls, cfg, arm_cfg)
    if not nav.probes:
        nav.probes = ["none"]  # observe computes each end's answer only with probes; none is chosen
    n = sim.params.num_links
    answers: dict[int, C.EndContacts] = {}
    real = C.end_contacts

    def capture(ev, face, params, cp, free):
        e = real(ev, face, params, cp, free)
        answers[id(ev)] = e
        return e

    C.end_contacts = capture  # navigator.observe calls it through the module
    rows = []
    try:
        for face in (True, False):
            frames: list[tuple[float, list, list]] = []  # time, base pose, contact rows
            gen = nav.observe(face, True)
            try:
                next(gen)
                while True:
                    sim.step()
                    frames.append((sim.time, sim.base_pose(), read_contacts(sim, 0, 0, case["name"])))
                    next(gen)
            except StopIteration as stop:
                obs = stop.value
            sweep_frames = len(frames)
            times = np.array([f[0] for f in frames])
            probe_frames = 0
            for ev in obs.events:
                e = answers.get(id(ev))
                probe = ev.get("probe")
                if probe:
                    probe_frames += probe.get("frames", 0)
                if e is None or not e.detected:
                    continue
                i = int(np.searchsorted(times, ev["time"] - 1e-9))
                lo = max(0, i - WINDOW + 1)
                arm_links = range(0, n) if face else range(n, 2 * n)
                touch = None
                for j in range(min(i, len(frames) - 1), lo - 1, -1):
                    pts = [r for r in frames[j][2] if r["link"] in arm_links]
                    if pts:
                        touch = (frames[j][1], pts)
                        break
                if touch is None:
                    continue
                base, pts = touch
                txy = inverse(np.array([[r["x_m"], r["y_m"]] for r in pts]),
                              [base[0], base[1], base[2] + np.pi])
                tl = np.array([r["link"] % n for r in pts])
                before = e.pair if len(e.pair) else e.single
                after = before
                if probe and probe.get("used") and probe.get("points") is not None:
                    after = np.asarray(probe["points"])
                row = dict(case=case["name"], split=case["split"], face=face,
                           link=e.link, links=len(set(tl.tolist())), force=e.with_force,
                           kind=probe["kind"] if probe else "", used=bool(probe and probe.get("used")),
                           new_contact=bool(probe and probe.get("new_contact")),
                           frames=probe.get("frames", 0) if probe else 0)
                for tag, cp in (("before", before), ("after", after)):
                    row[f"{tag}_n"] = len(cp)
                    row[f"{tag}_covered"] = bool(len(cp)) and E.covered_all(cp, txy, tl)
                    if len(cp):
                        d = np.linalg.norm(cp[:, None] - txy[None], axis=2).min(1)
                        row[f"{tag}_false"] = float((d > FAR).mean())
                        row[f"{tag}_extent"] = float(np.ptp(cp, axis=0).max()) if len(cp) > 1 else 0.0
                rows.append(row)
            rows.append(dict(case=case["name"], face=face, sweep_frames=sweep_frames,
                             probe_frames=probe_frames, kind="_frames"))
    finally:
        C.end_contacts = real
    return rows


def summary(df: pd.DataFrame, title: str) -> str:
    fr = df[df.kind == "_frames"]
    ev = df[df.kind != "_frames"]
    lines = [f"# {title}", "",
             f"Probe frames per sweep frame: {fr.probe_frames.sum() / max(fr.sweep_frames.sum(), 1):.3f}", "",
             "| Class | Events | Covered, before -> after | False, before -> after | Extent median, before -> after | New contact | Frames per probe |",
             "|---|---:|---|---|---|---:|---:|"]

    def cls(r):
        if r.force:
            return "mount force"
        if r.kind and r.used:
            return f"probe {r.kind}"
        if r.kind:
            return f"probe {r.kind}, not used"
        return "no probe"

    ev = ev.assign(cls=ev.apply(cls, axis=1))
    for c, g in ev.groupby("cls"):
        f = lambda k: g[k].mean() if k in g and g[k].notna().any() else float("nan")  # noqa: E731
        m = lambda k: g[k].median() if k in g and g[k].notna().any() else float("nan")  # noqa: E731
        lines.append(f"| {c} | {len(g)} | {f('before_covered'):.3f} -> {f('after_covered'):.3f} | "
                     f"{f('before_false'):.3f} -> {f('after_false'):.3f} | "
                     f"{m('before_extent'):.3f} -> {m('after_extent'):.3f} m | "
                     f"{g.new_contact.mean():.3f} | {g.frames.mean():.0f} |")
    lines.append(f"| all | {len(ev)} | {ev.before_covered.mean():.3f} -> {ev.after_covered.mean():.3f} | "
                 f"{ev.before_false.mean():.3f} -> {ev.after_false.mean():.3f} | "
                 f"{ev.before_extent.median():.3f} -> {ev.after_extent.median():.3f} m | | |")
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cases", type=Path, default=HERE / "cases_geometry.json")
    ap.add_argument("--config", type=Path)
    ap.add_argument("--robot", choices=["arm", "longarm"], default="arm")
    ap.add_argument("--probes", nargs="*", default=["shift", "bend", "pair_shift"])
    ap.add_argument("--mount-force", action="store_true")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    cfg = config.load(args.config) if args.config else RunConfig()
    arm_cfg = cfg.longarm if args.robot == "longarm" else cfg.arm
    arm_cfg.probes = list(args.probes)
    arm_cfg.mount_force = args.mount_force
    cases = [c for c in json.loads(args.cases.read_text()) if c["map"] is not None]
    rows = []
    for case in cases:
        rows += run_case(cfg, args.robot, case)
        print(case["name"], flush=True)
    df = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out / "events.csv", index=False)
    title = (f"src probes {args.probes}, mount force {args.mount_force}, {args.robot}, "
             f"config {args.config}, D1 {C.contact_params(arm_cfg).d1_torque} N m")
    text = summary(df, title)
    (args.out / "summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
