"""Link isolation (M1) per torque track and threshold, on a record.py recording.

M1, residual-index link isolation (Haddadin, De Luca & Albu-Schaeffer, IEEE T-RO 33(6), 2017,
eq. 58): the most distal joint whose external torque exceeds a threshold names the outermost
contacting link. Scored on target ends that D1 detects and that touch (truth after inference),
against the outermost truth link: exact, too proximal (a joint near the force line reads about
zero) or too distal (a joint beyond the contact holds torque, e.g. the PID's integral).

Torque tracks: ``servo`` (the servo law, with the PID replica when the manifest gives ``ki``) and
``effort`` (the effort reading, a quantized current on the xm430_pid preset). Per track the torque
is either the target's last frame (``last``) or each joint's smallest magnitude over the rest
window, with the last frame's sign (``window``, as D1 reads it). The threshold is chosen on the
dev split (most exact) and reported on the others.

    .venv/bin/python tools/analysis/contact_methods/link_isolation.py RUN_DIR --out OUT.md
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import evaluate as E
import methods as M

THRESHOLDS = (0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6)


def rows_for(sens, man, prm) -> pd.DataFrame:
    n = man["params"]["num_links"]
    sv = man["servo"]
    d1 = E.d1_threshold(sens, man, prm)
    out = []
    for r in man["runs"]:
        run, face = r["run"], r["face"]
        sl = slice(0, n) if face else slice(n, 2 * n)
        idx = np.flatnonzero(sens["run"] == run)
        q = sens["actual"][idx]
        vel = M.velocity(q, sv["dt"])
        tracks = dict(servo=M.servo_torque(M.delayed(sens["command"][idx], sv["latency"]), q, vel, sv),
                      effort=M.servo_torque(None, q, vel, sv, effort=sens["effort"][idx]))
        for e in np.flatnonzero(sens["end_run"] == run):
            last = int(sens["end_frame"][e]) - 1
            w = slice(max(last - E.WINDOW + 1, 0), last + 1)
            rest = np.abs(vel[w][:, sl]).max() < prm["d1_speed"]
            if not (rest and np.abs(tracks["servo"][w][:, sl]).min(0).max() > d1):
                continue
            row = dict(run=run, split=r["split"], frame=int(idx[last]))
            for name, tau in tracks.items():
                row[name + "_last"] = tau[last][sl]
                row[name + "_window"] = np.abs(tau[w][:, sl]).min(0) * np.sign(tau[last][sl])
            out.append(row)
    return out


def score(rows, track: str, thr: float) -> dict:
    c = dict(exact=0, proximal=0, distal=0, none=0, within1=0)
    for r in rows:
        k = M.residual_link(r[track], thr)
        t = max(r["truth_links"])
        c["none" if k is None else "exact" if k == t else "proximal" if k < t else "distal"] += 1
        c["within1"] += k is not None and t in (k, k + 1)  # the set {k, k + 1} holds the link
    return {k: v / max(len(rows), 1) for k, v in c.items()} | dict(events=len(rows))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--params", type=Path, default=Path(__file__).resolve().parent / "params.json")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    man = json.loads((args.run_dir / "manifest.json").read_text())
    prm = json.loads(args.params.read_text())
    sens = dict(np.load(args.run_dir / "sensors.npz"))
    rows = rows_for(sens, man, prm)
    E.label(rows, sens, dict(np.load(args.run_dir / "truth.npz")), man)  # evaluation only
    rows = [r for r in rows if r["touching"]]
    dev = [r for r in rows if r["split"] == "dev"] or rows  # geometry recordings: no wall in dev
    held = [r for r in rows if r["split"] != "dev"]
    lines = [f"# M1 link isolation, {args.run_dir.name}", "",
             f"Detected touching ends: dev {len(dev)}, held-out {len(held)}. Threshold chosen on dev.", "",
             "| Track | Torque | Threshold (dev) | Dev exact | Held-out exact | too proximal | too distal | none | {k, k+1} |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for track in ("servo_last", "servo_window", "effort_last", "effort_window"):
        best = max(THRESHOLDS, key=lambda t: score(dev, track, t)["exact"])
        s, h = score(dev, track, best), score(held, track, best)
        name, kind = track.split("_")
        lines.append(f"| {name} | {kind} | {best} | {s['exact']:.3f} | {h['exact']:.3f} | "
                     f"{h['proximal']:.3f} | {h['distal']:.3f} | {h['none']:.3f} | {h['within1']:.3f} |")
    lines += ["", "Held-out exact by threshold:", "",
              "| Track | " + " | ".join(str(t) for t in THRESHOLDS) + " |",
              "|---|" + "---:|" * len(THRESHOLDS)]
    for track in ("servo_last", "servo_window", "effort_last", "effort_window"):
        lines.append(f"| {track} | " + " | ".join(f"{score(held, track, t)['exact']:.3f}" for t in THRESHOLDS) + " |")
    text = "\n".join(lines) + "\n"
    args.out.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
