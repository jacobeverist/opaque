"""Stage 0 of the contact-methods plan: facts about the study's recorded data that the
method design depends on.

Reads doc/analysis/arm/contact_localization/ (contact_events.xlsx, contact_geometry.jsonl.gz,
sweep_traces.npz) and prints:
- contacts per declared event: active-arm links touching, and separate contact locations
  (native points more than CLUSTER m apart), the multi-contact rate
- held-arm and base wall contacts over all recorded control endpoints
- base drift per sweep
- whether command - actual reproduces the stored absolute error (the signed error is then
  available from the traces)

Usage: python tools/analysis/contact_methods/stage0_facts.py
"""

import gzip
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

STUDY = Path(__file__).resolve().parents[3] / "doc/analysis/arm/contact_localization"
CLUSTER = 0.02  # m: native points closer than this are one contact location


def clusters(points: np.ndarray, radius: float = CLUSTER) -> int:
    """Number of groups of 2D points joined by links shorter than radius."""
    n = len(points)
    group = list(range(n))

    def root(i: int) -> int:
        while group[i] != i:
            group[i] = group[group[i]]
            i = group[i]
        return i

    for i in range(n):
        for j in range(i + 1, n):
            if np.hypot(*(points[i] - points[j])) < radius:
                group[root(i)] = root(j)
    return len({root(i) for i in range(n)})


def main() -> None:
    book = pd.read_excel(STUDY / "contact_events.xlsx", sheet_name=None)
    events, pairs = book["events"], book["event_pairs"]

    print("== contacts per declared event (declaration endpoint, active arm)")
    rows = []
    for eid, g in pairs.groupby("event_id"):
        active = eid.split(":")[1]
        mine = g[g.arm == active]
        rows.append(
            dict(
                event_id=eid,
                links=mine.link_in_arm.nunique(),
                locations=clusters(mine[["x_m", "y_m"]].to_numpy()),
                held_arm=bool((g.arm != active).any()),
            )
        )
    per = pd.DataFrame(rows)
    print(f"events with pairs: {len(per)} of {len(events)}")
    print("active-arm links touching:", per.links.value_counts().sort_index().to_dict())
    print(f"separate locations (> {CLUSTER} m):", per.locations.value_counts().sort_index().to_dict())
    multi = (per.locations > 1).mean()
    print(f"multi-contact rate (more than one location): {multi:.1%}")
    print(f"events where the held arm also touched: {per.held_arm.sum()}")

    print("\n== all recorded endpoints (contact_geometry.jsonl.gz)")
    by_run = defaultdict(lambda: defaultdict(set))
    for line in gzip.open(STUDY / "contact_geometry.jsonl.gz", "rt"):
        r = json.loads(line)
        by_run[r["run"]][r["arm"]].add(r["frame"])
    for run, arms in by_run.items():
        active = run.split(":")[1]
        held = {a: len(f) for a, f in arms.items() if a != active}
        print(f"{run}: active-arm contact frames {len(arms.get(active, ()))}, other {held or 0}")

    print("\n== base drift per sweep (truth)")
    print(book["runs"][["run", "max_base_drift_m"]].to_string(index=False))

    print("\n== signed error from the traces")
    z = np.load(STUDY / "sweep_traces.npz")
    diff = np.abs(np.abs(z["command"] - z["actual"]) - z["error"]).max()
    print(f"max | |command - actual| - error | = {diff:.3g} rad")


if __name__ == "__main__":
    main()
