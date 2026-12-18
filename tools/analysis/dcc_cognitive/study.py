"""DCC circuits on the arm robot's own sensorimotor stream (doc/analysis/dcc_cognitive/).

Two studies, both scored on what the robot can observe, never on the simulator's truth:

- ``forward``: a PredictiveLearner predicts each swept joint's motion (velocity) from the
  previous joint error, velocity and effort, a forward model of free motion. Its surprise
  (its prediction error) is a contact cue. Scored per target: does surprise predict that the
  target is not reached (outcome ``contact`` or ``timeout``), and how far before the target
  ends does it rise?
- ``views``: each stop's tactile view is the polar profile of the space the robot's own
  body occupied during the stop's sweeps (footprints from its joint angles). A
  ContextLearner predicts a stop's view from the previous view and the drive between them.
  Scored on revisits, as the robot's own map pose judges them: is a revisited place
  predicted (low surprise), and does view overlap recognize it?

Every learner runs online and prequentially: each step is scored before it is learned.

The models are ``darkmapper.cortex``'s (``[cortex]`` runs them during a run); the ``dcc``
package comes from ``DCC_PYTHON`` (default ``~/projects/dcc-workspace/dcc-core/bindings/python``).

    .venv/bin/python tools/analysis/dcc_cognitive/study.py forward RUN_DIR... --out DIR
    .venv/bin/python tools/analysis/dcc_cognitive/study.py views RUN_DIR... --out DIR
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from darkmapper.cortex import ForwardModel, ViewModel, load_dcc, profile
from darkmapper.evidence import Evidence

load_dcc()

NUM_LINKS = 6
WIN = 6  # samples (0.4 s) in a scoring window
ETA = 45  # samples (3 s) before a target end in the event-triggered averages


def nodes(run: Path) -> list[Evidence]:
    """The run's evidence stores in node order."""
    return [Evidence.load(p) for p in sorted(run.glob("node*_evidence.npz"))]


def auroc(pos, neg) -> float:
    """Probability a positive scores above a negative (ties half)."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    gt = (pos[:, None] > neg[None, :]).mean()
    eq = (pos[:, None] == neg[None, :]).mean()
    return float(gt + 0.5 * eq)


# --- forward model ------------------------------------------------------------------------


def sweeps(run: Path):
    """Per sweep: (swept-arm angles, targets, efforts, sample times, ends table rows)."""
    for ev in nodes(run):
        sw, s, en = ev.table("sweeps"), ev.table("samples"), ev.table("ends")
        for k, face in enumerate(sw["face"]):
            j = slice(0, NUM_LINKS) if face else slice(NUM_LINKS, 2 * NUM_LINKS)
            m, me = s["sweep"] == k, en["sweep"] == k
            yield (
                s["angles"][m][:, j],
                s["targets"][m][:, j],
                s["efforts"][m][:, j],
                s["time"][m],
                {c: en[c][me] for c in ("time", "outcome", "detected")},
            )


def forward(runs: list[Path], out: Path, seed: int, params: dict) -> dict:
    data = [sw for r in runs for sw in sweeps(r)]
    # bounds from the robot's own readings (its first sweep's range), not from the simulator
    a0, t0, f0 = data[0][:3]
    model = ForwardModel(NUM_LINKS, a0, t0, f0, seed, **params)
    segs, trace, events = [], [], {}
    for sweep_i, (ang, tgt, eff, time, ends) in enumerate(data):
        surprise, base = model.sweep(ang, tgt, eff)
        trace.append((surprise, base))
        prev = -np.inf
        for t_end, outcome, d1 in zip(ends["time"], ends["outcome"], ends["detected"], strict=True):
            idx = np.flatnonzero((time > prev) & (time <= t_end))
            prev = t_end
            if len(idx) < 2 * WIN:
                continue
            row = dict(sweep=sweep_i, outcome=str(outcome), d1=bool(d1), samples=len(idx))
            # the last WIN samples before the target ends, and the WIN before those
            for name, w in (("end", idx[-WIN:]), ("early", idx[-2 * WIN : -WIN])):
                row[f"model_{name}"] = float(np.nanmean(surprise[w]))
                row[f"base_{name}"] = float(np.nanmean(base[w]))
            segs.append(row)
            j = idx[-1]
            if sweep_i >= len(data) // 2 and j >= ETA:
                events.setdefault(str(outcome), []).append((surprise[j - ETA : j + 1], base[j - ETA : j + 1]))

    # score the second half of the life: the model has learned from the first
    half = len(data) // 2
    late = [s for s in segs if s["sweep"] >= half]

    def split(key, pos=lambda s: s["outcome"] != "settled"):
        return [s[key] for s in late if pos(s)], [s[key] for s in late if s["outcome"] == "settled"]

    res = dict(
        runs=[str(r) for r in runs],
        sweeps=len(data),
        targets=len(segs),
        scored_targets=len(late),
        outcomes={o: sum(s["outcome"] == o for s in late) for o in ("settled", "contact", "timeout")},
        mean_error_model=float(np.nanmean(np.concatenate([t[0] for t in trace[half:]]))),
        mean_error_persistence=float(np.nanmean(np.concatenate([t[1] for t in trace[half:]]))),
    )
    for key in ("model_end", "base_end", "model_early", "base_early"):
        res[f"auroc_not_reached_{key}"] = auroc(*split(key))
        res[f"auroc_timeout_no_d1_{key}"] = auroc(
            *split(key, lambda s: s["outcome"] == "timeout" and not s["d1"])
        )
    eta = {o: (np.nanmean([m for m, _ in v], axis=0), np.nanmean([b for _, b in v], axis=0)) for o, v in events.items()}
    res["eta_samples_before_end"] = ETA
    for o, (m, b) in eta.items():
        res[f"eta_{o}_n"] = len(events[o])
        res[f"eta_{o}_model_peak_samples_before_end"] = int(ETA - np.argmax(m))
        res[f"eta_{o}_model_peak_over_median"] = float(np.max(m) / np.median(m))
        res[f"eta_{o}_base_peak_samples_before_end"] = int(ETA - np.argmax(b))
        res[f"eta_{o}_model"] = m.round(4).tolist()
        res[f"eta_{o}_base"] = b.round(4).tolist()
    res["mean_error_by_sweep"] = [[float(np.nanmean(m)), float(np.nanmean(b))] for m, b in trace]
    res["bounds"] = model.bounds
    plot_forward(segs, trace, half, eta, out)
    (out / "forward.json").write_text(json.dumps(dict(result=res, targets=segs), indent=1))
    return res


def plot_forward(segs, trace, half, eta, out: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].plot([np.nanmean(m) for m, _ in trace], "o-", label="DCC forward model")
    ax[0].plot([np.nanmean(b) for _, b in trace], "s--", label="persistence")
    ax[0].axvline(half - 0.5, color="grey", ls=":")
    ax[0].set(xlabel="sweep (in the robot's life)", ylabel="mean velocity-bin error (of range)", title="Prediction error per sweep")
    ax[0].legend()
    t = (np.arange(ETA + 1) - ETA) / 15.0
    for o, c in (("contact", "tab:red"), ("timeout", "tab:orange"), ("settled", "tab:green")):
        if o in eta:
            ax[1].plot(t, eta[o][0], color=c, label=f"{o}: DCC model")
            ax[1].plot(t, eta[o][1], color=c, ls=":", label=f"{o}: persistence")
    ax[1].set(xlabel="time before the target ends (s)", ylabel="mean velocity-bin error", title="Second half: error leading up to each target end")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "forward.png", dpi=110)


# --- tactile views ------------------------------------------------------------------------



def stops(run: Path):
    """Per stop: (polar profile of the footprints, odometry pose, map pose). A stop starts
    with a front sweep (``ArmConfig.faces`` starts with True) and holds the nodes up to the
    next one; its nodes share one base pose."""
    out = []
    for ev in nodes(run):
        sw, fp = ev.table("sweeps"), ev.table("footprints")
        odom, pmap = sw["pose_odom"][0], sw["pose_map"][0]
        corners = fp["quad_node"].reshape(-1, 2)
        if out and not sw["face"][0]:
            out[-1][2].append(corners)
            continue
        out.append([odom, pmap, [corners]])
    return [(profile(np.concatenate(cs)), odom, pmap) for odom, pmap, cs in out]


def views(runs: list[Path], out: Path, seed: int, near: float) -> dict:
    results = {}
    for run in runs:
        st = stops(run)
        rmax = max(p.max() for p, _, _ in st) * 1.05
        model = ViewModel(rmax, seed)
        rows = []
        for i, (prof, odom, pmap) in enumerate(st):
            r = model.stop(prof, odom)
            # robot's belief: an earlier stop (not the previous one) within ``near`` on its map
            prior = [j for j in range(i - 1) if np.hypot(*(st[j][2][:2] - pmap[:2])) < near]
            l1 = [np.abs(prof - st[j][0]).mean() for j in range(i - 1)]
            best = r["best_match"]
            best_l1 = int(np.argmin(l1)) if l1 else -1
            rows.append(
                dict(
                    stop=i,
                    revisit=bool(prior),
                    surprise=r["surprise"],
                    best_overlap=r["best_overlap"],
                    best_match=best,
                    match_is_map_near=best in prior,
                    best_l1=min(l1) if l1 else float("nan"),
                    l1_match_is_map_near=best_l1 in prior,
                    map_xy=[float(pmap[0]), float(pmap[1])],
                )
            )
        rv = [r for r in rows if r["revisit"]]
        nw = [r for r in rows[2:] if not r["revisit"]]
        results[run.name] = dict(
            stops=len(rows),
            revisits=len(rv),
            surprise_new=float(np.mean([r["surprise"] for r in nw])) if nw else float("nan"),
            surprise_revisit=float(np.mean([r["surprise"] for r in rv])) if rv else float("nan"),
            auroc_overlap_revisit=auroc([r["best_overlap"] for r in rv], [r["best_overlap"] for r in nw]),
            auroc_l1_revisit=auroc([-r["best_l1"] for r in rv], [-r["best_l1"] for r in nw]),
            top1_overlap=float(np.mean([r["match_is_map_near"] for r in rv])) if rv else float("nan"),
            top1_l1=float(np.mean([r["l1_match_is_map_near"] for r in rv])) if rv else float("nan"),
            rows=rows,
        )
        plot_views(run.name, st, rows, out)
    (out / "views.json").write_text(json.dumps(results, indent=1))
    return {k: {m: v for m, v in r.items() if m != "rows"} for k, r in results.items()}


def plot_views(name, st, rows, out: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    xy = np.array([r["map_xy"] for r in rows])
    sc = ax[0].scatter(xy[:, 0], xy[:, 1], c=[r["surprise"] for r in rows], cmap="magma", vmin=0, vmax=1, s=60)
    for r in rows:
        ax[0].annotate(str(r["stop"]), r["map_xy"], fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax[0].set(title="Stops on the robot's map, coloured by surprise", xlabel="x (m)", ylabel="y (m)")
    fig.colorbar(sc, ax=ax[0])
    ax[1].imshow(np.array([p for p, _, _ in st]), aspect="auto", cmap="viridis")
    ax[1].set(xlabel="sector (10°, root frame)", ylabel="stop", title="Tactile views: reach per sector")
    c = ["tab:blue" if r["revisit"] else "tab:grey" for r in rows]
    ax[2].bar(range(len(rows)), [r["surprise"] for r in rows], color=c)
    ax[2].set(xlabel="stop", ylabel="surprise", title="Surprise (blue: a revisit on the robot's map)")
    fig.tight_layout()
    fig.savefig(out / f"views_{name}.png", dpi=110)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("study", choices=["forward", "views"])
    p.add_argument("runs", nargs="+", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--param", action="append", default=[], help="forward: learner KEY=VALUE")
    p.add_argument("--near", type=float, default=0.15, help="views: map distance of a revisit (m)")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    res = forward(a.runs, a.out, a.seed, {k: json.loads(v) for k, v in (x.split('=') for x in a.param)}) if a.study == "forward" else views(a.runs, a.out, a.seed, a.near)
    print(json.dumps(res, indent=1, default=str)[:4000])


if __name__ == "__main__":
    main()
