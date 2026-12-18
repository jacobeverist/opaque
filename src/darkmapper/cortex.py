"""DCC circuits that learn from the robot's own sensorimotor stream during a run (``[cortex]``).

Two models from ``tools/analysis/dcc_cognitive/study.py`` (doc/analysis/dcc_cognitive/), run
online and prequentially (each step is scored before it is learned):

- ``ForwardModel``: a PredictiveLearner predicts each swept joint's next velocity bin from its
  error, velocity and effort, a forward model of free motion; its error per sample is the
  surprise, beside the persistence baseline (next bin = this one).
- ``ViewModel``: a ContextLearner predicts a stop's tactile view (the polar profile of the
  space the body's footprints occupied during the stop) from a place code of the odometry
  pose (``PlaceCode``; ``[cortex] view_context``, or from the previous view and the drive);
  it records the surprise, the earlier stop whose view code overlaps most, and a
  loop-closure candidate: the best view match among earlier stops whose place code overlaps
  by ``LOOP_GATE`` or more.

``Cortex`` feeds both at the end of each stop (``explore.stop``) and saves ``cortex.npz``. The
mapper and the tree do not read it. The ``dcc`` package comes from a dcc-core checkout, which
this project does not change: ``[cortex] dcc_python``, else ``DCC_PYTHON``, else
``~/projects/dcc-workspace/dcc-core/bindings/python``.
"""

from __future__ import annotations

import importlib
import os
import sys
from pathlib import Path
from typing import Any

import numpy as np

from darkmapper.config import CortexConfig, seed

VBINS = 16  # velocity bins per joint (forward model)
SECTORS = 36  # view profile sectors
LOOP_GATE = 0.5  # place code overlap of a loop-closure candidate
DEFAULT_DCC = Path.home() / "projects/dcc-workspace/dcc-core/bindings/python"

dcc: Any = None


def load_dcc(path: str = "") -> Any:
    """Import ``dcc`` from ``path``, ``DCC_PYTHON`` or ``DEFAULT_DCC``."""
    global dcc
    if dcc is None:
        where = path or os.environ.get("DCC_PYTHON") or str(DEFAULT_DCC)
        if where not in sys.path:
            sys.path.insert(0, where)
        try:
            dcc = importlib.import_module("dcc")
        except ImportError as e:
            raise RuntimeError(
                f"[cortex] needs the dcc Python package, not found in {where}: build dcc-core's "
                "Python bindings or set [cortex] dcc_python / DCC_PYTHON"
            ) from e
    return dcc


def dense(acts, width: int) -> np.ndarray:
    """Active bit indices as a bool row of ``width``."""
    row = np.zeros(width, bool)
    row[list(acts)] = True
    return row


class Codes:
    """One FixedWeightTransformNode per scalar, all feeding one port of ``target``."""

    def __init__(self, net, target, port, bounds, cells, weight, seed):
        self.bounds = bounds
        self.nodes = []
        for i, (lo, hi) in enumerate(bounds):
            n = net.add(
                dcc.FixedWeightTransformNode(
                    lower_bound=lo, upper_bound=hi, num_cells=cells, weight=weight, seed=seed + i
                )
            )
            net.connect(n, target, port)
            self.nodes.append(n)

    def set(self, values) -> None:
        for n, (lo, hi), v in zip(self.nodes, self.bounds, values, strict=True):
            n.value = float(np.clip(v, lo, hi))

    def bits(self) -> set[int]:
        out, off = set(), 0
        for n in self.nodes:
            out.update(off + a for a in n.acts())
            off += n.num_bits()
        return out

    def width(self) -> int:
        return sum(n.num_bits() for n in self.nodes)


class ForwardModel:
    """The swept arm's free motion. Bounds come from the first sweep it is given (its 99th
    percentile joint error and velocity, its largest effort), so they are the robot's own."""

    def __init__(self, num_links: int, angles, targets, efforts, seed: int, **params: Any):
        emax = float(np.percentile(np.abs(targets - angles), 99))
        vmax = float(np.percentile(np.abs(np.diff(angles, axis=0)), 99))
        fmax = float(np.abs(efforts).max()) or 1.0
        self.bounds = dict(err=emax, vel=vmax, effort=fmax)
        self.n = num_links
        net = dcc.Network()
        self.pl = net.add(
            dcc.PredictiveLearner(
                num_groups=num_links,
                num_cells_per_group=VBINS,
                num_active_cells_per_group=1,
                credit_delay=1,
                seed=seed,
                **{"num_dendrites_per_cell": 32, **params},
            )
        )
        bounds = [(-emax, emax)] * num_links + [(-vmax, vmax)] * num_links
        self.state = Codes(
            net, self.pl, "input", bounds + [(-fmax, fmax)] * num_links, 32, 4, seed + 100
        )
        self.credit = Codes(net, self.pl, "credit", [(-vmax, vmax)] * num_links, VBINS, 1, seed)
        net.build()
        self.net = net

    def sweep(self, angles, targets, efforts) -> tuple[np.ndarray, np.ndarray]:
        """Learn one sweep's samples; per sample the model's and persistence's error in
        [0, 1] (NaN at the first, which has no prediction)."""
        n = self.n
        vel = np.vstack([np.zeros((1, n)), np.diff(angles, axis=0)])  # vel[i]: into sample i
        surprise = np.full(len(angles), np.nan)
        base = np.full(len(angles), np.nan)
        self.sdr = {k: [] for k in ("state", "credit", "predicted")}  # per sample, bool rows
        ws, wc, wp = self.state.width(), self.credit.width(), self.pl.num_bits()
        pred = last = None
        for i in range(len(angles)):
            self.state.set(np.concatenate([targets[i] - angles[i], vel[i], efforts[i]]))
            self.credit.set(vel[i])
            self.net.execute(learn=True)  # grades last tick's prediction against this velocity
            actual = np.array([c.acts()[0] for c in self.credit.nodes])
            if pred is not None and last is not None:
                surprise[i] = np.abs(pred - actual).mean() / (VBINS - 1)
                base[i] = np.abs(last - actual).mean() / (VBINS - 1)
            last = actual
            acts = np.array(self.pl.acts())
            pred = np.array([self._decode(acts, g) for g in range(n)])
            # the state code, the velocity bins it is graded on, the bins predicted for the next
            self.sdr["state"].append(dense(self.state.bits(), ws))
            self.sdr["credit"].append(dense(self.credit.bits(), wc))
            self.sdr["predicted"].append(dense(acts, wp))
        return surprise, base

    @staticmethod
    def _decode(acts: np.ndarray, g: int) -> float:
        a = acts[(acts >= g * VBINS) & (acts < (g + 1) * VBINS)] - g * VBINS
        return float(a.mean()) if len(a) else (VBINS - 1) / 2


def profile(quads: np.ndarray) -> np.ndarray:
    """Polar profile of footprint corners (any shape ending in 2, root frame): the farthest
    corner in each of ``SECTORS`` headings."""
    c = np.asarray(quads, float).reshape(-1, 2)
    ang = np.arctan2(c[:, 1], c[:, 0])
    b = ((ang + np.pi) / (2 * np.pi) * SECTORS).astype(int) % SECTORS
    prof = np.zeros(SECTORS)
    np.maximum.at(prof, b, np.hypot(c[:, 0], c[:, 1]))
    return prof


def rel(a, b) -> np.ndarray:
    """Pose b in the frame of pose a (x, y, yaw)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = b[:2] - a[:2]
    c, s = np.cos(a[2]), np.sin(a[2])
    return np.array(
        [c * d[0] + s * d[1], -s * d[0] + c * d[1], (b[2] - a[2] + np.pi) % (2 * np.pi) - np.pi]
    )


class PlaceCode:
    """A place code of an odometry pose: a HyperGridTransformNode over (x, y) (12 grids, moduli
    0.8 to 9 m, 2 active bins of 8 per axis: code overlap 0.83 on average for poses 0.15 m
    apart, 0.07 beyond 1 m) and a PeriodicScalarTransformNode over the yaw, both feeding
    ``port`` of ``target``."""

    def __init__(self, net, target, port: str, seed: int):
        self.xy = net.add(
            dcc.HyperGridTransformNode(
                input_dims=2,
                subspace_dims=2,
                num_grids=12,
                num_bins=8,
                num_acts=2,
                modulus_method="evenly_spaced",
                min_modulus=0.8,
                max_modulus=9.0,
                seed=seed,
            )
        )
        self.yaw = net.add(
            dcc.PeriodicScalarTransformNode(
                lower_bound=-np.pi,
                upper_bound=np.pi,
                modulus=2 * np.pi,
                num_cells=32,
                weight=4,
                seed=seed + 1,
            )
        )
        net.connect(self.xy, target, port)
        net.connect(self.yaw, target, port)

    def set(self, pose) -> None:
        self.xy.vector = [float(pose[0]), float(pose[1])]
        self.yaw.value = float((pose[2] + np.pi) % (2 * np.pi) - np.pi)

    def bits(self) -> set[int]:
        """The (x, y) code's active bits (the yaw left out: a place is visited both ways)."""
        return set(self.xy.acts())


class ViewModel:
    """Stop views: a ContextLearner over the profile's code, in a context of ``context``:
    ``prev``, the previous view and the drive (dx, dy in the previous stop's odometry frame);
    ``place``, the place code of the odometry pose (``PlaceCode``); or ``both``."""

    def __init__(self, view_range: float, seed: int, context: str = "prev"):
        if context not in ("prev", "place", "both"):
            raise ValueError(f"context {context!r}: not prev, place or both")
        net = dcc.Network()
        self.cl = net.add(
            dcc.ContextLearner(
                num_columns=SECTORS * 32,
                num_cells_per_column=8,
                num_dendrites_per_cell=16,
                num_syn_per_dendrite=32,
                dendrite_fire_thresh=20,
                seed=seed,
            )
        )
        self.inp = Codes(net, self.cl, "input", [(0, view_range)] * SECTORS, 32, 4, seed)
        self.ctx = None
        if context != "place":
            ctx = [(0, view_range)] * SECTORS + [(-0.6, 0.6)] * 2
            self.ctx = Codes(net, self.cl, "context", ctx, 32, 4, seed + 100)
        self.place = PlaceCode(net, self.cl, "context", seed + 200) if context != "prev" else None
        net.build()
        self.net = net
        self.codes: list[set[int]] = []
        self.places: list[set[int]] = []
        self.prev: tuple[np.ndarray, np.ndarray] | None = None  # profile, odometry pose

    def loop_closure(self, gate: float) -> dict[str, Any]:
        """The last stop's loop-closure candidate: of the earlier stops (the previous one
        excluded) whose place code overlaps the last one's by ``gate`` or more, the one whose
        view code overlaps most, and that overlap (-1 and NaN without a place code or a
        candidate)."""
        if not self.places:
            return dict(loop_score=np.nan, loop_match=-1)
        place, code = self.places[-1], self.codes[-1]
        cands = [
            (len(code & self.codes[j]) / len(code), j)
            for j in range(len(self.places) - 2)
            if len(place & self.places[j]) / len(place) >= gate
        ]
        score, match = max(cands, default=(np.nan, -1))
        return dict(loop_score=float(score), loop_match=int(match))

    def stop(self, prof: np.ndarray, odom) -> dict[str, Any]:
        """Learn one stop's view; its surprise and best overlap with an earlier stop, the
        previous one excluded (``best_match`` -1 when there is none)."""
        if self.ctx is not None:
            if self.prev is None:
                self.ctx.set(np.zeros(SECTORS + 2))
            else:
                self.ctx.set(np.concatenate([self.prev[0], rel(self.prev[1], odom)[:2]]))
        if self.place is not None:
            self.place.set(odom)
        self.inp.set(prof)
        self.net.execute(learn=True)
        code = self.inp.bits()
        self.sdr = dict(
            view=dense(code, self.inp.width()),
            learner=dense(self.cl.acts(), self.cl.num_bits()),
        )
        if self.ctx is not None:
            self.sdr["prev"] = dense(self.ctx.bits(), self.ctx.width())
        if self.place is not None:
            self.sdr["place_xy"] = dense(self.place.xy.acts(), self.place.xy.num_bits())
            self.sdr["place_yaw"] = dense(self.place.yaw.acts(), self.place.yaw.num_bits())
        ov = [len(code & c) / len(code) for c in self.codes[:-1]]
        self.codes.append(code)
        if self.place is not None:
            self.places.append(self.place.bits())
        self.prev = (prof, np.asarray(odom, float))
        return dict(
            surprise=float(self.cl.anomaly_score),
            best_overlap=max(ov) if ov else 0.0,
            best_match=int(np.argmax(ov)) if ov else -1,
        )


class Cortex:
    """Both models over a run's stops (module doc)."""

    def __init__(self, cfg: CortexConfig):
        load_dcc(cfg.dcc_python)
        self.cfg = cfg
        self.seed = seed()
        self.forward: ForwardModel | None = None
        self.views = ViewModel(cfg.view_range, self.seed, cfg.view_context) if cfg.views else None
        self.samples: dict[str, list] = {
            k: [] for k in ("stop", "sweep", "face", "time", "surprise", "persistence")
        }
        self.stops: dict[str, list] = {
            k: []
            for k in (
                "surprise",
                "best_overlap",
                "best_match",
                "loop_score",
                "loop_match",
                "pose_map",
                "pose_odom",
            )
        }
        self.sweeps = 0
        # the SDRs, packed bits (``np.packbits``) per row: sdr/samples/* as samples, sdr/stops/*
        # as stops; sdr/width/* the bits per row
        self.sdr: dict[str, list[np.ndarray]] = {}
        self.sdr_width: dict[str, int] = {}

    def add_stop(self, observations: list[Any]) -> None:
        """Learn a stop's sweeps (``Observation``s, in sweep order)."""
        stop = len(self.stops["surprise"])
        quads = []
        for obs in observations:
            ev = obs.evidence
            s = ev.table("samples")
            quads.append(ev.table("footprints")["quad_node"])
            if self.cfg.forward and self._has_arm(s):
                self._sweep(stop, obs.face, s)
            self.sweeps += 1
        sw = observations[0].evidence.table("sweeps")
        row = dict(
            surprise=np.nan, best_overlap=np.nan, best_match=-1, loop_score=np.nan, loop_match=-1
        )
        if self.views is not None:
            prof = profile(np.concatenate(quads))
            row |= self.views.stop(prof, sw["pose_odom"][0])
            self._add_sdr("stops", self.views.sdr)
            self.stops.setdefault("profile", []).append(prof)
            row |= self.views.loop_closure(LOOP_GATE)
        for k, v in row.items():
            self.stops[k].append(v)
        self.stops["pose_map"].append(sw["pose_map"][0])
        self.stops["pose_odom"].append(sw["pose_odom"][0])

    @staticmethod
    def _has_arm(s: dict[str, np.ndarray]) -> bool:
        """Samples with joint readings (the arm robots; the ideal robot has none)."""
        a, f = s["angles"], s["efforts"]
        return (
            len(a) > 2 and a.shape[1] >= 2 and bool(np.isfinite(a).all() and np.isfinite(f).all())
        )

    def _sweep(self, stop: int, face: bool, s: dict[str, np.ndarray]) -> None:
        n = s["angles"].shape[1] // 2
        j = slice(0, n) if face else slice(n, 2 * n)  # the swept arm; front first
        ang, tgt, eff = s["angles"][:, j], s["targets"][:, j], s["efforts"][:, j]
        if self.forward is None:
            self.forward = ForwardModel(n, ang, tgt, eff, self.seed)
        surprise, base = self.forward.sweep(ang, tgt, eff)
        for key, rows in self.forward.sdr.items():
            for r in rows:
                self._add_sdr("samples", {key: r})
        k = len(ang)
        for key, v in (
            ("stop", [stop] * k),
            ("sweep", [self.sweeps] * k),
            ("face", [face] * k),
            ("time", s["time"]),
            ("surprise", surprise),
            ("persistence", base),
        ):
            self.samples[key].extend(v)

    def _add_sdr(self, table: str, rows: dict[str, np.ndarray]) -> None:
        for k, r in rows.items():
            self.sdr.setdefault(f"sdr/{table}/{k}", []).append(np.packbits(r))
            self.sdr_width[f"sdr/width/{table}/{k}"] = len(r)

    def save(self, path: str | Path) -> None:
        arrays: dict[str, Any] = {f"samples/{k}": np.asarray(v) for k, v in self.samples.items()}
        arrays |= {f"stops/{k}": np.asarray(v) for k, v in self.stops.items()}
        arrays |= {k: np.asarray(v) for k, v in self.sdr.items()}
        arrays |= {k: np.asarray(v) for k, v in self.sdr_width.items()}
        np.savez(path, **arrays)
