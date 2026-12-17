"""Contact layers for rerun (``RerunLog``), grouped by the behavior that produced them and then
by layer, so the viewer's entity tree toggles one layer for every node at once. The node layers
are drawn from each node's evidence and truth stores (``node.evidence``, ``node.truth``,
``darkmapper.evidence``; ``log_node``), live or from a run's saved files (``log_run``): this
module consumes them and computes nothing of its own. Methods that read the simulator
(``ideal``) go under ``map/simulated``, ground truth under ``map/truth`` and ``world/truth``.

Per node, in the map frame at the node's current pose:

- ``map/sweep/free/node<k>``: the free space of the node's sweeps (free pixels of its occupancy
  image), for every robot.
- ``map/sweep/<method>/node<k>``: one layer per method of ``darkmapper.evidence.METHODS`` that
  found points (``m0``, ``ideal``, ``m1_wall``, ``m2``, ``m2p``, ``m2_force``, ``m2p_force``,
  ``m4_dropped``); for the arms also, from the ends table, ``d1`` (the swept arm at each end
  D1 detects), ``m1_link`` (the link M1 names) and ``mount_force`` (the wall force on the arm
  at its mount, ``FORCE_SCALE`` m per N).
- ``map/probe/<kind>/config/node<k>``: the arm at each probe configuration of that kind,
  coloured and labelled by the result (kept candidates or not used), and
  ``map/probe/<kind>/kept/node<k>``: the candidates it kept.

Live, at the frame of each target end, at the estimated root pose then: ``map/live/<layer>``,
the same layers for the latest end only (empty layers cleared), with a label on ``d1`` that
gives the end's outcome, D1, M1 and the answer's kind; ``map/live/probe_config`` and
``map/live/probe_kept`` when its probe finishes. They use the navigator's analysis of the end
(``ArmNavigator.ends``). Scrubbing the timeline steps through the ends.

``sensors/mount_force/<front|back>_<x|y>``: the mount force readings over time.
"""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import rerun as rr

from darkmapper.evidence import METHODS, Evidence, Truth
from darkmapper.robots.arm import contacts as C

FORCE_SCALE = 0.02  # m of arrow per N of mount force
FREE_COLOR = (170, 210, 240)
# point layers: (layer, colour, radius)
POINTS = {
    "m1_wall": ((60, 170, 80), 0.006),
    "m2": ((210, 60, 60), 0.012),
    "m2p": ((150, 60, 200), 0.012),
    "m2_force": ((40, 160, 160), 0.012),
    "m2p_force": ((20, 120, 140), 0.012),
    "ideal": ((120, 60, 20), 0.008),
    "m4_dropped": ((140, 140, 140), 0.008),
    "m0": ((120, 60, 20), 0.012),
    "kept": ((20, 90, 200), 0.014),
    "truth": ((230, 30, 180), 0.008),
}
D1_COLOR, M1_COLOR, FORCE_COLOR = (230, 180, 40), (230, 120, 40), (40, 160, 160)
PROBE_COLORS = {"kept": (20, 90, 200), "emptied": (210, 60, 60), "not used": (150, 150, 150)}
# layers that hide by default (blueprint overrides in ``RerunLog``)
HIDDEN = ("map/sweep/free", "map/sweep/footprints", "map/sweep/m4_dropped")
TRUTH_COLOR = (230, 30, 180)


def place(pose: list[float], pts: Any) -> np.ndarray:
    """Points (n, 2) of a node or root frame in the map frame, through its pose (x, y, angle)."""
    x, y, a = pose
    c, s = np.cos(a), np.sin(a)
    p = np.asarray(pts, float).reshape(-1, 2)
    return np.column_stack([x + c * p[:, 0] - s * p[:, 1], y + s * p[:, 0] + c * p[:, 1]])


def _arm_strip(joints: list, length: float) -> np.ndarray:
    j = np.array(joints, float)
    tip = j[-1, :2] + length * np.array([np.cos(j[-1, 2]), np.sin(j[-1, 2])])
    return np.vstack([j[:, :2], tip])


def _points(path: str, pts: list, pose: list[float], layer: str, clear: bool) -> None:
    pts = [p for p in pts if len(p)]
    if pts:
        color, radius = POINTS[layer]
        rr.log(path, rr.Points2D(place(pose, np.vstack(pts)), colors=color, radii=radius))
    elif clear:
        rr.log(path, rr.Clear(recursive=False))


def probe_result(pr: dict) -> str:
    """``kept``, ``emptied`` (used, no candidate left) or ``not used``."""
    if not pr.get("used"):
        return "not used"
    return "kept" if pr.get("points") is not None and len(pr["points"]) else "emptied"


def probe_label(pr: dict) -> str:
    n = len(pr["points"]) if pr.get("points") is not None else 0
    new = ", new contact" if pr.get("new_contact") else ""
    return f"{pr['kind']}: {probe_result(pr)} ({n}){new}, {pr.get('frames', 0)} frames"


def end_label(e: C.EndContacts) -> str:
    arm = "front" if e.face else "back"
    if not e.detected:
        return f"{arm} {e.outcome}: no D1"
    kind = "pair" if len(e.pair) else "single" if len(e.single) else "none"
    force = " +force" if e.with_force else ""
    return f"{arm} {e.outcome}: D1, M1 link {e.link}, {kind}{force}"


def node_layers(node: Any, pose: list[float], params: Any = None) -> None:
    """``log_node`` for a live ``LocalNode``: its stores and its occupancy map's free pixels."""
    free = node.grid.points(node.maps.occ)
    log_node(
        node.nodeID,
        pose,
        node.evidence,
        node.truth,
        params,
        free=(free, node.grid.pixel_size / 2) if len(free) else None,
    )


def log_node(
    k: int,
    pose: list[float],
    ev: Evidence,
    truth: Truth | None = None,
    params: Any = None,
    free: tuple[np.ndarray, float] | None = None,
) -> None:
    """The layers of node ``k`` at its map pose from its stores (``darkmapper.evidence``):

    - evidence: ``map/sweep/free`` (``free``: node-frame points and their radius; without it
      the footprint quads, ``map/sweep/footprints``), a ``map/sweep/<method>`` per sensor
      method, ``map/simulated/<method>`` per method that reads the simulator (``ideal``),
      ``map/probe/<kind>/kept`` per probe kind and, with the arm's ``params``, the layers drawn
      from the ends table: ``d1``, ``m1_link``, ``mount_force`` and ``map/probe/<kind>/config``;
    - truth: ``map/truth/contacts`` (the true wall contacts at the ends, placed through the
      node's true frame and then its map pose, so they overlay the evidence) and
      ``world/truth/contacts`` (the same in the world frame)."""
    if free is not None:
        pts, radius = free
        rr.log(
            f"map/sweep/free/node{k}",
            rr.Points2D(place(pose, pts), radii=radius, colors=FREE_COLOR),
        )
    elif ev.rows("footprints"):
        quads = ev.table("footprints")["quad_node"]
        strips = [place(pose, np.vstack([q, q[:1]])) for q in quads]
        rr.log(
            f"map/sweep/footprints/node{k}",
            rr.LineStrips2D(strips, colors=FREE_COLOR, radii=0.001),
        )
    for method in ev.methods():
        if method.startswith("probe_"):
            path, layer = f"map/probe/{method[len('probe_') :]}/kept/node{k}", "kept"
        elif METHODS[method].source == "simulator":
            path, layer = f"map/simulated/{method}/node{k}", method
        else:
            path, layer = f"map/sweep/{method}/node{k}", method
        _points(path, [ev.points(method)], pose, layer, False)
    if params is not None and ev.rows("ends"):
        _end_layers(ev.table("ends"), params, lambda layer: f"map/sweep/{layer}/node{k}", pose)
        _probe_configs(ev.table("ends"), params, k, pose)
    if truth is not None and truth.rows("contacts") and truth.rows("sweeps"):
        c = truth.table("contacts")
        world = c["xy_world"][c["end"] >= 0]
        if len(world):
            rr.log(
                f"world/truth/contacts/node{k}",
                rr.Points2D(world, colors=TRUTH_COLOR, radii=0.008),
            )
            node = _unplace(list(truth.table("sweeps")["root_world"][0]), world)
            _points(f"map/truth/contacts/node{k}", [node], pose, "truth", False)


def _unplace(pose: list[float], pts: np.ndarray) -> np.ndarray:
    """Points in the frame at ``pose``; the inverse of ``place``."""
    x, y, a = pose
    c, s = np.cos(a), np.sin(a)
    d = np.asarray(pts, float).reshape(-1, 2) - [x, y]
    return np.column_stack([c * d[:, 0] + s * d[:, 1], -s * d[:, 0] + c * d[:, 1]])


def log_run(run_dir: str | Path) -> int:
    """Log the stores a run saved (``node<k>_evidence.npz`` and ``node<k>_truth.npz``) with
    ``log_node``, each node at its estimated pose when its sweep started (``sweeps`` column
    ``pose_map``; the mapper may have moved it since), with the arm's geometry from
    ``sim_params.json`` when there is one. Returns the number of nodes."""
    run = Path(run_dir)
    params = None
    if (run / "sim_params.json").exists():
        params = SimpleNamespace(**json.loads((run / "sim_params.json").read_text()))
    files = sorted(run.glob("node*_evidence.npz"))
    for f in files:
        k = int(f.name[len("node") : -len("_evidence.npz")])
        ev = Evidence.load(f)
        t = run / f"node{k:04d}_truth.npz"
        truth = Truth.load(t) if t.exists() else None
        pose = list(ev.table("sweeps")["pose_map"][0])
        log_node(k, pose, ev, truth, params)
    return len(files)


def _joints(params: Any, angles: np.ndarray, face: bool) -> list:
    return C.links(C.arm_geometry(params), angles, face)


def _end_layers(t: dict, params: Any, path: Any, pose: list[float]) -> None:
    """``d1``, ``m1_link`` and ``mount_force`` of the detected ends of an ends table."""
    length, r = params.link_length, params.base_radius
    strips, links, origins, vectors = [], [], [], []
    for i in np.flatnonzero(t["detected"]):
        root = list(t["root_node"][i])
        joints = _joints(params, t["angles"][i], bool(t["face"][i]))
        strips.append(place(pose, place(root, _arm_strip(joints, length))))
        if t["link"][i] >= 0:
            x, y, h = joints[t["link"][i]]
            seg = np.array([[x, y], [x + length * np.cos(h), y + length * np.sin(h)]])
            links.append(place(pose, place(root, seg)))
        if not np.isnan(t["force_end"][i]).any():
            origins.append(place(root, [[-r if t["face"][i] else r, 0.0]])[0])
            vectors.append(place([0.0, 0.0, root[2]], FORCE_SCALE * t["force_end"][i][None])[0])
    if strips:
        rr.log(path("d1"), rr.LineStrips2D(strips, colors=D1_COLOR, radii=0.003))
    if links:
        rr.log(path("m1_link"), rr.LineStrips2D(links, colors=M1_COLOR, radii=0.012))
    if origins:
        rr.log(
            path("mount_force"),
            rr.Arrows2D(
                origins=place(pose, np.array(origins)),
                vectors=place([0.0, 0.0, pose[2]], np.array(vectors)),
                colors=FORCE_COLOR,
            ),
        )


def _probe_configs(t: dict, params: Any, k: int, pose: list[float]) -> None:
    """``map/probe/<kind>/config``: the arm at each probe configuration, by result."""
    for kind in sorted(set(t["probe"]) - {""}):
        strips, colors, labels = [], [], []
        for i in np.flatnonzero(t["probe"] == kind):
            root, rel = list(t["root_node"][i]), list(t["probe_root_end"][i])
            joints = _joints(params, t["probe_angles"][i], bool(t["face"][i]))
            strip = place(root, place(rel, _arm_strip(joints, params.link_length)))
            strips.append(place(pose, strip))
            result = "kept" if t["probe_used"][i] else "not used"
            colors.append(PROBE_COLORS[result])
            labels.append(f"{kind}: {result}, {t['probe_frames'][i]} frames")
        rr.log(
            f"map/probe/{kind}/config/node{k}",
            rr.LineStrips2D(strips, colors=colors, radii=0.004, labels=labels),
        )


class ContactLog:
    """Logs ``map/live`` and ``sensors/mount_force`` for an arm navigator (``navigator.ends``,
    ``navigator.arm``)."""

    def __init__(self, navigator: Any):
        self.nav = navigator
        self.arm = navigator.arm
        self.p = navigator.arm.params
        self.seen = 0  # entries of navigator.ends logged
        self.last: dict | None = None  # the latest detected end, until its probe is logged

    def update(self) -> None:
        """Log the ends that happened since the last call, and the latest end's probe when it
        finishes (a probe runs before the sweep's next target, so only the latest end can be
        waiting for one)."""
        last = self.last
        if last is not None and "probe" in last["ev"]:
            self.last = None
            self._probe(last["ev"]["probe"], last["face"], last["root"])
        ends = self.nav.ends
        for entry in ends[self.seen :]:
            e = entry["end"]
            if e is None:
                continue
            self._live(e, entry["root"])
            rr.log(
                "map/live/d1",
                rr.LineStrips2D(
                    [place(entry["root"], _arm_strip(e.joints, self.p.link_length))],
                    colors=D1_COLOR if e.detected else (150, 150, 150),
                    radii=0.004,
                    labels=[end_label(e)],
                    show_labels=True,
                ),
            )
            for part in ("config", "kept"):
                rr.log(f"map/live/probe_{part}", rr.Clear(recursive=False))
            self.last = entry if e.detected else None
        self.seen = len(ends)

    def sensors(self) -> None:
        """The mount force readings, when the robot has the sensors."""
        f = self.arm.mount_force()
        if f is None:
            return
        for k, name in enumerate(("front_x", "front_y", "back_x", "back_y")):
            rr.log(f"sensors/mount_force/{name}", rr.Scalars(float(f[k])))

    def _live(self, e: C.EndContacts, root: list[float]) -> None:
        """The point layers, M1's link and the mount force of one end, at its root pose; layers
        it has nothing for are cleared."""
        det = e.detected
        fit = "_force" if e.with_force else ""
        layers = dict.fromkeys(("m1_wall", "m2", "m2p", "m2_force", "m2p_force", "m4_dropped"), [])
        if det:
            layers |= {
                "m1_wall": [e.wall],
                f"m2{fit}": [e.single],
                f"m2p{fit}": [e.pair],
                "m4_dropped": [e.dropped],
            }
        for layer, pts in layers.items():
            _points(f"map/live/{layer}", pts, root, layer, True)
        length = self.p.link_length
        if det and e.link is not None:
            x, y, h = e.joints[e.link]
            seg = np.array([[x, y], [x + length * np.cos(h), y + length * np.sin(h)]])
            rr.log(
                "map/live/m1_link",
                rr.LineStrips2D([place(root, seg)], colors=M1_COLOR, radii=0.012),
            )
        else:
            rr.log("map/live/m1_link", rr.Clear(recursive=False))
        if det and e.force is not None:
            r = self.p.base_radius
            rr.log(
                "map/live/mount_force",
                rr.Arrows2D(
                    origins=place(root, [[-r if e.face else r, 0.0]]),
                    vectors=place([0.0, 0.0, root[2]], FORCE_SCALE * e.force[None]),
                    colors=FORCE_COLOR,
                ),
            )
        else:
            rr.log("map/live/mount_force", rr.Clear(recursive=False))

    def _probe(self, pr: dict, face: bool, root: list[float]) -> None:
        """``map/live/probe_config`` and ``probe_kept`` of a finished probe."""
        if "angles" not in pr:
            return
        joints = C.links(C.arm_geometry(self.p), np.asarray(pr["angles"]), face)
        strip = place(root, place(pr["rel"], _arm_strip(joints, self.p.link_length)))
        rr.log(
            "map/live/probe_config",
            rr.LineStrips2D(
                [strip],
                colors=PROBE_COLORS[probe_result(pr)],
                radii=0.004,
                labels=[probe_label(pr)],
                show_labels=True,
            ),
        )
        kept = [pr["points"]] if probe_result(pr) == "kept" else []
        _points("map/live/probe_kept", kept, root, "kept", True)
