"""Contact layers for rerun (``RerunLog``): what the contact methods
(``darkmapper.robots.arm.contacts``), the probes (``darkmapper.robots.arm.probes``) and the
mapper's own evidence find, grouped by the behavior that produced them and then by layer, so
the viewer's entity tree toggles one layer for every node at once.

Accumulated per node, in the map frame at the node's current pose:

- ``map/sweep/free/node<k>``: the free space of the node's sweeps (free pixels of its occupancy
  image), for every robot.
- ``map/sweep/m0/node<k>``: the mapper's obstacle pixels: the legacy stall detector's tip
  obstacles for the arms, the walls the ideal sensor found for the ideal robot.
- ``map/sweep/<layer>/node<k>`` for each target end D1 detects: ``d1`` (the swept arm),
  ``m1_link`` (the link M1 names), ``m1_wall`` (M1+ wall hypotheses), ``m2`` (single-contact
  candidates from the torques), ``m2p`` (two-contact candidates from the torques),
  ``m2_force`` (candidates of the fit with the mount force), ``m4_dropped`` (candidates M4
  removed) and ``mount_force`` (the wall force on the arm at its mount, ``FORCE_SCALE`` m per N).
- ``map/probe/<kind>/config/node<k>``: the arm at each probe configuration of that kind,
  coloured and labelled by the result (kept candidates, emptied, not used), and
  ``map/probe/<kind>/kept/node<k>``: the candidates it kept.

Live, at the frame of each target end, at the estimated root pose then: ``map/live/<layer>``,
the same layers for the latest end only (empty layers cleared), with a label on ``d1`` that
gives the end's outcome, D1, M1 and the answer's kind; ``map/live/probe_config`` and
``map/live/probe_kept`` when its probe finishes. Scrubbing the timeline steps through the ends.

``sensors/mount_force/<front|back>_<x|y>``: the mount force readings over time.

Each end is analysed once, when it happens, with M4 on the footprints its sweep had sampled
until then (the navigator's ``ends``, ``robots.arm.navigator.observe``); the node layers reuse
that analysis.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import rerun as rr

from darkmapper.robots.arm import contacts as C

FORCE_SCALE = 0.02  # m of arrow per N of mount force
FREE_COLOR = (170, 210, 240)
# point layers: (layer, colour, radius)
POINTS = {
    "m1_wall": ((60, 170, 80), 0.006),
    "m2": ((210, 60, 60), 0.012),
    "m2p": ((150, 60, 200), 0.012),
    "m2_force": ((40, 160, 160), 0.012),
    "m4_dropped": ((140, 140, 140), 0.008),
    "m0": ((120, 60, 20), 0.012),
    "kept": ((20, 90, 200), 0.014),
}
D1_COLOR, M1_COLOR, FORCE_COLOR = (230, 180, 40), (230, 120, 40), (40, 160, 160)
PROBE_COLORS = {"kept": (20, 90, 200), "emptied": (210, 60, 60), "not used": (150, 150, 150)}
# layers that hide by default (blueprint overrides in ``RerunLog``)
HIDDEN = ("map/sweep/free", "map/sweep/m4_dropped")


def place(pose: list[float], pts: np.ndarray) -> np.ndarray:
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


def node_maps(node: Any, pose: list[float]) -> None:
    """``map/sweep/free`` and ``map/sweep/m0`` of ``node`` (a ``LocalNode``) at its map pose,
    for every robot."""
    k = node.nodeID
    free = node.grid.points(node.maps.occ)
    if len(free):
        rr.log(
            f"map/sweep/free/node{k}",
            rr.Points2D(place(pose, free), radii=node.grid.pixel_size / 2, colors=FREE_COLOR),
        )
    top = int(node.maps.obstacle.max())
    if top > 0:
        _points(
            f"map/sweep/m0/node{k}", [node.grid.points(node.maps.obstacle, top)], pose, "m0", False
        )


class ContactLog:
    """Logs the layers of the module doc for an arm navigator (``navigator.ends``,
    ``navigator.contact_params``, ``navigator.arm``)."""

    def __init__(self, navigator: Any):
        self.nav = navigator
        self.arm = navigator.arm
        self.p = navigator.arm.params
        self.cp = navigator.contact_params
        self.analysed: dict[int, C.EndContacts] = {}  # id of an end's record: its analysis
        self.seen = 0  # entries of navigator.ends logged
        self.last: dict | None = None  # the latest detected end, until its probe is logged

    def update(self) -> None:
        """Log the ends that happened since the last call, and the latest end's probe when it
        finishes (a probe runs before the sweep's next target, so only the latest end can be
        waiting for one)."""
        last = self.last
        if last is not None and "probe" in last["ev"]:
            self.last = None
            self._probes(
                lambda part, kind: f"map/live/probe_{part}",
                [last["ev"]],
                {id(last["ev"]): last["face"]},
                last["root"],
            )
        ends = self.nav.ends
        for entry in ends[self.seen :]:
            ev = entry["ev"]
            e = C.end_contacts(ev, entry["face"], self.p, self.cp, entry["free"])
            self.analysed[id(ev)] = e
            self._layers(lambda layer: f"map/live/{layer}", [(ev, e)], entry["root"], True)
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

    def node(self, node: Any, pose: list[float]) -> None:
        """The contact layers of ``node`` (a ``LocalNode``) at its map pose."""
        k = node.nodeID
        pairs = [(ev, self.analysed[id(ev)]) for ev in node.events if id(ev) in self.analysed]
        self._layers(lambda layer: f"map/sweep/{layer}/node{k}", pairs, pose, False)
        faces = {id(ev): e.face for ev, e in pairs}
        self._probes(
            lambda part, kind: f"map/probe/{kind}/{part}/node{k}",
            [ev for ev, _ in pairs],
            faces,
            pose,
        )

    def _layers(self, path: Any, pairs: list, pose: list[float], clear: bool) -> None:
        """The sweep layers of the detected ends among ``pairs`` (record, ``EndContacts``)."""
        det = [e for _, e in pairs if e.detected]
        length = self.p.link_length
        torques = [e for e in det if not e.with_force]
        layers = {
            "m1_wall": [e.wall for e in det],
            "m2": [e.single for e in torques],
            "m2p": [e.pair for e in torques],
            "m2_force": [x for e in det if e.with_force for x in (e.single, e.pair)],
            "m4_dropped": [e.dropped for e in det],
        }
        for layer, pts in layers.items():
            _points(path(layer), pts, pose, layer, clear)
        if not clear:  # live, ``update`` logs d1 with its label
            strips = [place(pose, _arm_strip(e.joints, length)) for e in det]
            if strips:
                rr.log(path("d1"), rr.LineStrips2D(strips, colors=D1_COLOR, radii=0.003))
        links = []
        for e in det:
            if e.link is not None:
                x, y, h = e.joints[e.link]
                seg = np.array([[x, y], [x + length * np.cos(h), y + length * np.sin(h)]])
                links.append(place(pose, seg))
        if links:
            rr.log(path("m1_link"), rr.LineStrips2D(links, colors=M1_COLOR, radii=0.012))
        elif clear:
            rr.log(path("m1_link"), rr.Clear(recursive=False))
        forced = [e for e in det if e.force is not None]
        if forced:
            r = self.p.base_radius
            origins = np.array([[-r if e.face else r, 0.0] for e in forced])
            vectors = np.array([FORCE_SCALE * e.force for e in forced])
            rr.log(
                path("mount_force"),
                rr.Arrows2D(
                    origins=place(pose, origins),
                    vectors=place([0.0, 0.0, pose[2]], vectors),
                    colors=FORCE_COLOR,
                ),
            )
        elif clear:
            rr.log(path("mount_force"), rr.Clear(recursive=False))

    def _probes(self, path: Any, events: list, faces: dict, pose: list[float]) -> None:
        """Probe configurations and kept candidates of the records among ``events``."""
        by_kind: dict[str, list[tuple[dict, bool]]] = {}
        for ev in events:
            pr = ev.get("probe")
            if pr is not None and "angles" in pr:
                by_kind.setdefault(pr["kind"], []).append((pr, faces[id(ev)]))
        for kind, probes in by_kind.items():
            strips, colors, labels, kept = [], [], [], []
            for pr, face in probes:
                joints = C.links(C.arm_geometry(self.p), np.asarray(pr["angles"]), face)
                strip = _arm_strip(joints, self.p.link_length)
                strips.append(place(pose, place(pr["rel"], strip)))
                colors.append(PROBE_COLORS[probe_result(pr)])
                labels.append(probe_label(pr))
                if probe_result(pr) == "kept":
                    kept.append(pr["points"])
            rr.log(
                path("config", kind),
                rr.LineStrips2D(
                    strips, colors=colors, radii=0.004, labels=labels, show_labels=len(strips) == 1
                ),
            )
            _points(path("kept", kind), kept, pose, "kept", True)
