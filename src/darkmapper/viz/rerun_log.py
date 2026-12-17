"""rerun.io logging of a run.

``world/`` holds ground truth (walls, actual posture), the evaluation channel. ``map/`` holds
what the robot knows, in the map frame (estimated posture, node poses, paths, particles and,
per node, the alpha hull and medial axis), which is anchored at the insertion pose and does not
equal the world frame. ``tree/`` holds the exploration tree (``darkmapper.explore``): a
graph of its nodes coloured by status and its text (``py_trees.display.unicode_tree``), logged
at every frame where a node's status changes. ``tree/inspect`` is the inspector
(``darkmapper.viz.tree_info.markdown``): the running skills with a ``pycharm://`` link to their
source, their state and the generators they are suspended in with their locals, logged at
every tree change and, with ``--control``, at every frame where the run waits. ``sim/``
holds the MuJoCo scene in 3D (``darkmapper.viz.rerun_sim``), ground truth like ``world/``,
every ``SIM_EVERY`` frames.

Robot configuration and poses, every ``every`` frames: ``world/robot`` (the footprint quads, base
and links, at the true root pose) and ``world/pose`` (the true root pose); ``map/robot`` at the
estimated root pose, ``map/pose`` and, for the arm robots, ``map/pose/odom`` (the raw
odometry). An arrow points along the root's x axis (for the arms, toward the back arm).

Per node, in the map frame: ``node<k>/free``, the free space of its sweeps (the free pixels
of its occupancy image), and for the arm robots ``node<k>/contacts/``, the contact methods
(``darkmapper.robots.arm.contacts``) on each target end of its sweeps: ``detected`` (the swept
arm at each end D1 detects, the M1 link drawn thick), ``m1`` (M1+ wall hypotheses: the surface of
M1's link and the next, outside the free space), ``m2`` (single-contact candidates), ``m2p``
(two-contact candidates where M2 has none) and ``m4_dropped`` (candidates inside the free
space, which M4 removes); with the mount force sensor, ``mount_force`` (the wall force on the
arm at its mount, an arrow of ``FORCE_SCALE`` m per N); with probes (``robots.arm.probes``),
``probe_config`` (the arm at each probe configuration) and ``probed`` (the candidates a probe
kept). ``servo/<joint>`` plots each arm joint's external torque (minus the
effort reading) every ``SIM_EVERY`` frames, with D1's threshold as ``servo/d1``.
"""

from __future__ import annotations

import contextlib
import logging
import shutil
import socket
import sys
import time
from pathlib import Path
from typing import Any
from urllib.parse import quote

import numpy as np
import py_trees
import rerun as rr
import rerun.blueprint as rrb
import rerun_bindings
from py_trees.common import Status

from darkmapper.viz import tree_info

logger = logging.getLogger(__name__)

SIM_EVERY = 4  # frames between 3D scene logs, as --record (15 per simulated second)


def free_port() -> int:
    """A TCP port nothing listens on now."""
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


STATUS_COLORS = {
    Status.RUNNING: (230, 180, 40),
    Status.SUCCESS: (60, 170, 80),
    Status.FAILURE: (210, 60, 60),
    Status.INVALID: (150, 150, 150),
}


def blueprint(scene: Any = None) -> rrb.Blueprint:
    """The layout: the 3D scene following the robot and the 2D map on the left, the tree on the
    right. Each view has its own origin, so 2D entities stay out of the 3D view."""
    eye = None
    if scene is not None:
        # above and behind the robot's start, looking down at it, so the walls do not hide it
        o = scene.origin()
        eye = rrb.EyeControls3D(
            kind=rrb.Eye3DKind.Orbital,
            position=o + np.array([0.0, -2.0, 3.0]),
            look_target=o,
            eye_up=[0.0, 0.0, 1.0],
            # its size sets the eye's distance (rerun_sim.VIEW)
            tracking_entity="/sim/robot/view",
        )
    return rrb.Blueprint(
        rrb.Horizontal(
            rrb.Vertical(
                rrb.Spatial3DView(origin="/sim", name="Robot (3D)", eye_controls=eye),
                rrb.Spatial2DView(
                    origin="/", contents=["+ /world/**", "+ /map/**"], name="Map (2D)"
                ),
                row_shares=[3, 2],
            ),
            rrb.Vertical(
                rrb.GraphView(origin="/tree/graph", name="Exploration tree"),
                rrb.Tabs(
                    rrb.TextDocumentView(origin="/tree/inspect", name="Inspector"),
                    rrb.TextDocumentView(origin="/tree/text", name="Tree status"),
                    rrb.TimeSeriesView(origin="/servo", name="Joint torques"),
                ),
            ),
            column_shares=[3, 2],
        ),
    )


def tree_graph(root: Any) -> dict[str, list]:
    """The nodes of a ``py_trees`` tree, depth first, laid out as ``unicode_tree`` prints them
    (x the depth, y the row): ``ids`` (the child indices from the root), ``labels``,
    ``statuses``, ``positions`` and the parent-child ``edges``."""
    g: dict[str, list] = {k: [] for k in ("ids", "labels", "statuses", "positions", "edges")}
    for row, (nid, depth, node) in enumerate(tree_info.nodes(root), start=1):
        g["ids"].append(nid)
        g["labels"].append(node.name)
        g["statuses"].append(node.status)
        g["positions"].append((depth * 120.0, row * 30.0))
        if "/" in nid:
            g["edges"].append((nid.rsplit("/", 1)[0], nid))
    return g


FREE_COLOR = (170, 210, 240)
FORCE_SCALE = 0.02  # m of arrow per N of mount force
# (entity, EndContacts field, colour, radius)
CONTACT_LAYERS = (
    ("m1", "wall", (60, 170, 80), 0.006),
    ("m2", "single", (210, 60, 60), 0.012),
    ("m2p", "pair", (150, 60, 200), 0.012),
    ("m4_dropped", "dropped", (140, 140, 140), 0.008),
)


def _place(pose: list[float], pts: np.ndarray) -> np.ndarray:
    """Points (n, 2) of a node frame in the map frame, through the node's pose (x, y, angle)."""
    x, y, a = pose
    c, s = np.cos(a), np.sin(a)
    p = np.asarray(pts, float)[:, :2]
    return np.column_stack([x + c * p[:, 0] - s * p[:, 1], y + s * p[:, 0] + c * p[:, 1]])


class RerunLog:
    """Visualizer with the ``update``/``close`` interface of ``LiveViewer``. ``target`` is
    "spawn" (open the rerun viewer), "web" (serve the rerun web viewer, its address in
    ``web_url``) or a path to write an ``.rrd`` recording."""

    def __init__(
        self, navigator: Any, walls: list, target: str, every: int = 30, hold: bool = False
    ):
        """``navigator.body`` is a ``darkmapper.robot.Body``, ``navigator.truth`` its
        ``darkmapper.robot.GroundTruth``. ``hold``: with "web", ``close`` keeps the viewer up
        until Ctrl-C (the control page holds it instead when there is one)."""
        self.nav = navigator
        self.every = every
        self.frame = 0
        self.logged_nodes = -1
        self.logged_tree: tuple | None = None
        self.inspected = -1  # the frame of the last tree/inspect
        self.contacts: dict[int, tuple[int, list]] = {}  # node id: (events seen, EndContacts)
        arm = getattr(navigator, "arm", None)
        arm_cfg = getattr(navigator, "arm_cfg", None)
        self.arm = arm if hasattr(arm, "arm_efforts") else None
        self.d1 = arm_cfg.actuator.contact_d1 if arm_cfg is not None else 0.0
        self.contact_params: Any = None
        if arm_cfg is not None:
            from darkmapper.robots.arm.contacts import contact_params

            self.contact_params = contact_params(arm_cfg)
        self.web = target == "web"
        self.hold = hold
        if rerun_bindings.analytics_allowed():
            # the SDK and the desktop viewer read the machine's setting; there is no switch in code
            logger.warning(
                "rerun analytics is on for this machine; turn it off with "
                "`.venv/bin/rerun analytics disable`"
            )
        rr.init("darkmapper")
        if target == "spawn":
            # the viewer installed with rerun-sdk is next to the interpreter, which is not on
            # PATH when the venv's darkmapper runs without the venv activated
            here = Path(sys.executable).with_name("rerun")
            rr.spawn(
                executable_path=shutil.which("rerun") or (str(here) if here.exists() else None)
            )
        elif target == "web":
            # free ports, not rerun's defaults: a desktop viewer from another run listens on
            # 9876, and serve_grpc does not fail when the port is taken, so the web viewer
            # would show that viewer's recordings
            grpc = rr.serve_grpc(grpc_port=free_port())
            web = free_port()
            rr.serve_web_viewer(web_port=web, open_browser=False, connect_to=grpc)
            # analytics=off: the web viewer does not read the machine's analytics setting
            self.web_url = f"http://127.0.0.1:{web}/?url={quote(grpc, safe='')}&analytics=off"
        else:
            rr.save(target)
        sim: Any = getattr(navigator, "sim", None)
        self.scene = None
        if sim is not None and hasattr(sim, "model") and hasattr(sim, "data"):
            from darkmapper.viz.rerun_sim import SimScene

            bodies = getattr(sim, "_bodies", None)
            track = int(bodies[getattr(navigator, "camera_body", 0)]) if bodies is not None else 1
            self.scene = SimScene(sim.model, sim.data, track)
        rr.send_blueprint(blueprint(self.scene))
        strips = [np.asarray(w, float)[:, :2] for w in walls]
        rr.log("world/walls", rr.LineStrips2D(strips, colors=[90, 90, 90]), static=True)

    def update(self, errors: np.ndarray | None = None) -> None:
        self.frame += 1
        self._log_tree()
        if self.frame % SIM_EVERY == 0:
            rr.set_time("frame", sequence=self.frame)
            if self.scene is not None:
                self.scene.log()
            if self.arm is not None:
                self._log_torques()
        if self.frame % self.every:
            return
        rr.set_time("frame", sequence=self.frame)
        truth = self.nav.truth
        body = self.nav.body
        rr.log("world/posture", rr.LineStrips2D([truth.posture()], colors=[40, 120, 220]))
        poses = [("world", truth.root_pose(), (40, 120, 220))]
        est = body.est_posture()
        if est is not None:  # the snake has no estimate before its estimator starts
            rr.log("map/posture", rr.LineStrips2D([est], colors=[220, 120, 40]))
            poses.append(("map", body.est_root_pose(), (220, 120, 40)))
        for frame, root, color in poses:
            quads = [np.vstack([pc.quad, pc.quad[:1]]) for pc in body.footprint(root)]
            rr.log(f"{frame}/robot", rr.LineStrips2D(quads, colors=color, radii=0.004))
        poses = [(f"{frame}/pose", root, color) for frame, root, color in poses]
        if hasattr(body, "odometry_root"):
            poses.append(("map/pose/odom", body.odometry_root(), (150, 90, 200)))
        for path, (x, y, a), color in poses:
            rr.log(
                path,
                rr.Arrows2D(
                    origins=[[x, y]], vectors=[[0.2 * np.cos(a), 0.2 * np.sin(a)]], colors=color
                ),
            )
        mapper = getattr(self.nav, "mapGraph", None)
        if mapper is not None and mapper.numNodes != self.logged_nodes:
            self.logged_nodes = mapper.numNodes
            self._log_map(mapper)

    def _log_torques(self) -> None:
        """Each arm joint's external torque, minus its effort reading, and D1's threshold."""
        assert self.arm is not None
        for name, tau in zip(self.arm.joint_names(), -self.arm.arm_efforts(), strict=True):
            rr.log(f"servo/{name}", rr.Scalars(float(tau)))
        rr.log("servo/d1", rr.Scalars(self.d1))

    def _log_tree(self) -> None:
        root = getattr(self.nav, "tree", None)
        if root is None:
            return
        g = tree_graph(root)
        key = (tuple(g["ids"]), tuple(g["labels"]), tuple(g["statuses"]))
        if key == self.logged_tree:
            return
        self.logged_tree = key
        rr.set_time("frame", sequence=self.frame)
        colors = [STATUS_COLORS[s] for s in g["statuses"]]
        rr.log(
            "tree/graph",
            rr.GraphNodes(
                g["ids"],
                labels=g["labels"],
                colors=colors,
                positions=g["positions"],
                show_labels=True,
            ),
        )
        rr.log("tree/graph", rr.GraphEdges(g["edges"], graph_type="directed"))
        rr.log("tree/text", rr.TextDocument(py_trees.display.unicode_tree(root, show_status=True)))
        self.inspect()

    def inspect(self) -> None:
        """Log the tree inspector (``tree/inspect``, ``tree_info.markdown``) at this frame, once:
        at every tree change, and from ``Control`` at each frame where the run waits."""
        root = getattr(self.nav, "tree", None)
        if root is None or self.inspected == self.frame:
            return
        self.inspected = self.frame
        rr.set_time("frame", sequence=self.frame)
        text = tree_info.markdown(tree_info.tree(root), self.frame)
        rr.log("tree/inspect", rr.TextDocument(text, media_type=rr.MediaType.MARKDOWN))

    def _log_map(self, mapper: Any) -> None:
        bayes = mapper.mapAlgorithm
        pose_data = bayes.poseData
        hyp = bayes.mapState
        h = f"map/h{hyp.hypothesisID}"
        ids = sorted(hyp.nodePoses)
        poses = np.array([hyp.nodePoses[k] for k in ids], float).reshape(-1, 3)
        rr.log(f"{h}/nodes", rr.Points2D(poses[:, :2], labels=[str(k) for k in ids]))
        paths = [np.asarray(p, float) for p in hyp.paths.values() if len(p)]
        rr.log(f"{h}/paths", rr.LineStrips2D(paths))
        particles = hyp.poseParticles["snapshots2"][0]
        if particles:
            pts = np.array([p.pose0[:2] for p in particles], float)
            rr.log(f"{h}/particles", rr.Points2D(pts, radii=0.03))
        for k in ids:
            # hull and medial axis are in the node's GPAC frame; place them with the node pose
            for name, pts in (
                ("hull", getattr(pose_data.nodes.get(k), "aHull", None)),
                ("medial", getattr(pose_data.nodes.get(k), "medialAxis", None)),
            ):
                if pts is None or not len(pts):
                    continue
                rr.log(f"{h}/node{k}/{name}", rr.LineStrips2D([_place(hyp.nodePoses[k], pts)]))
        for node in getattr(mapper, "localNodes", []):
            k = node.nodeID
            if k not in hyp.nodePoses:
                continue
            pose = hyp.nodePoses[k]
            free = node.grid.points(node.maps.occ)
            if len(free):
                rr.log(
                    f"{h}/node{k}/free",
                    rr.Points2D(
                        _place(pose, free), radii=node.grid.pixel_size / 2, colors=FREE_COLOR
                    ),
                )
            if self.arm is not None:
                self._log_contacts(f"{h}/node{k}/contacts", node, pose)

    def _log_contacts(self, path: str, node: Any, pose: list[float]) -> None:
        """The contact methods on the node's target ends (``contacts.end_contacts``), computed
        once per new end; placed in the map at the node's current pose."""
        from darkmapper.robots.arm.contacts import end_contacts, outside_free

        seen, ends = self.contacts.get(node.nodeID, (0, []))
        if seen < len(node.events):
            assert self.arm is not None
            cp = self.contact_params
            p = self.arm.params

            def free(pts: np.ndarray) -> np.ndarray:
                return outside_free(pts, node.maps.occ, node.grid)

            ends = ends + [end_contacts(ev, node.faceDir, p, cp, free) for ev in node.events[seen:]]
            self.contacts[node.nodeID] = (len(node.events), ends)
        det = [e for e in ends if e.detected]
        if not det:
            return
        length = self.arm.params.link_length if self.arm is not None else 0.0
        strips, thick = [], []
        for e in det:
            j = np.array(e.joints, float)
            tip = j[-1, :2] + length * np.array([np.cos(j[-1, 2]), np.sin(j[-1, 2])])
            strips.append(_place(pose, np.vstack([j[:, :2], tip])))
            if e.link is not None:
                a = j[e.link]
                end = a[:2] + length * np.array([np.cos(a[2]), np.sin(a[2])])
                thick.append(_place(pose, np.vstack([a[:2], end])))
        rr.log(f"{path}/detected", rr.LineStrips2D(strips, colors=(230, 180, 40), radii=0.003))
        rr.log(
            f"{path}/detected/m1_link", rr.LineStrips2D(thick, colors=(230, 120, 40), radii=0.012)
        )
        for name, attr, color, radius in CONTACT_LAYERS:
            pts = [getattr(e, attr) for e in det if len(getattr(e, attr))]
            if pts:
                rr.log(
                    f"{path}/{name}",
                    rr.Points2D(_place(pose, np.vstack(pts)), colors=color, radii=radius),
                )
        self._log_probes(path, node.events, ends, pose)

    def _log_probes(self, path: str, events: list, ends: list, pose: list[float]) -> None:
        """Per detected end: the mount force (an arrow from the arm's mount, ``FORCE_SCALE`` m
        per N) and, after a probe (``robots.arm.probes``), the arm at the probe configuration
        and the candidates the probe kept."""
        from darkmapper.robots.arm.contacts import arm_geometry, links

        assert self.arm is not None
        p = self.arm.params
        origins, vectors, configs, probed = [], [], [], []
        for ev, e in zip(events, ends, strict=True):
            if not e.detected:
                continue
            if e.force is not None:
                origins.append([-p.base_radius if e.face else p.base_radius, 0.0])
                vectors.append(FORCE_SCALE * e.force)
            pr = ev.get("probe")
            if not pr:
                continue
            if pr.get("points") is not None and len(pr["points"]):
                probed.append(pr["points"])
            if "angles" in pr:
                j = np.array(links(arm_geometry(p), pr["angles"], e.face), float)
                tip = j[-1, :2] + p.link_length * np.array([np.cos(j[-1, 2]), np.sin(j[-1, 2])])
                configs.append(_place(pose, _place(pr["rel"], np.vstack([j[:, :2], tip]))))
        if origins:
            turn = [0.0, 0.0, pose[2]]
            rr.log(
                f"{path}/mount_force",
                rr.Arrows2D(
                    origins=_place(pose, np.array(origins)),
                    vectors=_place(turn, np.array(vectors)),
                    colors=(40, 160, 160),
                ),
            )
        if configs:
            rr.log(
                f"{path}/probe_config", rr.LineStrips2D(configs, colors=(60, 120, 220), radii=0.004)
            )
        if probed:
            rr.log(
                f"{path}/probed",
                rr.Points2D(_place(pose, np.vstack(probed)), colors=(20, 90, 200), radii=0.014),
            )

    def close(self) -> None:
        # the navigator ends the run right after its last node, before the next update
        mapper = getattr(self.nav, "mapGraph", None)
        if mapper is not None:
            rr.set_time("frame", sequence=self.frame)
            self._log_map(mapper)
        if not self.web:
            rr.disconnect()
            return
        # the web viewer's servers end with the process: keep it up to look at the final state
        rec = rr.get_global_data_recording()
        if rec is not None:
            rec.flush(timeout_sec=5.0)
        if self.hold and not isinstance(sys.exc_info()[1], KeyboardInterrupt):
            logger.info("run ended; %s stays up until Ctrl-C", self.web_url)
            with contextlib.suppress(KeyboardInterrupt):
                while True:
                    time.sleep(0.2)
