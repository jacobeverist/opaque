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

Per node, in the map frame: ``map/h0/node<k>/hull`` and ``medial``. The contact layers, free
space and the mapper's obstacles are grouped by behavior and layer under ``map/sweep``,
``map/probe`` and ``map/live`` (``darkmapper.viz.rerun_contacts``), so one click in the
viewer's entity tree toggles a layer for every node. ``servo/<joint>`` plots each arm joint's
external torque (minus the effort reading) every ``SIM_EVERY`` frames, with D1's threshold as
``servo/d1``; ``sensors/mount_force`` the mount force readings.

The layout (``blueprint``): the 3D scene, and 2D tabs on the same map frame: "Map" (ground
truth and the mapper's state: nodes, paths, particles, hulls, medial axes, the robot and its
poses) and a contact tab per behavior (``CONTACT_TABS``: Free, Sweep, Probes, Live, Truth),
each with the walls and the robot, ``rerun_contacts.HIDDEN`` hidden until shown in the entity
tree.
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

from darkmapper.mapping.map_user import PIXELSIZE
from darkmapper.perception.local_maps import Grid, fill_quad
from darkmapper.viz import rerun_cortex, tree_info
from darkmapper.viz.rerun_contacts import (
    FREE_COLOR,
    HIDDEN,
    ContactLog,
    log_run,
    node_layers,
    place,
)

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


def blueprint(scene: Any = None, follow: bool = True, cortex: bool = False) -> rrb.Blueprint:
    """The layout: the 3D scene following the robot and the 2D map on the left, the tree on the
    right. Each view has its own origin, so 2D entities stay out of the 3D view. ``follow``: the
    contact tabs follow the robot (``contact_views``). ``cortex``: a tab with the cortex's SDRs
    (``rerun_cortex``) beside the 2D tabs."""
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
                rrb.Tabs(
                    rrb.Spatial2DView(
                        origin="/",
                        contents=[
                            "+ /world/**",
                            "+ /map/**",
                            "- /map/sweep/**",
                            "- /map/probe/**",
                            "- /map/live/**",
                            "- /map/simulated/**",
                            "- /map/truth/**",
                        ],
                        name="Map (2D)",
                    ),
                    *contact_views(follow),
                    *([rerun_cortex.views()] if cortex else []),
                ),
                row_shares=[3, 2],
            ),
            rrb.Vertical(
                rrb.GraphView(origin="/tree/graph", name="Exploration tree"),
                rrb.Tabs(
                    rrb.TextDocumentView(origin="/tree/inspect", name="Inspector"),
                    rrb.TextDocumentView(origin="/tree/text", name="Tree status"),
                    rrb.TimeSeriesView(origin="/servo", name="Joint torques"),
                    rrb.TimeSeriesView(origin="/sensors/mount_force", name="Mount force"),
                ),
            ),
            column_shares=[3, 2],
        ),
    )


# the frame the contact tabs follow, at the estimated root position, and the part of it they show
FOLLOW = "/map/follow"
FOLLOW_BOUNDS = ([-1.6, 1.6], [-1.2, 1.2])
# the free space of the sweep in progress, until its node's free layer replaces it
LIVE_FREE = "map/sweep/free/live"

# contact tabs on the map frame, one per behavior: (name, layers, each included unless it
# starts with "- "); each also shows the walls and the estimated robot
CONTACT_TABS = (
    ("Free", ["/map/sweep/free/**", "/map/sweep/footprints/**"]),
    ("Sweep", ["/map/sweep/**", "- /map/sweep/free/**", "- /map/sweep/footprints/**"]),
    ("Probes", ["/map/probe/**", "/map/sweep/d1/**"]),
    ("Live", ["/map/live/**"]),
    (
        "Truth",
        [
            "/map/truth/**",
            "/map/simulated/**",
            "/map/sweep/m2/**",
            "/map/sweep/m2p/**",
            "/map/sweep/m2_force/**",
            "/map/sweep/m2p_force/**",
        ],
    ),
)


def contact_views(follow: bool = True) -> list[rrb.Spatial2DView]:
    """A 2D view per entry of ``CONTACT_TABS``, the layers of ``rerun_contacts.HIDDEN`` hidden
    until shown with their eye icon. With ``follow`` each view's origin is ``FOLLOW``, a frame
    at the estimated root position (``RerunLog`` logs its translation), so the robot stays in the
    middle of the view, within ``FOLLOW_BOUNDS`` of it; the map keeps its orientation."""
    bounds = rrb.VisualBounds2D(x_range=FOLLOW_BOUNDS[0], y_range=FOLLOW_BOUNDS[1])
    return [
        rrb.Spatial2DView(
            origin=FOLLOW if follow else "/",
            visual_bounds=bounds if follow else None,
            contents=[
                "+ /world/walls",
                "+ /map/robot",
                *(p if p.startswith("- ") else f"+ {p}" for p in layers),
            ],
            overrides={path: rrb.EntityBehavior(visible=False) for path in HIDDEN},
            name=name,
        )
        for name, layers in CONTACT_TABS
    ]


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
        self.logged_stops = 0  # cortex stops logged
        self.logged_samples = 0  # cortex forward-model samples logged
        # the sweep in progress: its footprints filled into a grid around where it started
        self.live: tuple[Grid, np.ndarray, Any] | None = None
        self.logged_tree: tuple | None = None
        self.inspected = -1  # the frame of the last tree/inspect
        arm = getattr(navigator, "arm", None)
        arm_cfg = getattr(navigator, "arm_cfg", None)
        self.arm = arm if hasattr(arm, "arm_efforts") else None
        self.d1 = arm_cfg.actuator.contact_d1 if arm_cfg is not None else 0.0
        has_ends = self.arm is not None and hasattr(navigator, "ends")
        self.contacts = ContactLog(navigator) if has_ends else None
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
        cortex = getattr(getattr(navigator, "cfg", None), "cortex", None)
        rr.send_blueprint(blueprint(self.scene, cortex=bool(cortex and cortex.enabled)))
        strips = [np.asarray(w, float)[:, :2] for w in walls]
        rr.log("world/walls", rr.LineStrips2D(strips, colors=[90, 90, 90]), static=True)

    def update(self, errors: np.ndarray | None = None) -> None:
        self.frame += 1
        self._log_tree()
        self._log_cortex()
        if self.contacts is not None:
            rr.set_time("frame", sequence=self.frame)
            self.contacts.update()
        if self.frame % SIM_EVERY == 0:
            rr.set_time("frame", sequence=self.frame)
            if self.scene is not None:
                self.scene.log()
            if self.arm is not None:
                self._log_torques()
            if self.contacts is not None:
                self.contacts.sensors()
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
            # over the free space and contact points
            rr.log(
                f"{frame}/robot",
                rr.LineStrips2D(quads, colors=color, radii=0.004, draw_order=40.0),
            )
            if frame == "map":
                rr.log(FOLLOW, rr.Transform3D(translation=[root[0], root[1], 0.0]))
                self._live_free(body, root, quads)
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
            # the node's free layer now shows what the live one did
            self.live = None
            rr.log(LIVE_FREE, rr.Clear(recursive=False))

    def _live_free(self, body: Any, root: Any, quads: list[np.ndarray]) -> None:
        """Add the footprint (``quads``, at the estimated root) to the free space of the sweep
        in progress and log its cells (``LIVE_FREE``): nodes' free layers appear only when
        their sweep ends. The footprints of drives between stops are included."""
        # ponytail: refilled and relogged in full every `every` frames, a few thousand cells
        if self.live is None:
            grid = Grid(PIXELSIZE, body.map_size)
            self.live = (grid, grid.blank(0), np.array(root[:2], float))
        grid, image, origin = self.live
        for q in quads:
            fill_quad(image, q[:4] - origin, grid)
        pts = grid.points(image) + origin
        rr.log(LIVE_FREE, rr.Points2D(pts, radii=PIXELSIZE / 2, colors=FREE_COLOR))

    def _log_cortex(self) -> None:
        """Per new stop of the cortex (``darkmapper.cortex``): its view SDRs and scores at this
        frame, and its sweeps' forward-model SDRs at the frames of their samples
        (``rerun_cortex``)."""
        cx = getattr(self.nav, "cortex", None)
        if cx is None or len(cx.stops["surprise"]) == self.logged_stops:
            return
        rr.set_time("frame", sequence=self.frame)
        for k in range(self.logged_stops, len(cx.stops["surprise"])):
            rerun_cortex.log_stop(cx, k)
        self.logged_stops = len(cx.stops["surprise"])
        times = cx.samples["time"]
        arm = getattr(self.nav, "arm", None)
        now, dt = (arm.time, arm.dt) if arm is not None else (0.0, 0.0)
        for i in range(self.logged_samples, len(times)):
            # the frame of the sample: this frame less the control steps since it
            back = round((now - times[i]) / dt) if dt else 0
            rr.set_time("frame", sequence=self.frame - back)
            rerun_cortex.log_sample(cx, i)
        self.logged_samples = len(times)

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
                rr.log(f"{h}/node{k}/{name}", rr.LineStrips2D([place(hyp.nodePoses[k], pts)]))
        for node in getattr(mapper, "localNodes", []):
            if node.nodeID not in hyp.nodePoses:
                continue
            pose = hyp.nodePoses[node.nodeID]
            node_layers(node, pose, None if self.arm is None else self.arm.params)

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


def view_run(run_dir: Path, target: str = "spawn") -> int:
    """Show the evidence and truth stores a run saved (``rerun_contacts.log_run``) with the
    run's walls, in a spawned viewer or written to a ``.rrd`` file. Returns the node count."""
    from darkmapper.config import load, load_walls

    rr.init("darkmapper-evidence")
    if target == "spawn":
        here = Path(sys.executable).with_name("rerun")
        rr.spawn(executable_path=shutil.which("rerun") or (str(here) if here.exists() else None))
    else:
        rr.save(target)
    rr.send_blueprint(blueprint(follow=False))
    cfg_file = Path(run_dir) / "config.toml"
    if cfg_file.exists():
        walls = load_walls(load(cfg_file).map_file)
        strips = [np.asarray(w, float)[:, :2] for w in walls]
        rr.log("world/walls", rr.LineStrips2D(strips, colors=[90, 90, 90]), static=True)
    n = log_run(run_dir)
    logger.info("%d nodes from %s", n, run_dir)
    return n
