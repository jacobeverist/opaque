"""rerun.io logging of a run.

``world/`` holds ground truth (walls, actual posture), the evaluation channel. ``map/`` holds
what the robot knows, in the map frame (estimated posture, node poses, paths, particles and,
per node, the alpha hull and medial axis), which is anchored at the insertion pose and does not
equal the world frame. ``tree/`` holds the exploration tree (``darkmapper.explore``): a
graph of its nodes coloured by status and its text (``py_trees.display.unicode_tree``), logged
at every frame where a node's status changes. Each graph node also carries its kind, status,
skill outcome, source (file and line, and a ``pycharm://`` link), state and, while it runs,
the generators it is suspended in (``darkmapper.viz.tree_info``); selecting a node in the graph
shows them in the viewer's selection panel. ``sim/`` holds the MuJoCo scene in 3D
(``darkmapper.viz.rerun_sim``), ground truth like ``world/``, every ``SIM_EVERY`` frames.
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
                rrb.TextDocumentView(origin="/tree/text", name="Tree status"),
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


def node_values(root: Any) -> dict[str, Any]:
    """Per graph node, in ``tree_graph`` order, the ``tree_info`` fields as text."""
    rows = tree_info.tree(root)

    def where(s: dict | None) -> str:
        return f"{s['file']}:{s['line']} {s['name']}" if s else ""

    return {
        "kind": [n["kind"] for n in rows],
        "status": [n["status"] for n in rows],
        "outcome": [n["outcome"] or "" for n in rows],
        "message": [n["message"] for n in rows],
        "source": [where(n["source"]) for n in rows],
        "source_link": [n["source"]["url"] if n["source"] else "" for n in rows],
        "state": ["\n".join(f"{k} = {v}" for k, v in n["state"].items()) for n in rows],
        "suspended_in": ["\n".join(where(f) for f in n["frames"]) for n in rows],
    }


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
        if self.scene is not None and self.frame % SIM_EVERY == 0:
            rr.set_time("frame", sequence=self.frame)
            self.scene.log()
        if self.frame % self.every:
            return
        rr.set_time("frame", sequence=self.frame)
        truth = self.nav.truth
        rr.log("world/posture", rr.LineStrips2D([truth.posture()], colors=[40, 120, 220]))
        est = self.nav.body.est_posture()
        if est is not None:
            rr.log("map/posture", rr.LineStrips2D([est], colors=[220, 120, 40]))
        mapper = getattr(self.nav, "mapGraph", None)
        if mapper is not None and mapper.numNodes != self.logged_nodes:
            self.logged_nodes = mapper.numNodes
            self._log_map(mapper)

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
            rr.AnyValues(**node_values(root)),
        )
        rr.log("tree/graph", rr.GraphEdges(g["edges"], graph_type="directed"))
        rr.log("tree/text", rr.TextDocument(py_trees.display.unicode_tree(root, show_status=True)))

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
            x, y, a = hyp.nodePoses[k]
            c, s = np.cos(a), np.sin(a)
            for name, pts in (
                ("hull", getattr(pose_data.nodes.get(k), "aHull", None)),
                ("medial", getattr(pose_data.nodes.get(k), "medialAxis", None)),
            ):
                if pts is None or not len(pts):
                    continue
                p = np.asarray(pts, float)[:, :2]
                gx = x + c * p[:, 0] - s * p[:, 1]
                gy = y + s * p[:, 0] + c * p[:, 1]
                g = np.column_stack([gx, gy])
                rr.log(f"{h}/node{k}/{name}", rr.LineStrips2D([g]))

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
