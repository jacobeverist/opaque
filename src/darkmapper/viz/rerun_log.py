"""rerun.io logging of a run.

``world/`` holds ground truth (walls, actual posture), the evaluation channel. ``map/`` holds
what the robot knows, in the map frame (estimated posture, node poses, paths, particles and,
per node, the alpha hull and medial axis), which is anchored at the insertion pose and does not
equal the world frame.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import rerun as rr


class RerunLog:
    """Visualizer with the ``update``/``close`` interface of ``LiveViewer``. ``target`` is
    "spawn" (open the rerun viewer) or a path to write an ``.rrd`` recording."""

    def __init__(self, probe: Any, navigator: Any, walls: list, target: str, every: int = 30):
        self.probe = probe
        self.nav = navigator
        self.every = every
        self.frame = 0
        self.logged_nodes = -1
        rr.init("darkmapper", spawn=target == "spawn")
        if target != "spawn":
            rr.save(target)
        strips = [np.asarray(w, float)[:, :2] for w in walls]
        rr.log("world/walls", rr.LineStrips2D(strips, colors=[90, 90, 90]), static=True)

    def update(self, errors: np.ndarray | None = None) -> None:
        self.frame += 1
        if self.frame % self.every:
            return
        rr.set_time("frame", sequence=self.frame)
        n = self.probe.getNumJoints()
        actual = np.array([self.probe.getActualJointPose(i)[:2] for i in range(n)])
        rr.log("world/posture", rr.LineStrips2D([actual], colors=[40, 120, 220]))
        contacts = getattr(self.nav, "contacts", None)
        if contacts is not None and contacts.numRef > 0:
            try:
                root = contacts.getAveragePose(19)
            except AttributeError:
                root = None  # no stable reference node yet after an estimator reset
            if root is not None:
                est = np.array([self.probe.getJointWRTJointPose(root, 19, i)[:2] for i in range(n)])
                rr.log("map/posture", rr.LineStrips2D([est], colors=[220, 120, 40]))
        mapper = getattr(self.nav, "mapGraph", None)
        if mapper is not None and mapper.numNodes != self.logged_nodes:
            self.logged_nodes = mapper.numNodes
            self._log_map(mapper)

    def _log_map(self, mapper: Any) -> None:
        bayes = mapper.mapAlgorithm
        pose_data = bayes.poseData
        for hid, hyp in bayes.mapHyps.items():
            h = f"map/h{hid}"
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
                    ("hull", pose_data.aHulls.get(k)),
                    ("medial", pose_data.medialAxes.get(k)),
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
        rr.disconnect()
