"""Record reference fixtures from a short run.

Runs ``darkmapper.cli`` in-process for a short scenario (max_poses 3, which stops after 4 nodes)
inside a temporary directory, then writes:

    tests/fixtures/posture_sequence.npz  joint angles, commands, ground-truth joint (snake) or
                                         link (arm) poses per sample
    tests/fixtures/nodes.npz             per-node posture, alpha hull, medial axis, GPAC pose,
                                         spatial feature points, occupancy/sweep/obstacle maps
    tests/fixtures/icp.npz               inputs and outputs of gen_icp.overlapICP_GPU2 calls
    tests/fixtures/map_state.npz         per map hypothesis: paths, parent links, node poses,
                                         particle poses, weights, splices and member paths
    tests/fixtures/perception.pkl.gz     per node, map events and perception outputs (snake only:
                                         the events replay through the snake's joint chain)

Usage (about 20 s, 180 s cap):

    .venv/bin/python tools/record_fixtures.py [--out DIR] [--max-poses N]
    .venv/bin/python tools/record_fixtures.py --robot arm --max-poses 5 --out tests/fixtures/arm \
        --map src/darkmapper/data/short_junction.txt

--robot arm samples once per simulator step of the arm, so moving the step call between control
code and the run loop does not shift the samples.

--out writes elsewhere, for example to compare a run against the committed fixtures. --max-poses
sets a longer run (10 takes about a minute); the time limit grows with it.
"""

from __future__ import annotations

import argparse
import copy
import gzip
import os
import pickle
import signal
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUT = ROOT / "tests" / "fixtures"
TIME_LIMIT_S = 180
SAMPLE_EVERY = 30  # frames between posture samples


def _arr(x: Any, cols: int) -> np.ndarray:
    """Point list as a float array of shape (N, cols or more); (0, cols) when empty."""
    a = np.asarray(x, dtype=float)
    return a if a.size else np.zeros((0, cols))


def _timeout(signum: int, frame: Any) -> None:
    raise TimeoutError("run exceeded the time limit")


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    # reproducible particle motion draws, also in the spawned worker processes
    os.environ.setdefault("DARKMAPPER_SEED", "0")
    sys.setrecursionlimit(10000)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="output directory")
    parser.add_argument("--max-poses", type=int, default=3, help="stop after this many nodes (+1)")
    parser.add_argument("--map", default="", help="wall map file (default: the junction map)")
    parser.add_argument("--robot", choices=("snake", "arm"), default="snake", help="robot")
    opts = parser.parse_args()
    out = opts.out.resolve()
    map_file = str(Path(opts.map).resolve()) if opts.map else ""  # before the chdir below

    workdir = tempfile.mkdtemp(prefix="darkmapper_fixtures_")
    os.chdir(workdir)  # the mapper writes plots and save files into the cwd

    from darkmapper import cli
    from darkmapper.config import RunConfig
    from darkmapper.mapping import gen_icp

    icp_calls: list[dict[str, Any]] = []
    orig_icp = gen_icp.overlapICP_GPU2

    def recording_icp(estPose1, initGuess, medial1, medial2, rootPose1, rootPose2, **kw):
        result, hist = orig_icp(estPose1, initGuess, medial1, medial2, rootPose1, rootPose2, **kw)
        icp_calls.append(
            {
                "est_pose": np.asarray(estPose1, float),
                "init_guess": np.asarray(initGuess, float),
                "medial1": _arr(medial1, 2),
                "medial2": _arr(medial2, 2),
                "in_place": np.asarray(bool(kw.get("inPlace", False))),
                "u_range": np.asarray(float(kw.get("uRange", 1.5))),
                "result": np.asarray(result, float),
            }
        )
        return result, hist

    gen_icp.overlapICP_GPU2 = recording_icp
    perception_inputs = _record_perception_inputs()

    probe, navigator, _walls = cli.build(
        RunConfig(max_poses=opts.max_poses, map_file=map_file, robot_type=opts.robot)
    )
    samples, frame_count, robot_info = _record_postures(probe, navigator, opts.robot)

    signal.signal(signal.SIGALRM, _timeout)
    signal.alarm(TIME_LIMIT_S * max(1, opts.max_poses // 3))
    start = time.time()
    try:
        cli.run(navigator, [])  # returns once numNodes > max_poses
    finally:
        signal.alarm(0)
    print(f"run finished in {time.time() - start:.1f} s, {frame_count[0]} frames")

    map_user = navigator.mapGraph
    out.mkdir(parents=True, exist_ok=True)

    np.savez_compressed(
        out / "posture_sequence.npz",
        frame=np.array(samples["frame"]),
        joints=np.stack(samples["joints"]),
        commands=np.stack(samples["commands"]),
        gnd_poses=np.stack(samples["gnd_poses"]),
        **robot_info,
    )

    pose_data = map_user.mapAlgorithm.poseData
    nodes: dict[str, np.ndarray] = {}
    node_ids = []
    for node in map_user.localNodes:
        k = f"n{node.nodeID}_"
        node_ids.append(node.nodeID)
        nodes[k + "face_dir"] = np.asarray(bool(node.faceDir))
        nodes[k + "local_posture"] = _arr(node.localPosture, 3)
        # alpha hull in the node's local frame; hull, medial axis and posture in the GPAC frame
        # are the values BayesMapper.loadNewNode stores in poseData and the mapper uses
        nodes[k + "hull_local"] = _arr(node.getAlphaBoundary(), 2)
        nodes[k + "hull_gpac"] = _arr(pose_data.aHulls[node.nodeID], 2)
        nodes[k + "medial_gpac"] = _arr(pose_data.medialAxes[node.nodeID], 2)
        nodes[k + "corrected_posture"] = _arr(pose_data.correctedPostures[node.nodeID], 3)
        nodes[k + "gpac_pose"] = np.asarray(node.getLocalGPACPose(), float)
        nodes[k + "gnd_pose"] = np.asarray(node.getGndPose(), float)
        nodes[k + "num_leafs"] = np.asarray(node.getNumLeafs())
        nodes[k + "is_featureless"] = np.asarray(bool(node.getIsFeatureless()))
        nodes[k + "occ_map"] = np.asarray(node.maps.occ, dtype=np.uint8)
        nodes[k + "sweep_map"] = np.asarray(node.maps.sweep, dtype=np.uint8)
        nodes[k + "obstacle_map"] = np.asarray(node.maps.obstacle, dtype=np.uint8)
        for j, feat in enumerate(pose_data.spatialFeatures[node.nodeID]):
            # feature points are None when no bloom/arch/inflection was detected
            for name in (
                "bloomPoint",
                "archPoint",
                "inflectionPoint",
                "maxDeriv",
                "maxDerivU",
                "medialWidths",
            ):
                try:
                    nodes[f"{k}feat{j}_{name}"] = np.asarray(feat[name], float)
                except (KeyError, TypeError, ValueError):
                    print(f"node {node.nodeID} feature {name} not numeric: {type(feat.get(name))}")
    nodes["node_ids"] = np.array(node_ids)
    np.savez_compressed(out / "nodes.npz", **nodes)

    icp = {"count": np.asarray(len(icp_calls))}
    for i, call in enumerate(icp_calls):
        for key, val in call.items():
            icp[f"c{i}_{key}"] = val
    np.savez_compressed(out / "icp.npz", **icp)

    state: dict[str, np.ndarray] = {}
    bayes = map_user.mapAlgorithm
    hyp_ids = sorted(bayes.mapHyps)
    state["hyp_ids"] = np.array(hyp_ids)
    for hid in hyp_ids:
        hyp = bayes.mapHyps[hid]
        h = f"h{hid}_"
        path_ids = sorted(hyp.getPathIDs())
        state[h + "path_ids"] = np.array(path_ids)
        for pid in path_ids:
            state[f"{h}p{pid}_points"] = _arr(hyp.paths.get(pid, []), 2)
            parent = hyp.pathClasses[pid]["parentID"]
            state[f"{h}p{pid}_parent"] = np.asarray(-1 if parent is None else parent)
        node_poses = hyp.nodePoses
        state[h + "node_ids"] = np.array(sorted(node_poses))
        state[h + "node_poses"] = np.array([node_poses[n] for n in sorted(node_poses)], float)
        # evaluation channel: actual GPAC poses of the nodes, never used by the estimator
        gnd = hyp.gndPoses
        state[h + "gnd_poses"] = np.array([gnd[n] for n in sorted(node_poses)], float)
        particles = hyp.poseParticles["snapshots2"][0]
        state[h + "num_particles"] = np.asarray(len(particles))
        state[h + "particle_pose0"] = _arr([p.pose0 for p in particles], 3)
        state[h + "particle_pose1"] = _arr([p.pose1 for p in particles], 3)
        state[h + "particle_weight"] = np.array([p.weightVal for p in particles], float)
        state[h + "particle_splice"] = np.array([repr(p.spliceName) for p in particles])
        state[h + "particle_paths"] = np.array([repr(p.memberPaths) for p in particles])
    np.savez_compressed(out / "map_state.npz", **state)
    if opts.robot == "snake":
        _write_perception(out, map_user, perception_inputs)

    print(
        f"wrote fixtures to {out}: {len(node_ids)} nodes, {len(icp_calls)} ICP calls, "
        f"{len(hyp_ids)} map hypotheses, {len(samples['frame'])} posture samples"
    )
    print(f"run output left in {workdir}")


def _record_postures(
    probe: Any, navigator: Any, robot: str
) -> tuple[dict[str, list[np.ndarray]], list[int], dict[str, np.ndarray]]:
    """Wrap the robot so that every SAMPLE_EVERY-th frame records joint angles, joint commands
    and ground-truth poses. Returns the sample lists, the frame counter and constant fields."""
    samples: dict[str, list[np.ndarray]] = {
        "frame": [],
        "joints": [],
        "commands": [],
        "gnd_poses": [],
    }
    frame_count = [0]

    def sample(joints: Any, commands: Any, gnd: Any) -> None:
        samples["frame"].append(np.asarray(frame_count[0]))
        samples["joints"].append(np.asarray(joints, float))
        samples["commands"].append(np.asarray(commands, float))
        samples["gnd_poses"].append(np.asarray(gnd, float))

    if robot == "arm":
        arm = navigator.arm
        orig_step = arm.step

        def recording_step() -> None:
            orig_step()
            frame_count[0] += 1
            if frame_count[0] % SAMPLE_EVERY == 0:
                sample(arm.arm_angles(), arm.arm_targets(), arm.link_poses())

        arm.step = recording_step
        info = {
            "link_length": np.asarray(arm.params.link_length),
            "num_joints": np.asarray(arm.params.num_joints),
        }
        return samples, frame_count, info

    orig_frame = probe.frameStarted

    def recording_frame() -> None:
        orig_frame()
        frame_count[0] += 1
        if frame_count[0] % SAMPLE_EVERY == 0:
            n = probe.getNumJoints()
            sample(
                [probe.getServo(i) for i in range(n)],
                [probe.getServoCmd(i) for i in range(n)],
                [probe.getActualJointPose(i) for i in range(n + 1)],
            )

    probe.frameStarted = recording_frame
    info = {"seg_length": np.asarray(probe.segLength), "num_segs": np.asarray(probe.numSegs)}
    return samples, frame_count, info


def _record_perception_inputs() -> dict[int, list[tuple[str, Any]]]:
    """Record, per node, the ordered map events: occupancy updates, contacts, synchs, plots.
    Keyed by the node's maps object: a node can be replaced by a new one with the same ID."""
    from darkmapper.mapping.local_node import LocalNode
    from darkmapper.perception.local_maps import LocalMaps

    events: dict[int, list[tuple[str, Any]]] = {}

    orig_update = LocalNode.update

    def joints(body: Any) -> list[float]:
        # the snake's servo angles; the arm's joint angles (not replayable by LocalMaps)
        values = body._servos() if hasattr(body, "_servos") else body.arm.arm_angles()
        return [float(v) for v in values]

    def update(self: Any) -> None:
        # stabilizeRootPose, run inside update, reads this posture
        posture = self.body.posture([0.0, 0.0, 0.0])
        orig_update(self)
        data = {
            "servos": joints(self.body),
            "root_pose": list(map(float, self.rootPose)),
            "root_node": int(self.rootNode),
            "posture": posture,
        }
        events.setdefault(id(self.maps), []).append(("occ", data))

    orig_contact = LocalNode.obstCallBack

    def contact(self: Any, direction: bool) -> None:
        data = {
            "servos": joints(self.body),
            "root_node": int(self.rootNode),
            "is_front": bool(direction),
        }
        events.setdefault(id(self.maps), []).append(("contact", data))
        orig_contact(self, direction)

    orig_synch = LocalMaps.synch

    def synch(self: Any) -> None:
        events.setdefault(id(self), []).append(("synch", None))
        orig_synch(self)

    orig_plot = LocalMaps.plot_obstacles

    def plot(self: Any) -> None:
        events.setdefault(id(self), []).append(("plot", None))
        orig_plot(self)

    LocalNode.update = update  # type: ignore[method-assign]
    LocalNode.obstCallBack = contact  # type: ignore[method-assign]
    LocalMaps.synch = synch  # type: ignore[method-assign]
    LocalMaps.plot_obstacles = plot  # type: ignore[method-assign]
    return events


def _write_perception(out: Path, map_user: Any, inputs: dict[int, list[tuple[str, Any]]]) -> None:
    """perception.pkl.gz: per node, map update inputs and every perception output."""
    from darkmapper.mapping.local_node import computeHullAxis

    nodes = {}
    for node in map_user.localNodes:
        if node.isDirty():
            node.synch()
        # the saved maps include polygons plotted by saveMap after the last synch
        node.maps.plot_obstacles()
        hull_gpac, medial_gpac = computeHullAxis(node.nodeID, node, tailCutOff=False)
        rec = {
            "events": inputs.get(id(node.maps), []),
            "params": {
                "pixel_size": node.pixelSize,
                "map_size": node.mapSize,
                "seg_length": node.body.seg_length,
                "seg_width": node.body.seg_width,
                "num_segs": len(node.localPosture) + 1,
                "face_dir": bool(node.faceDir),
                "travel_dir": bool(node.travelDir),
                "use_bloom": bool(node.useBloom),
                "use_bend": bool(node.useBend),
                "stabilize_pose": bool(node.stabilizePose),
                "root_node": int(node.rootNode),
            },
            "occ_map": np.asarray(node.maps.occ, np.uint8),
            "sweep_map": np.asarray(node.maps.sweep, np.uint8),
            "boundary_map": np.asarray(node.maps.boundary, np.uint8),
            "obstacle_map": np.asarray(node.maps.obstacle, np.uint8),
            "a_vert": copy.deepcopy(node.a_vert),
            "c_vert": copy.deepcopy(node.c_vert),
            "local_posture": copy.deepcopy(node.localPosture),
            "corrected_posture": copy.deepcopy(node.correctedPosture),
            "root_pose": list(node.rootPose),
            "local_gpac_pose": list(node.getLocalGPACPose()),
            "gpac_posture": copy.deepcopy(node.getGPACPosture()),
            "stable_gpac_posture": copy.deepcopy(node.getStableGPACPosture()),
            "long_paths": copy.deepcopy(node.longPaths),
            "medial_long_paths": copy.deepcopy(node.medialLongPaths),
            "medial_tail_cuts": copy.deepcopy(node.medialTailCuts),
            "long_medial_widths": copy.deepcopy(node.longMedialWidths),
            "bowtie_values": copy.deepcopy(node.bowtieValues),
            "spatial_features": copy.deepcopy(node.spatialFeatures),
            "num_leafs": node.getNumLeafs(),
            "is_bowtie": bool(node.isBowtie),
            "is_featureless": node.getIsFeatureless(),
            "hull_gpac": copy.deepcopy(hull_gpac),
            "medial_gpac": copy.deepcopy(medial_gpac),
        }
        nodes[node.nodeID] = rec
    with gzip.open(out / "perception.pkl.gz", "wb") as f:
        pickle.dump(nodes, f, protocol=4)


if __name__ == "__main__":
    main()
