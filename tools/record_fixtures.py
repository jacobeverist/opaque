"""Record reference fixtures from the legacy code in src/opaque.

Runs startSim.py in-process for a short scenario (--maxNumPoses 3, which stops after 4 nodes)
inside a temporary directory, then writes:

    tests/fixtures/posture_sequence.npz  joint angles, commands, ground-truth joint poses per sample
    tests/fixtures/nodes.npz             per-node posture, alpha hull, medial axis, GPAC pose,
                                         spatial feature points, occupancy/sweep/obstacle maps
    tests/fixtures/icp.npz               inputs and outputs of gen_icp.overlapICP_GPU2 calls
    tests/fixtures/map_state.npz         per map hypothesis: paths, parent links, node poses

Usage (legacy environment, legacy Cython modules built; about 20 s, 180 s cap):

    .venv/bin/python tools/record_fixtures.py [--physics mujoco|bullet] [--out DIR]

--out writes elsewhere, for example to compare a run against the committed fixtures.
"""

from __future__ import annotations

import argparse
import os
import signal
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
DEFAULT_OUT = ROOT / "tests" / "fixtures"
TIME_LIMIT_S = 180
SAMPLE_EVERY = 30  # frames between posture samples


def _setup_legacy_path() -> None:
    sys.path.insert(1, str(SRC))
    for p in [
        "modules",
        "modules/nelmin",
        "modules/bulletprobe",
        "modules/medialaxis",
        "modules/alphashape",
    ]:
        sys.path.insert(1, str(SRC / p))


def _arr(x: Any, cols: int) -> np.ndarray:
    """Point list as a float array of shape (N, cols or more); (0, cols) when empty."""
    a = np.asarray(x, dtype=float)
    return a if a.size else np.zeros((0, cols))


def _timeout(signum: int, frame: Any) -> None:
    raise TimeoutError(f"legacy run exceeded {TIME_LIMIT_S} s")


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    _setup_legacy_path()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--physics", choices=["mujoco", "bullet"], default="mujoco")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="output directory")
    opts = parser.parse_args()
    out = opts.out.resolve()
    sys.argv = ["startSim.py", "--maxNumPoses", "3", "--physics", opts.physics]

    workdir = tempfile.mkdtemp(prefix="darkmapper_fixtures_")
    os.chdir(workdir)  # legacy code writes plots and save files into the cwd

    import startSim  # noqa: E402  (needs the legacy sys.path)
    from opaque.maps import gen_icp  # noqa: E402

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

    probe, draw_things = startSim.createTest()

    samples: dict[str, list[np.ndarray]] = {
        "frame": [],
        "joints": [],
        "commands": [],
        "gnd_poses": [],
    }
    orig_frame = probe.frameStarted
    frame_count = [0]

    def recording_frame() -> None:
        orig_frame()
        frame_count[0] += 1
        if frame_count[0] % SAMPLE_EVERY == 0:
            n = probe.getNumJoints()
            samples["frame"].append(np.asarray(frame_count[0]))
            samples["joints"].append(np.array([probe.getServo(i) for i in range(n)]))
            samples["commands"].append(np.array([probe.getServoCmd(i) for i in range(n)]))
            gnd = [probe.getActualJointPose(i) for i in range(n + 1)]
            samples["gnd_poses"].append(np.array(gnd))

    probe.frameStarted = recording_frame

    signal.signal(signal.SIGALRM, _timeout)
    signal.alarm(TIME_LIMIT_S)
    start = time.time()
    try:
        startSim.runTest(probe, draw_things)
    except SystemExit:
        pass  # TestNavigation calls exit() once numNodes > maxNumPoses
    finally:
        signal.alarm(0)
    print(f"legacy run finished in {time.time() - start:.1f} s, {frame_count[0]} frames")

    map_user = probe.control.mapGraph
    out.mkdir(parents=True, exist_ok=True)

    np.savez_compressed(
        out / "posture_sequence.npz",
        frame=np.array(samples["frame"]),
        joints=np.stack(samples["joints"]),
        commands=np.stack(samples["commands"]),
        gnd_poses=np.stack(samples["gnd_poses"]),
        seg_length=np.asarray(probe.segLength),
        num_segs=np.asarray(probe.numSegs),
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
        nodes[k + "occ_map"] = np.asarray(node.getOccMap().getMap(), dtype=np.uint8)
        nodes[k + "sweep_map"] = np.asarray(node.sweepMap.getMap(), dtype=np.uint8)
        nodes[k + "obstacle_map"] = np.asarray(node.getObstacleMap().getMap(), dtype=np.uint8)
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
        state[h + "num_particles"] = np.asarray(len(hyp.poseParticles["snapshots2"][0]))
    np.savez_compressed(out / "map_state.npz", **state)

    print(
        f"wrote fixtures to {out}: {len(node_ids)} nodes, {len(icp_calls)} ICP calls, "
        f"{len(hyp_ids)} map hypotheses, {len(samples['frame'])} posture samples"
    )
    print(f"legacy run output left in {workdir}")


if __name__ == "__main__":
    main()
