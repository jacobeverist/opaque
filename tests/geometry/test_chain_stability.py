"""Parity with the Cython transform, stability, reference and func modules (recorded)."""

import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

from darkmapper.geometry import se2
from darkmapper.geometry.chain import ChainFrames
from darkmapper.geometry.polygons import in_convex_quad
from darkmapper.perception.stability import JointStability

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from darkmapper.estimation.ref_node import RefNode  # noqa: E402


def _ang(a: float, b: float) -> float:
    return abs(math.remainder(a - b, 2 * math.pi))


def test_se2_round_trip() -> None:
    rng = np.random.default_rng(0)
    a = rng.uniform(-3, 3, (50, 3))
    b = rng.uniform(-3, 3, (50, 3))
    np.testing.assert_allclose(se2.compose(a, se2.relative(a, b))[:, :2], b[:, :2], atol=1e-12)
    pts = rng.uniform(-1, 1, (10, 2))
    np.testing.assert_allclose(se2.to_local(a[0], se2.to_global(a[0], pts)), pts, atol=1e-12)
    assert se2.normalize_angle(-math.pi) == math.pi
    assert se2.normalize_angle(3 * math.pi) == math.pi


def test_chain_matches_transform_grid(parity: dict[str, Any]) -> None:
    worst = 0.0
    for joints, origin, res in parity["transform_grid"]:
        frames = ChainFrames(joints, 0.15)
        for o in range(-1, 40):
            all_poses = frames.joint_poses(origin, o)
            for t in range(-1, 40):
                if 39 in (o, t):
                    # Cython reads joints[40], past its 40-element array, for joint 39 (the head
                    # end); legacy callers only use joints 0..38
                    continue
                want = res[(o, t)]
                got = frames.joint_pose(origin, o, t)
                err = max(abs(got[0] - want[0]), abs(got[1] - want[1]), _ang(got[2], want[2]))
                worst = max(worst, err)
                np.testing.assert_allclose(all_poses[t + 1][:2], got[:2], atol=1e-12)
                assert _ang(all_poses[t + 1][2], got[2]) < 1e-12
    assert worst < 1e-6


def test_chain_matches_recorded_run(parity: dict[str, Any]) -> None:
    frames = None
    n = 0
    for method, args, result in parity["transform_log"]:
        if method == "setJoints":
            frames = ChainFrames(args[0], 0.15)
        elif method == "getJointFromJoint" and frames is not None:
            got = frames.joint_pose(*args)
            assert abs(got[0] - result[0]) < 1e-6 and abs(got[1] - result[1]) < 1e-6
            assert _ang(got[2], result[2]) < 1e-6
            n += 1
    assert n > 500


def test_joint_stability_matches_cpp(parity: dict[str, Any]) -> None:
    for (thresh, _size), calls in parity["stability_seq"]:
        js = JointStability(1, thresh)
        for kind, value, result in calls:
            if kind == "addData":
                js.add([value])
                assert bool(js.is_stable()[0]) == bool(result)
            elif kind == "reset":
                js.reset(0)
            else:
                stable, _mean, var, count = result
                assert bool(js.is_stable()[0]) == bool(stable)
                if count == js.size:
                    assert abs(js.variance()[0] - var) <= 1e-9 * max(1.0, var)


def test_refnode_matches_cpp(parity: dict[str, Any]) -> None:
    for args, calls in parity["refnode_seq"]:
        node = RefNode(*args)
        for joints, err, state in calls:
            node.updateTime()
            assert abs(node.computeStabilityError(joints) - err) < 1e-12
            got = (
                node.getStabilityError(),
                node.getMaxStabilityError(),
                node.getAvgStabilityError(),
                node.isMaxErrorReached(),
            )
            np.testing.assert_allclose(got, state, atol=1e-12)


def test_in_convex_quad_matches_iscontained(parity: dict[str, Any]) -> None:
    samples = parity["samples"]["IsContained"]
    for (quad, point), result in samples:
        assert bool(in_convex_quad(quad, point)) == bool(result)
    assert any(r for _, r in samples) and not all(r for _, r in samples)


def test_referrors_matches_cpp(parity: dict[str, Any]) -> None:
    from darkmapper.estimation.ref_node import RefErrors

    seqs = parity["refnode_seq"]
    errs = RefErrors(39)
    for slot, (args, _) in enumerate(seqs):
        errs.attach(slot, RefNode(*args))
    steps = len(seqs[0][1])
    for k in range(steps):
        # each recorded node saw its own joint stream; run them one at a time
        for slot, (_args, calls) in enumerate(seqs):
            only = [False] * 39
            only[slot] = True
            joints, err, state = calls[k]
            errs.update(joints, only)
            assert abs(errs.curr[slot] - err) < 1e-12
            assert abs(errs.maxErr[slot] - state[1]) < 1e-12
            assert bool(errs.reached[slot]) == bool(state[3])
    errs.sync(0)
    node0 = errs.nodes[0]
    assert node0 is not None and node0.getMaxStabilityError() == errs.maxErr[0]
