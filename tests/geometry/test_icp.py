"""Parity of darkmapper.geometry.icp (through darkmapper.mapping.icp_compat) with Cython icp/nelminICP."""

import sys
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from darkmapper.mapping import icp_compat  # noqa: E402


def _close(a: Any, b: Any, rtol: float = 1e-9, atol: float = 1e-9) -> None:
    np.testing.assert_allclose(np.asarray(a, float), np.asarray(b, float), rtol=rtol, atol=atol)


def test_match_pairs(parity: dict[str, Any]) -> None:
    samples = parity["samples"]["matchPairs"]
    assert samples
    for args, result in samples:
        got = icp_compat.matchPairs(*args)
        assert len(got) == len(result)
        for g, r in zip(got, result, strict=True):
            assert g[0] == r[0] and g[1] == r[1] and g[2] == r[2] and g[3] == r[3]


def test_compute_match_error(parity: dict[str, Any]) -> None:
    for args, result in parity["samples"]["computeMatchErrorP"]:
        _close(icp_compat.computeMatchErrorP(*args), result, rtol=1e-12)


def test_match_errors_batch(parity: dict[str, Any]) -> None:
    args, _ = parity["samples"]["matchPairs"][0]
    pairs = icp_compat.matchPairs(*args)
    offset = [0.1, -0.05, 0.2]
    one_by_one = [
        icp_compat.computeMatchErrorP(
            offset,
            a,
            b,
            [Ca[0][0], Ca[0][1], Ca[1][0], Ca[1][1]],
            [Cb[0][0], Cb[0][1], Cb[1][0], Cb[1][1]],
        )
        for a, b, Ca, Cb in pairs
    ]
    _close(icp_compat.matchErrors(offset, pairs), one_by_one, rtol=1e-12)
    _close(icp_compat.shapeCostC(offset, pairs), sum(one_by_one), rtol=1e-12)


def test_icp_min_matches_recorded_run(parity: dict[str, Any]) -> None:
    for args, (param, cost) in parity["samples"]["ICPmin"]:
        got_param, got_cost = icp_compat.ICPmin(*args)
        _close(got_param, param, atol=1e-9)
        _close(got_cost, cost, rtol=1e-9)


def test_icp_variants(parity: dict[str, Any]) -> None:
    for rec in parity["icp_variants"]:
        args = rec["args"]
        pairs, n_pairs, init, u_high, u_low, _poses1, poses2, n_poses = args
        ang_nom, ang_lim, pose1 = rec["byPoseArgs"]
        p, c = icp_compat.ICPmin(*args)
        _close(p, rec["ICPmin"][0])
        _close(c, rec["ICPmin"][1])
        cost, param, offset = icp_compat.ICPcost(*args)
        _close(cost, rec["ICPcost"][0])
        _close(param, rec["ICPcost"][1])
        _close(offset, rec["ICPcost"][2])
        by = (pairs, n_pairs, init, ang_nom, ang_lim, u_high, u_low, pose1, poses2, n_poses)
        p, c = icp_compat.ICPbyPose(*by)
        _close(p, rec["ICPbyPose"][0])
        _close(c, rec["ICPbyPose"][1])
        cost, param, offset = icp_compat.pointCost(*by)
        _close(cost, rec["pointCost"][0])
        _close(param, rec["pointCost"][1])
        _close(offset, rec["pointCost"][2])
