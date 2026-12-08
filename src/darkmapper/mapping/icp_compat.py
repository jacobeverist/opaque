"""legacy names and signatures of the Cython icp and nelminICP modules, on top of
darkmapper.geometry.icp (numba)"""

from array import array
from itertools import chain
from operator import itemgetter

import numpy

from darkmapper.geometry import icp

_xy = itemgetter(0, 1)


def _flat(values, count):
    # first count values of a list of floats as an array (array.array converts faster than numpy)
    if len(values) != count:
        values = values[:count]
    return numpy.frombuffer(array("d", values))


def _poses(flat, numPoses):
    return _flat(flat, 3 * numPoses).reshape(numPoses, 3)


def _pairs(flat, numPairs):
    # flat legacy list of 12 values per pair as the (12, N) field-major array the kernels take;
    # a pairArray result is that array already
    if isinstance(flat, numpy.ndarray) and flat.ndim == 2:
        return numpy.ascontiguousarray(flat[:, :numPairs])
    return numpy.ascontiguousarray(_flat(flat, 12 * numPairs).reshape(numPairs, 12).T)


def _pose1(poses_1, u1, numPoses):
    if u1 >= 1.0:
        k = numPoses - 1
    elif u1 < 0.0:
        k = 0
    else:
        k = int(u1 * (numPoses - 1))
    return numpy.array([poses_1[3 * k], poses_1[3 * k + 1], poses_1[3 * k + 2]], dtype=float)


def _points(pts):
    if isinstance(pts, numpy.ndarray):
        return pts
    return numpy.fromiter(chain.from_iterable(map(_xy, pts)), float, 2 * len(pts)).reshape(-1, 2)


def matchPairs(points, points_offset, globalPoints, minMatchDist):
    """pairs [points[i], globalPoints[j], C_i, C_j] for every global point inside the circle
    spanned by the two farthest offset points whose nearest offset point is within minMatchDist"""
    if len(points_offset) == 0 or len(globalPoints) == 0:
        return []
    gi, ai = icp.match_pair_indices(
        _points(points_offset), _points(globalPoints), float(minMatchDist)
    )
    return [
        [points[k], globalPoints[i], points[k][2], globalPoints[i][2]]
        for i, k in zip(gi.tolist(), ai.tolist(), strict=False)
    ]


def pairArray(match_pairs):
    # match pairs [a, b, Ca, Cb] (2x2 covariances as rows) as a (12, N) array of fields (ax,
    # ay, Ca, bx, by, Cb)
    out = []
    ext = out.extend
    for a, b, (c0, c1), (d0, d1) in match_pairs:
        ext((a[0], a[1]))
        ext(c0)
        ext(c1)
        ext((b[0], b[1]))
        ext(d0)
        ext(d1)
    if len(out) != 12 * len(match_pairs):
        raise ValueError("match pair covariances must be 2x2")
    return numpy.ascontiguousarray(numpy.frombuffer(array("d", out)).reshape(-1, 12).T)


def matchErrors(offset, match_pairs):
    # computeMatchErrorP for every pair, as a list
    if len(match_pairs) == 0:
        return []
    return icp.match_errors(
        pairArray(match_pairs), float(offset[0]), float(offset[1]), float(offset[2])
    ).tolist()


def computeMatchErrorP(offset, a, b, Ca, Cb):
    col = numpy.array(
        [
            [a[0]],
            [a[1]],
            [Ca[0]],
            [Ca[1]],
            [Ca[2]],
            [Ca[3]],
            [b[0]],
            [b[1]],
            [Cb[0]],
            [Cb[1]],
            [Cb[2]],
            [Cb[3]],
        ],
        dtype=float,
    )
    return icp.match_cost(col, float(offset[0]), float(offset[1]), float(offset[2]))


def shapeCostC(offset, match_pairs):
    if len(match_pairs) == 0:
        return 0.0
    return icp.match_cost(
        pairArray(match_pairs), float(offset[0]), float(offset[1]), float(offset[2])
    )


def ICPmin(matchPairs, numPairs, initGuess, uHigh, uLow, poses_1, poses_2, numPoses):
    pose1 = _pose1(poses_1, initGuess[0], numPoses)
    start = numpy.array([initGuess[1], initGuess[2]], dtype=float)
    xmin, ynewlo, _, _, _ = icp.nelder_mead(
        2,
        start,
        numpy.array([1.5, 0.3]),
        1.0e-18,
        10,
        5000,
        _pairs(matchPairs, numPairs),
        pose1,
        _poses(poses_2, numPoses),
        float(initGuess[2]),
        1e100,
        float(uHigh),
        float(uLow),
        False,
    )
    return [float(xmin[0]), float(xmin[1])], float(ynewlo)


def ICPcost(matchPairs, numPairs, initGuess, uHigh, uLow, poses_1, poses_2, numPoses):
    pose1 = _pose1(poses_1, initGuess[0], numPoses)
    cost, ox, oy, oa = icp.objective(
        float(initGuess[1]),
        float(initGuess[2]),
        _pairs(matchPairs, numPairs),
        icp.pose_frame(pose1),
        _poses(poses_2, numPoses),
        float(initGuess[2]),
        1e100,
        float(uHigh),
        float(uLow),
        False,
        numpy.empty(numPairs),
    )
    return cost, [float(initGuess[1]), float(initGuess[2])], [ox, oy, oa]


def ICPbyPose(
    matchPairs, numPairs, initGuess, angNom, angLim, uHigh, uLow, pose1, poses_2, numPoses
):
    start = numpy.array([initGuess[1], initGuess[2]], dtype=float)
    xmin, ynewlo, _, _, _ = icp.nelder_mead(
        1,
        start,
        numpy.array([1.5, 0.3]),
        1.0e-18,
        10,
        5000,
        _pairs(matchPairs, numPairs),
        numpy.asarray(pose1[:3], dtype=float),
        _poses(poses_2, numPoses),
        float(angNom),
        float(angLim),
        float(uHigh),
        float(uLow),
        True,
    )
    return [float(xmin[0]), float(xmin[1])], float(ynewlo)


def pointCost(
    matchPairs, numPairs, initGuess, angNom, angLim, uHigh, uLow, pose1, poses_2, numPoses
):
    cost, ox, oy, oa = icp.objective(
        float(initGuess[1]),
        float(initGuess[2]),
        _pairs(matchPairs, numPairs),
        icp.pose_frame(numpy.asarray(pose1[:3], dtype=float)),
        _poses(poses_2, numPoses),
        float(angNom),
        float(angLim),
        float(uHigh),
        float(uLow),
        True,
        numpy.empty(numPairs),
    )
    return cost, [float(initGuess[1]), float(initGuess[2])], [ox, oy, oa]
