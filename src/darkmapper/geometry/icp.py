"""Point-matching ICP between two medial-axis curves (replaces Cython ``icp`` and ``nelminICP``).

Ports of ``src/modules/icp.pyx`` and ``src/modules/nelmin/{runHostNel.c,nelmin.h}`` (removed;
see git history), compiled with numba. The search follows the C code step by step; the cost
allows fused multiply-add and divides once per pair, so it differs from C by rounding only
(relative 1e-14 on recorded inputs; the optimized parameters are equal).

Match pairs are a (12, N) array, one row per field: a point (ax, ay), its covariance
(c11, c12, c21, c22), the matched point (bx, by) and its covariance (b11, b12, b21, b22). The
cost of an offset is the sum over pairs of the Mahalanobis distance of b from the transformed a
under Cb + R Ca R^T.

The optimizer searches the arc parameter ``u`` along curve 2 (a pose table ``poses2``, looked up
at ``int(u * (n - 1))``) and an angle offset; ``pose1`` is the fixed pose on curve 1. Parameters
outside [0, 1], [u_low, u_high] or |angle - ang_nom| > ang_lim get a 1e7 penalty.
"""

from __future__ import annotations

import math

import numpy as np
from numba import njit
from numpy.typing import NDArray

Array = NDArray[np.float64]
PENALTY = 10000000.0


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def _errors(pairs: Array, ox: float, oy: float, theta: float, err: Array) -> Array:
    """Match error of each pair into ``err`` (reallocated if short); ``pairs`` is (12, N)."""
    c = math.cos(theta)
    s = math.sin(theta)
    r11 = c
    r12 = -s
    r21 = s
    r22 = r11
    ax, ay = pairs[0], pairs[1]
    c11, c12, c21, c22 = pairs[2], pairs[3], pairs[4], pairs[5]
    bx, by1 = pairs[6], pairs[7]
    b11, b12, b21, b22 = pairs[8], pairs[9], pairs[10], pairs[11]
    n = pairs.shape[1]
    if err.shape[0] < n:
        err = np.empty(n)
    # no loop-carried value, so LLVM vectorizes this loop; the sum is taken in order afterwards
    for k in range(n):
        tx = ax[k] * c - ay[k] * s + ox
        ty = ax[k] * s + ay[k] * c + oy
        dx = bx[k] - tx
        dy = by1[k] - ty
        res11 = b11[k] + r11 * (c11[k] * r11 + c12[k] * r12) + r12 * (c21[k] * r11 + c22[k] * r12)
        res12 = b12[k] + r11 * (c11[k] * r21 + c12[k] * r22) + r12 * (c21[k] * r21 + c22[k] * r22)
        res21 = b21[k] + r21 * (c11[k] * r11 + c12[k] * r12) + r22 * (c21[k] * r11 + c22[k] * r12)
        res22 = b22[k] + r21 * (c11[k] * r21 + c12[k] * r22) + r22 * (c21[k] * r21 + c22[k] * r22)
        det = res22 * res11 - res12 * res21
        # d^T Q d with Q = adj(res) / det: one division instead of four (C divides each entry;
        # the results differ by rounding only)
        err[k] = (dx * (dx * res22 - dy * res12) + dy * (dy * res11 - dx * res21)) / det
    return err


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def match_errors(pairs: Array, ox: float, oy: float, theta: float) -> Array:
    """Match error of each pair; ``pairs`` is (12, N), one row per field (computeMatchErrorP)."""
    return _errors(pairs, ox, oy, theta, np.empty(pairs.shape[1]))


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def _cost(pairs: Array, ox: float, oy: float, theta: float, err: Array) -> float:
    err = _errors(pairs, ox, oy, theta, err)
    total = 0.0
    for k in range(pairs.shape[1]):
        total += err[k]
    return total


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def match_cost(pairs: Array, ox: float, oy: float, theta: float) -> float:
    """Sum of the match errors of all pairs, added in pair order as the C code."""
    return _cost(pairs, ox, oy, theta, np.empty(pairs.shape[1]))


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def match_pair_indices(
    a: Array, g: Array, min_dist: float
) -> tuple[NDArray[np.intp], NDArray[np.intp]]:
    """Indices (into g, into a) of matched points, as ``matchPairs`` in icp.pyx: each point of
    ``g`` strictly inside the circle on the farthest pair of ``a`` is paired with its nearest point
    of ``a`` (first of equals) when that is at most ``min_dist`` away. ``a``, ``g`` are (N, 2)."""
    n = a.shape[0]
    best = 0.0
    p1x = p1y = p2x = p2y = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dx = a[i, 0] - a[j, 0]
            dy = a[i, 1] - a[j, 1]
            dist = math.sqrt(dx * dx + dy * dy)
            if dist > best:
                best = dist
                p1x, p1y, p2x, p2y = a[i, 0], a[i, 1], a[j, 0], a[j, 1]
    cx = (p1x + p2x) / 2.0
    cy = (p1y + p2y) / 2.0
    radius = best / 2.0
    gi = np.empty(g.shape[0], np.intp)
    ai = np.empty(g.shape[0], np.intp)
    m = 0
    for i in range(g.shape[0]):
        gx, gy = g[i, 0], g[i, 1]
        if math.sqrt((gx - cx) * (gx - cx) + (gy - cy) * (gy - cy)) < radius:
            dmin = 1e100
            kmin = 0
            for k in range(n):
                dist = math.sqrt((a[k, 0] - gx) ** 2 + (a[k, 1] - gy) ** 2)
                if dist < dmin:
                    dmin = dist
                    kmin = k
            if dmin <= min_dist:
                gi[m] = i
                ai[m] = kmin
                m += 1
    return gi[:m], ai[:m]


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def _normalize(a: float) -> float:
    if not abs(a) < 100.0:  # inf, nan, large: modulo (the loop never ends on inf)
        return math.pi - (math.pi - a) % (2 * math.pi)
    while a > math.pi:
        a = a - 2 * math.pi
    while a <= -math.pi:
        a = a + 2 * math.pi
    return a


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def _pose_at(poses: Array, u: float) -> tuple[float, float, float]:
    n = poses.shape[0]
    if u >= 1.0:
        k = n - 1
    elif u < 0.0:
        k = 0
    else:
        k = int(u * (n - 1))
    return poses[k, 0], poses[k, 1], poses[k, 2]


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def pose_frame(pose1: Array) -> Array:
    """Constants of objFunc's frame algebra for the fixed pose1, computed once per search:
    (dist, cos vec, sin vec, cos a, sin a, a), vec being the direction of pose1 from the origin."""
    ex, ey, ea = pose1[0], pose1[1], pose1[2]
    dist2 = math.sqrt(ex * ex + ey * ey)
    vec = 0.0
    if dist2 > 0.0:
        vec = math.acos(ex / dist2)
        if math.asin(ey / dist2) < 0:
            vec = -vec
    return np.array([dist2, math.cos(vec), math.sin(vec), math.cos(ea), math.sin(ea), ea])


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def curve_offset(frame: Array, x2: float, y2: float, a2: float) -> tuple[float, float, float]:
    """Offset that puts pose (x2, y2, a2) of curve 2 on pose1 (objFunc's frame algebra)."""
    # estPose1 is the origin, so its frame matrices are the identity
    dist2, cv, sv, ce, se, ea = frame[0], frame[1], frame[2], frame[3], frame[4], frame[5]
    # offsetR2 = buildMatrix(a2, backward); transVec2 = offsetR2 . (x2, y2)
    tvx = math.cos(a2) * x2 + math.sin(a2) * y2
    tvy = -math.sin(a2) * x2 + math.cos(a2) * y2
    nx, ny, na = -tvx, -tvy, -a2
    # R2t = transpose(buildMatrix(ea, backward)) = buildMatrix(ea, forward)
    t1x = ce * nx - se * ny
    t1y = se * nx + ce * ny
    # backR2 = buildMatrix(vec, backward)
    rvx = cv * t1x + sv * t1y
    rvy = -sv * t1x + cv * t1y
    rvx += dist2
    # foreR2 = buildMatrix(vec, forward)
    px = cv * rvx - sv * rvy
    py = sv * rvx + cv * rvy
    # the C code then maps this into the estPose1 frame, which is the identity
    return px, py, _normalize(ea + na)


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def objective(
    u: float,
    ang: float,
    pairs: Array,
    frame: Array,
    poses2: Array,
    ang_nom: float,
    ang_lim: float,
    u_high: float,
    u_low: float,
    ind_angle: bool,
    err: Array,
) -> tuple[float, float, float, float]:
    """(cost, offset x, offset y, offset theta) with ``frame = pose_frame(pose1)``; ``ind_angle``
    ignores ``ang`` (objFuncIndAngle); ``err`` is scratch space of at least N values."""
    if ind_angle:
        ang = ang_nom
    if u < 0.0:
        return PENALTY * (0.15 - u), 0.0, 0.0, 0.0
    if u > 1.0:
        return PENALTY * (u - 0.85), 0.0, 0.0, 0.0
    if u < u_low:
        return PENALTY * (u_low + 0.05 - u), 0.0, 0.0, 0.0
    if u > u_high:
        return PENALTY * (u - u_high + 0.05), 0.0, 0.0, 0.0
    if abs(ang - ang_nom) > ang_lim:
        return PENALTY * (abs(ang - ang_nom) - ang_lim + 0.05), 0.0, 0.0, 0.0
    x2, y2, a2 = _pose_at(poses2, u)
    a2off = frame[5] if ind_angle else a2 + ang
    ox, oy, oa = curve_offset(frame, x2, y2, a2off)
    return _cost(pairs, ox, oy, oa, err), ox, oy, oa


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def _f(x, pairs, frame, poses2, ang_nom, ang_lim, u_high, u_low, ind_angle, err):  # noqa: ANN001, ANN202
    return objective(
        x[0], x[1], pairs, frame, poses2, ang_nom, ang_lim, u_high, u_low, ind_angle, err
    )[0]


@njit(cache=True, error_model="numpy", fastmath={"contract"})
def nelder_mead(
    n: int,
    start: Array,
    step: Array,
    reqmin: float,
    konvge: int,
    kcount: int,
    pairs: Array,
    pose1: Array,
    poses2: Array,
    ang_nom: float,
    ang_lim: float,
    u_high: float,
    u_low: float,
    ind_angle: bool,
) -> tuple[Array, float, int, int, int]:
    """AS-47 Nelder-Mead with restarts, as ``nelmin`` in nelmin.h.

    ``start`` and the returned ``xmin`` have 2 entries; only the first ``n`` are searched, the
    rest are passed to the objective unchanged (``start``) or stay 0 (``xmin``), as in the C code.
    Returns (xmin, ynewlo, icount, numres, ifault).
    """
    ccoeff = 0.5
    ecoeff = 2.0
    eps = 0.001
    rcoeff = 1.0
    start = start.copy()
    xmin = np.zeros(2)
    p = np.zeros((n + 1, 2))
    pstar = start.copy()
    p2star = start.copy()
    pbar = np.zeros(2)
    y = np.zeros(n + 1)
    icount = 0
    numres = 0
    ifault = 0
    ynewlo = 0.0
    args = (
        pairs,
        pose_frame(pose1),
        poses2,
        ang_nom,
        ang_lim,
        u_high,
        u_low,
        ind_angle,
        np.empty(pairs.shape[1]),
    )
    jcount = konvge
    dn = float(n)
    nn = n + 1
    dnn = float(nn)
    dl = 1.0
    rq = reqmin * dn
    ilo = 0
    while True:
        for i in range(n):
            p[n, i] = start[i]
        y[n] = _f(start, *args)
        icount += 1
        for j in range(n):
            x = start[j]
            start[j] = start[j] + step[j] * dl
            for i in range(n):
                p[j, i] = start[i]
            y[j] = _f(start, *args)
            icount += 1
            start[j] = x
        ylo = y[0]
        ilo = 0
        for i in range(1, nn):
            if y[i] < ylo:
                ylo = y[i]
                ilo = i
        while True:
            if kcount <= icount:
                break
            ynewlo = y[0]
            ihi = 0
            for i in range(1, nn):
                if ynewlo < y[i]:
                    ynewlo = y[i]
                    ihi = i
            for i in range(n):
                z = 0.0
                for j in range(nn):
                    z = z + p[j, i]
                z = z - p[ihi, i]
                pbar[i] = z / dn
            for i in range(n):
                pstar[i] = pbar[i] + rcoeff * (pbar[i] - p[ihi, i])
            ystar = _f(pstar, *args)
            icount += 1
            if ystar < ylo:
                for i in range(n):
                    p2star[i] = pbar[i] + ecoeff * (pstar[i] - pbar[i])
                y2star = _f(p2star, *args)
                icount += 1
                if ystar < y2star:
                    for i in range(n):
                        p[ihi, i] = pstar[i]
                    y[ihi] = ystar
                else:
                    for i in range(n):
                        p[ihi, i] = p2star[i]
                    y[ihi] = y2star
            else:
                lcount = 0
                for i in range(nn):
                    if ystar < y[i]:
                        lcount += 1
                if 1 < lcount:
                    for i in range(n):
                        p[ihi, i] = pstar[i]
                    y[ihi] = ystar
                elif lcount == 0:
                    for i in range(n):
                        p2star[i] = pbar[i] + ccoeff * (p[ihi, i] - pbar[i])
                    y2star = _f(p2star, *args)
                    icount += 1
                    if y[ihi] < y2star:
                        for j in range(nn):
                            for i in range(n):
                                p[j, i] = (p[j, i] + p[ilo, i]) * 0.5
                                xmin[i] = p[j, i]
                            y[j] = _f(xmin, *args)
                            icount += 1
                        ylo = y[0]
                        ilo = 0
                        for i in range(1, nn):
                            if y[i] < ylo:
                                ylo = y[i]
                                ilo = i
                        continue
                    else:
                        for i in range(n):
                            p[ihi, i] = p2star[i]
                        y[ihi] = y2star
                elif lcount == 1:
                    for i in range(n):
                        p2star[i] = pbar[i] + ccoeff * (pstar[i] - pbar[i])
                    y2star = _f(p2star, *args)
                    icount += 1
                    if y2star <= ystar:
                        for i in range(n):
                            p[ihi, i] = p2star[i]
                        y[ihi] = y2star
                    else:
                        for i in range(n):
                            p[ihi, i] = pstar[i]
                        y[ihi] = ystar
            if y[ihi] < ylo:
                ylo = y[ihi]
                ilo = ihi
            jcount -= 1
            if 0 < jcount:
                continue
            if icount <= kcount:
                jcount = konvge
                z = 0.0
                for i in range(nn):
                    z = z + y[i]
                x = z / dnn
                z = 0.0
                for i in range(nn):
                    z = z + (y[i] - x) ** 2
                if z <= rq:
                    break
        for i in range(n):
            xmin[i] = p[ilo, i]
        ynewlo = y[ilo]
        if kcount < icount:
            ifault = 2
            break
        ifault = 0
        for i in range(n):
            dl = step[i] * eps
            xmin[i] = xmin[i] + dl
            z = _f(xmin, *args)
            icount += 1
            if z < ynewlo:
                ifault = 2
                break
            xmin[i] = xmin[i] - dl - dl
            z = _f(xmin, *args)
            icount += 1
            if z < ynewlo:
                ifault = 2
                break
            xmin[i] = xmin[i] + dl
        if ifault == 0:
            break
        for i in range(n):
            start[i] = xmin[i]
        dl = eps
        numres += 1
    return xmin, ynewlo, icount, numres, ifault
