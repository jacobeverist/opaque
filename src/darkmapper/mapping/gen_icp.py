#!/usr/bin/python

"""
2D Generalized ICP

WHAT:

This is a python implementation of the generalized ICP algorithm described in:
"Generalized-ICP", Aleksandr V. Segal, Dirk Haehnel, and Sebastian Thrun, In Robotics: Science and Systems 2009

Paper available on Aleksander Segal's personal website:
http://www.stanford.edu/~avsegal/

TO INSTALL:

This code requires 3 modules to be installed on your system.  Numpy, Scipy, and the Python NIPALS PCA module by Henning Risvik.

http://www.scipy.org/kk

http://numpy.scipy.org/

http://folk.uio.no/henninri/pca_module/


TO RUN:

To run the example program, simply execute this file from the command-line with the following command:
python gen_icp.py

Copy the main section to your own code to have a working implementation and include this file as a module.

This code is provided under the GNU General Public License, Version 3

Copyright 2009, by Jacob Everist
jacob.everist@gmail.com

http://jacobeverist.com/gen_icp

"""

import logging
import math
from copy import copy
from typing import Any

import numpy as np
import scipy
import scipy.linalg
import scipy.optimize

from darkmapper import output as run_output
from darkmapper.viz import debug_plots

from . import functions
from . import icp_compat as nelminICP
from .constants import CURVE_HIGH_VAR, CURVE_LOW_VAR, ICP_MAX_ITERATIONS
from .icp_compat import matchErrors, matchPairs, pairArray
from .icp_geometry import (
    addGPACVectorCovariance,
    closest_index,
    computeEnclosingCircle,
    computeOffset,
    dispPoint,
    isInCircle,
    xy_arrays,
)
from .legacy_pose import Pose
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)

numIterations = 0

_U_SET = [i * 0.01 for i in range(100)]
_SPLINES: dict[tuple, tuple] = {}


def _spline_samples(path, medial: bool) -> tuple:
    """Spline of ``path`` and what ``_global_icp2_setup`` samples from it, which depend only on
    the path: its poses at ``_U_SET``, its uniform samples (with point-to-line covariances for
    the medial axis) and their x, y. A particle batch fits the same few paths and medial axes
    many times, so they are kept per process. Callers must not modify them."""
    a = np.asarray(path, dtype=float)
    key = (medial, a.shape, a.tobytes())
    hit = _SPLINES.get(key)
    if hit is None:
        if len(_SPLINES) >= 256:  # one batch uses a few dozen
            _SPLINES.clear()
        spline = SplineFit(path)
        poses = spline.getUVecSet(_U_SET)
        samples = spline.getUniformSamples()
        if medial:
            samples = addGPACVectorCovariance(
                samples, high_var=CURVE_HIGH_VAR, low_var=CURVE_LOW_VAR
            )
        hit = (spline, poses, samples, [[p[0], p[1]] for p in samples])
        _SPLINES[key] = hit
    return hit


# displace the point by the offset plus modify it's covariance
# displace the point by the offset plus modify it's covariance


# displace the point by the offset only.  No covariance


# for point T*a, find the closest point b in B


def medialOverlapCostFunc(params, match_pairs, poses_1, poses_2, uHigh, uLow, u1):
    global numIterations

    currU = params[0]
    currAng = params[1]

    if currU < 0.0:
        return 1e5 * (0.15 - currU)
    if currU > 1.0:
        return 1e5 * (currU - 0.85)

    if currU < uLow:
        return 1e5 * (uLow + 0.05 - currU)
    if currU > uHigh:
        return 1e5 * (currU - uHigh + 0.05)

    # compute the point and angles from the parameters
    if u1 >= 1.0:
        pose1 = poses_1[-1]
    elif u1 < 0.0:
        pose1 = poses_1[0]
    else:
        pose1 = poses_1[int(u1 * 100)]

    if currU >= 1.0:
        pose2 = poses_2[-1]
    elif currU < 0.0:
        pose2 = poses_2[0]
    else:
        pose2 = poses_2[int(currU * 100)]

    point1 = [pose1[0], pose1[1]]
    point2 = [pose2[0], pose2[1]]
    ang1 = pose1[2]
    ang2 = pose2[2]

    offset = computeOffset(point1, point2, ang1, ang2 + currAng)

    # match error of every pair in one call (was computeMatchErrorP per pair)
    vals = matchErrors(offset, match_pairs)
    sum1 = sum(vals, 0.0)

    return sum1


def overlapHistogram(params, match_pairs, medialSpline1, medialSpline2, u1):

    global numIterations

    currU = params[0]
    currAng = params[1]

    # compute the point and angles from the paramters
    if u1 + 0.02 > 1.0:
        pose1 = medialSpline1.getUVecSet([0.98, 1.0])[0]
    elif u1 < 0.0:
        pose1 = medialSpline1.getUVecSet([0.0, 0.02])[0]
    else:
        pose1 = medialSpline1.getUVecSet([u1, u1 + 0.02])[0]

    if currU + 0.02 > 1.0:
        pose2 = medialSpline2.getUVecSet([0.98, 1.0])[0]
    elif currU < 0.0:
        pose2 = medialSpline2.getUVecSet([0.0, 0.02])[0]
    else:
        pose2 = medialSpline2.getUVecSet([currU, currU + 0.02])[0]

    point1 = [pose1[0], pose1[1]]
    point2 = [pose2[0], pose2[1]]
    ang1 = pose1[2]
    ang2 = pose2[2]

    offset = computeOffset(point1, point2, ang1, ang2 + currAng)

    vals = []
    for pair in match_pairs:
        a = pair[0]
        b = pair[1]

        ax = a[0]
        ay = a[1]
        bx = b[0]
        by = b[1]

        xd = offset[0]
        yd = offset[1]
        theta = offset[2]

        tx = ax * math.cos(theta) - ay * math.sin(theta) + xd
        ty = ax * math.sin(theta) + ay * math.cos(theta) + yd
        dx = bx - tx
        dy = by - ty

        val = math.sqrt(dx * dx + dy * dy)

        vals.append(val)

    lowCount = 0
    midCount = 0
    highCount = 0
    for val in vals:
        if val < 0.2:
            lowCount += 1
        elif val >= 0.2 and val <= 0.7:
            midCount += 1
        else:
            highCount += 1

    return lowCount, midCount, highCount


# check if a point is contained in a circle


# check if a point is contained in the polygon, use radius and center to quicken check


def _overlap_icp_setup(
    estPose1,
    initGuess,
    medialPoints1,
    medialPoints2,
    inPlace,
    uRange,
):
    """Splines, sample poses, rails, initial offset and points for overlapICP."""
    global numIterations
    u1 = initGuess[0]
    u2 = initGuess[1]

    currU = u2
    currAng = initGuess[2]
    medialSpline1 = SplineFit(medialPoints1)
    medialSpline2 = SplineFit(medialPoints2)

    poses_1 = medialSpline1.getUVecSet(_U_SET)
    poses_2 = medialSpline2.getUVecSet(_U_SET)

    if u1 >= 1.0:
        pose1 = poses_1[-1]
    elif u1 < 0.0:
        pose1 = poses_1[0]
    else:
        pose1 = poses_1[int(u1 * 100)]

    if currU >= 1.0:
        pose2 = poses_2[-1]
    elif currU < 0.0:
        pose2 = poses_2[0]
    else:
        pose2 = poses_2[int(currU * 100)]

    uHigh = medialSpline2.getUOfDist(u2, uRange, distIter=0.001)
    uLow = medialSpline2.getUOfDist(u2, -uRange, distIter=0.001)

    if inPlace:
        uHigh = u2 + 0.08
        uLow = u2 - 0.08

    point1 = [pose1[0], pose1[1]]
    point2 = [pose2[0], pose2[1]]
    ang1 = pose1[2]
    ang2 = pose2[2]

    offset = computeOffset(point1, point2, ang1, ang2 + currAng)

    costThresh = 0.004
    minMatchDist = 2.0
    lastCost = 1e100

    startIteration = numIterations

    # set the initial guess

    # sample a series of points from the medial curves
    # augment points with point-to-line covariances
    # treat the points with the point-to-line constraint
    points1 = addGPACVectorCovariance(
        medialSpline1.getUniformSamples(), high_var=CURVE_HIGH_VAR, low_var=CURVE_LOW_VAR
    )
    points2 = addGPACVectorCovariance(
        medialSpline2.getUniformSamples(), high_var=CURVE_HIGH_VAR, low_var=CURVE_LOW_VAR
    )

    # transform pose 2 by initial offset guess
    # transform the new pose
    points2_offset = []
    for p in points2:
        result = dispPoint(p, offset)
        points2_offset.append(result)

    poly1 = []
    for p in points1:
        poly1.append([p[0], p[1]])
    return (
        u1,
        u2,
        currU,
        currAng,
        medialSpline1,
        medialSpline2,
        poses_1,
        poses_2,
        uHigh,
        uLow,
        point1,
        point2,
        offset,
        costThresh,
        minMatchDist,
        lastCost,
        startIteration,
        points1,
        points2,
        poly1,
    )


def _overlap_icp_match_pairs(
    points1,
    points2,
    poly1,
    offset,
    minMatchDist,
):
    """Match pairs between the points of the first curve and the offset second curve."""
    match_pairs = []

    # transform the target Hull with the latest offset
    points2_offset = []
    for p in points2:
        result = dispPoint(p, offset)
        points2_offset.append(result)

    # transformed points without associated covariance
    poly2 = []
    for p in points2_offset:
        poly2.append([p[0], p[1]])

    # get the circles and radii
    radius2, center2 = computeEnclosingCircle(points2_offset)
    radius1, center1 = computeEnclosingCircle(points1)
    xs1, ys1 = xy_arrays(points1)
    xs2, ys2 = xy_arrays(points2_offset)

    for i in range(len(points2_offset)):
        p_2 = poly2[i]

        if isInCircle(p_2, radius1, center1):
            # for every transformed point of A, find it's closest neighbor in B
            i_1, minDist = closest_index(xs1, ys1, p_2[0], p_2[1])
            p_1 = copy(points1[i_1])

            if minDist <= minMatchDist:
                # add to the list of match pairs less than 1.0 distance apart
                # keep A points and covariances untransformed
                C2 = points2[i][2]
                C1 = p_1[2]

                # we store the untransformed point, but the transformed
                # covariance of the A point
                match_pairs.append([points2[i], p_1, C2, C1])

    for i in range(len(points1)):
        p_1 = poly1[i]

        if isInCircle(p_1, radius2, center2):
            # for every point of B, find it's closest neighbor in transformed A
            i_2, minDist = closest_index(xs2, ys2, p_1[0], p_1[1])

            if minDist <= minMatchDist:
                # add to the list of match pairs less than 1.0 distance apart
                # keep A points and covariances untransformed
                C2 = points2[i_2][2]

                C1 = points1[i][2]

                # we store the untransformed point, but the transformed
                # covariance of the A point
                match_pairs.append([points2[i_2], points1[i], C2, C1])
    return match_pairs


def _overlap_icp_step(
    newU,
    newAng,
    newCost,
    u1,
    medialSpline1,
    medialSpline2,
    inPlace,
):
    """New (angle, U, cost, offset, point1, point2) from the minimizer's (U, angle) and cost."""
    # set the current parameters
    currAng = functions.normalizeAngle(newAng)
    currU = newU

    if inPlace:
        logger.debug(
            "%s %s %s %s %s %s", "currU =", currU, "currAng =", currAng, "newCost =", newCost
        )

    # compute offset from newU and newAng

    if u1 + 0.02 > 1.0:
        pose1 = medialSpline1.getUVecSet([0.98, 1.0])[0]
    elif u1 < 0.0:
        pose1 = medialSpline1.getUVecSet([0.0, 0.02])[0]
    else:
        pose1 = medialSpline1.getUVecSet([u1, u1 + 0.02])[0]

    if currU + 0.02 > 1.0:
        pose2 = medialSpline2.getUVecSet([0.98, 1.0])[0]
    elif currU < 0.0:
        pose2 = medialSpline2.getUVecSet([0.0, 0.02])[0]
    else:
        pose2 = medialSpline2.getUVecSet([currU, currU + 0.02])[0]

    point1 = [pose1[0], pose1[1]]
    point2 = [pose2[0], pose2[1]]
    ang1 = pose1[2]
    ang2 = pose2[2]

    newOffset = computeOffset(point1, point2, ang1, ang2 + currAng)

    return currAng, currU, newCost, newOffset, point1, point2


def _overlap_icp_fmin(currU, currAng, match_pairs, poses_1, poses_2, uHigh, uLow, u1):
    """Minimize the overlap cost over (U, angle) with scipy's Nelder-Mead from the current
    (U, angle): the minimizer of overlapICP."""
    newParam = scipy.optimize.fmin(
        medialOverlapCostFunc,
        [currU, currAng],
        (match_pairs, poses_1, poses_2, uHigh, uLow, u1),
        disp=0,
    )
    newCost = medialOverlapCostFunc(
        [newParam[0], newParam[1]], match_pairs, poses_1, poses_2, uHigh, uLow, u1
    )
    return newParam[0], newParam[1], newCost


def _overlap_icp_icpmin(initGuess, match_pairs, poses_1, poses_2, uHigh, uLow):
    """Minimize with ``nelminICP.ICPmin`` from the initial guess: the minimizer of
    overlapICP_GPU2."""
    # the 12 fields of each pair (a, Ca, b, Cb) as the (12, N) array ICPmin takes
    flatMatchPairs = pairArray(match_pairs)
    c_poses_1 = [item for sublist in poses_1 for item in sublist]
    c_poses_2 = [item for sublist in poses_2 for item in sublist]
    newParam, newCost = nelminICP.ICPmin(
        flatMatchPairs,
        len(match_pairs),
        initGuess,
        uHigh,
        uLow,
        c_poses_1,
        c_poses_2,
        len(poses_1),
    )
    return newParam[0], newParam[1], newCost


def _overlap_icp_loop(
    estPose1,
    initGuess,
    medialPoints1,
    medialPoints2,
    inPlace,
    uRange,
    minimize,
):
    """The ICP iteration of overlapICP and overlapICP_GPU2: match pairs, minimize, new offset,
    until the cost change is below the threshold.

    ``minimize(currU, currAng, match_pairs, poses_1, poses_2, uHigh, uLow)`` returns the new
    (U, angle, cost). Returns the final state, a dict of the loop's variables."""
    global numIterations

    (
        u1,
        u2,
        currU,
        currAng,
        medialSpline1,
        medialSpline2,
        poses_1,
        poses_2,
        uHigh,
        uLow,
        point1,
        point2,
        offset,
        costThresh,
        minMatchDist,
        lastCost,
        startIteration,
        points1,
        points2,
        poly1,
    ) = _overlap_icp_setup(estPose1, initGuess, medialPoints1, medialPoints2, inPlace, uRange)

    while True:
        match_pairs = _overlap_icp_match_pairs(points1, points2, poly1, offset, minMatchDist)

        newU, newAng, newCost = minimize(currU, currAng, match_pairs, poses_1, poses_2, uHigh, uLow)
        currAng, currU, newCost, offset, point1, point2 = _overlap_icp_step(
            newU, newAng, newCost, u1, medialSpline1, medialSpline2, inPlace
        )

        # check for convergence condition, different between last and current cost is
        # below threshold
        if (
            abs(lastCost - newCost) < costThresh
            or (numIterations - startIteration) > ICP_MAX_ITERATIONS
        ):
            break

        # update after check for termination condition
        lastCost = newCost

        numIterations += 1

    return locals()


def overlapICP(
    estPose1,
    initGuess,
    medialPoints1,
    medialPoints2,
    rootPose1,
    rootPose2,
    inPlace=False,
    uRange=1.5,
):
    def minimize(currU, currAng, match_pairs, poses_1, poses_2, uHigh, uLow):
        return _overlap_icp_fmin(currU, currAng, match_pairs, poses_1, poses_2, uHigh, uLow, u1)

    u1 = initGuess[0]

    v = _overlap_icp_loop(
        estPose1,
        initGuess,
        medialPoints1,
        medialPoints2,
        inPlace,
        uRange,
        minimize,
    )

    histogram = overlapHistogram(
        [v["currU"], v["currAng"]], v["match_pairs"], v["medialSpline1"], v["medialSpline2"], u1
    )

    offset = v["offset"]
    offset[2] = functions.normalizeAngle(offset[2])
    return offset, histogram


def overlapICP_GPU2(
    estPose1,
    initGuess,
    medialPoints1,
    medialPoints2,
    rootPose1,
    rootPose2,
    inPlace=False,
    n1: Any = 0,
    n2: Any = 0,
    uRange=1.5,
):

    def minimize(currU, currAng, match_pairs, poses_1, poses_2, uHigh, uLow):
        return _overlap_icp_icpmin(initGuess, match_pairs, poses_1, poses_2, uHigh, uLow)

    v = _overlap_icp_loop(
        estPose1, initGuess, medialPoints1, medialPoints2, inPlace, uRange, minimize
    )
    u1 = v["u1"]
    currU = v["currU"]
    currAng = v["currAng"]
    offset = v["offset"]
    poly1 = v["poly1"]
    points2 = v["points2"]
    point1 = v["point1"]
    point2 = v["point2"]

    if run_output.plots:
        debug_plots.overlap_icp_gpu2(
            estPose1,
            rootPose1,
            rootPose2,
            offset,
            poly1,
            points2,
            point1,
            point2,
            currAng,
            inPlace,
            n1,
            n2,
        )

    histogram = overlapHistogram(
        [currU, currAng], v["match_pairs"], v["medialSpline1"], v["medialSpline2"], u1
    )

    offset[2] = functions.normalizeAngle(offset[2])
    return offset, histogram


def _global_icp2_setup(
    initGuess,
    globalPath,
    medialPoints,
    arcLimit,
):
    """Splines, sample poses, initial offset and match points for globalPathToNodeOverlapICP2."""
    u1 = initGuess[0]
    u2 = initGuess[1]
    u3 = u1

    currU = u3
    currAng = initGuess[2]

    globalSpline, poses_1, globalPoints, globalPoly = _spline_samples(globalPath, False)
    medialSpline, poses_2, points, medialPoly = _spline_samples(medialPoints, True)

    uHigh = globalSpline.getUOfDist(u3, arcLimit, distIter=0.001)
    uLow = globalSpline.getUOfDist(u3, -arcLimit, distIter=0.001)

    # keep the rails within the range of u parameterization
    if uHigh >= 1.0:
        uHigh = 1.0

    if uLow <= 0.0:
        uLow = 0.0

    logger.debug(
        "%s %s %s %s %s %s %s %s",
        "u1,u2,u3,uHigh,uLow,currU,currAng:",
        u1,
        u2,
        u3,
        uHigh,
        uLow,
        currU,
        currAng,
    )

    if u1 >= 1.0:
        pose1 = poses_1[-1]
    elif u1 < 0.0:
        pose1 = poses_1[0]
    else:
        pose1 = poses_1[int(u1 * 100)]

    if u2 >= 1.0:
        pose2 = poses_2[-1]
    elif u2 < 0.0:
        pose2 = poses_2[0]
    else:
        pose2 = poses_2[int(u2 * 100)]

    point1 = [pose1[0], pose1[1]]
    point2 = [pose2[0], pose2[1]]
    ang1 = pose1[2]
    ang2 = pose2[2]

    toLocalOffset = computeOffset(point2, point1, ang2, ang1 + currAng)
    poseRoot = Pose([0.0, 0.0, 0.0])
    deOffset = poseRoot.doInverse(toLocalOffset)

    p3Origin = Pose(toLocalOffset)
    p3Restore = Pose(deOffset)
    poses_3 = p3Origin.convertLocalOffsetsToGlobal(poses_1)
    localPathPoints = p3Origin.convertLocalOffsetsToGlobal(globalPoints)

    localPathPoints = addGPACVectorCovariance(
        localPathPoints, high_var=CURVE_HIGH_VAR, low_var=CURVE_LOW_VAR
    )

    if u3 >= 1.0:
        pose3 = poses_3[-1]
    elif u3 < 0.0:
        pose3 = poses_3[0]
    else:
        pose3 = poses_3[int(u3 * 100)]

    point3 = [pose3[0], pose3[1]]
    point2 = [pose2[0], pose2[1]]
    ang3 = pose3[2]
    ang2 = pose2[2]

    currPose = computeOffset(point2, point3, ang2, ang3 + currAng)

    # transform the new pose

    costThresh = 0.004
    lastCost = 1e100

    startIteration = numIterations

    # sample a series of points from the medial curves
    # augment points with point-to-line covariances
    # treat the points with the point-to-line constraint
    return (
        u1,
        u2,
        currU,
        currAng,
        uHigh,
        uLow,
        poses_1,
        poses_2,
        poses_3,
        pose1,
        pose2,
        pose3,
        deOffset,
        p3Restore,
        localPathPoints,
        currPose,
        costThresh,
        lastCost,
        startIteration,
        points,
        globalPoly,
        medialPoly,
    )


def _global_icp2_iterate(
    minMatchDist,
    u2,
    currU,
    currAng,
    uHigh,
    uLow,
    poses_1,
    poses_2,
    poses_3,
    pose2,
    pose3,
    p3Restore,
    localPathPoints,
    points,
    medialPoly,
    currPose,
    costThresh,
    lastCost,
    startIteration,
):
    """Run the ICP iterations until the cost converges."""
    global numIterations
    px = np.array([p[0] for p in localPathPoints], dtype=float)
    py = np.array([p[1] for p in localPathPoints], dtype=float)
    c_poses_2 = [item for sublist in poses_2 for item in sublist]
    c_poses_3 = [item for sublist in poses_3 for item in sublist]
    while True:
        # transform the path points with the latest offset; matchPairs reads only their x, y
        # (dispPoint's arithmetic, without the covariance)
        c, s = math.cos(currPose[2]), math.sin(currPose[2])
        offset_xy = np.column_stack((px * c - py * s + currPose[0], px * s + py * c + currPose[1]))
        match_pairs = matchPairs(localPathPoints, offset_xy, points, minMatchDist)

        # the 12 fields of each pair (a, Ca, b, Cb) as the (12, N) array ICPmin takes
        flatMatchPairs = pairArray(match_pairs)

        newParam, newCost = nelminICP.ICPmin(
            flatMatchPairs,
            len(match_pairs),
            [u2, currU, currAng],
            uHigh,
            uLow,
            c_poses_2,
            c_poses_3,
            len(poses_2),
        )

        logger.debug("%s %s", "newCost =", newCost)

        newU = newParam[0]
        newAng = newParam[1]

        # set the current parameters
        currAng = functions.normalizeAngle(newAng)
        currU = newU

        if currU >= 1.0:
            pose3 = poses_3[-1]
        elif currU < 0.0:
            pose3 = poses_3[0]
        else:
            pose3 = poses_3[int(currU * 100)]

        point3 = [pose3[0], pose3[1]]
        point2 = [pose2[0], pose2[1]]
        ang3 = pose3[2]
        ang2 = pose2[2]

        currPose = computeOffset(point2, point3, ang2, ang3 + currAng)

        # check for convergence condition, different between last and current cost is
        # below threshold

        isTerminate = False
        if (
            abs(lastCost - newCost) < costThresh
            or (numIterations - startIteration) > ICP_MAX_ITERATIONS
        ):
            isTerminate = True
            logger.debug(
                "%s %s %s %s %s",
                "terminating globalOverlap_GPU2:",
                lastCost,
                newCost,
                costThresh,
                numIterations - startIteration,
            )

        # update after check for termination condition
        lastCost = newCost

        numIterations += 1

        doPoseOffset = Pose(currPose)
        unPoseOffset = doPoseOffset.doInverse(currPose)
        doUnPoseOffset = Pose(unPoseOffset)

        if isTerminate:
            break
    return (
        currPose,
        currAng,
        currU,
        newCost,
        match_pairs,
        flatMatchPairs,
        c_poses_2,
        c_poses_3,
        pose3,
        doUnPoseOffset,
        unPoseOffset,
    )


def globalPathToNodeOverlapICP2(
    initGuess,
    globalPath,
    medialPoints,
    minMatchDist=1.0,
    arcLimit=0.5,
):
    (
        u1,
        u2,
        currU,
        currAng,
        uHigh,
        uLow,
        poses_1,
        poses_2,
        poses_3,
        pose1,
        pose2,
        pose3,
        deOffset,
        p3Restore,
        localPathPoints,
        currPose,
        costThresh,
        lastCost,
        startIteration,
        points,
        globalPoly,
        medialPoly,
    ) = _global_icp2_setup(initGuess, globalPath, medialPoints, arcLimit)

    (
        currPose,
        currAng,
        currU,
        newCost,
        match_pairs,
        flatMatchPairs,
        c_poses_2,
        c_poses_3,
        pose3,
        doUnPoseOffset,
        unPoseOffset,
    ) = _global_icp2_iterate(
        minMatchDist,
        u2,
        currU,
        currAng,
        uHigh,
        uLow,
        poses_1,
        poses_2,
        poses_3,
        pose2,
        pose3,
        p3Restore,
        localPathPoints,
        points,
        medialPoly,
        currPose,
        costThresh,
        lastCost,
        startIteration,
    )

    pLocal = doUnPoseOffset.convertLocalOffsetToGlobal([0.0, 0.0, 0.0])
    resultPose = p3Restore.convertLocalOffsetToGlobal(pLocal)

    return resultPose, newCost, len(match_pairs), currAng, currU
