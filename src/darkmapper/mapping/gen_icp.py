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

import matplotlib.pyplot as plt
import pylab
import scipy
import scipy.linalg
import scipy.optimize

from darkmapper import output as run_output

from . import functions
from . import icp_compat as nelminICP
from .functions import logFunction
from .icp_compat import matchErrors, matchPairs, shapeCostC
from .icp_geometry import (
    addGPACVectorCovariance,
    closest_index,
    computeEnclosingCircle,
    computeOffset,
    dispOffset,
    dispPoint,
    findClosestPointInA,
    isInCircle,
    xy_arrays,
)
from .legacy_pose import Pose
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)

numIterations = 0
globalPlotCount = 0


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
        pair[2]
        pair[3]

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


@logFunction
def overlapICP(
    estPose1,
    initGuess,
    medialPoints1,
    medialPoints2,
    rootPose1,
    rootPose2,
    inPlace=False,
    plotIter=False,
    n1=0,
    n2=0,
    uRange=1.5,
):

    global numIterations

    u1 = initGuess[0]
    u2 = initGuess[1]

    currU = u2
    currAng = initGuess[2]
    medialSpline1 = SplineFit(medialPoints1, smooth=0.1)
    medialSpline2 = SplineFit(medialPoints2, smooth=0.1)

    uSet = [i * 0.01 for i in range(100)]
    poses_1 = medialSpline1.getUVecSet(uSet)
    poses_2 = medialSpline2.getUVecSet(uSet)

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
    poseOrigin = Pose(estPose1)

    # sample a series of points from the medial curves
    # augment points with point-to-line covariances
    # treat the points with the point-to-line constraint
    points1 = addGPACVectorCovariance(
        medialSpline1.getUniformSamples(), high_var=0.05, low_var=0.001
    )
    points2 = addGPACVectorCovariance(
        medialSpline2.getUniformSamples(), high_var=0.05, low_var=0.001
    )

    # transform pose 2 by initial offset guess
    # transform the new pose
    points2_offset = []
    for p in points2:
        result = dispPoint(p, offset)
        points2_offset.append(result)

    # kdInput1 = []
    # for i in range(0,len(points1)):
    # 	p_1 = points1[i]
    # 	kdInput1.append(p_1[0:2])
    # kdTree1 = cKDTree(array(kdInput1))

    poly1 = []
    for p in points1:
        poly1.append([p[0], p[1]])

    while True:
        # find the matching pairs
        match_pairs = []

        # transform the target Hull with the latest offset
        points2_offset = []
        for p in points2:
            result = dispPoint(p, offset)
            # result = dispPointWithAngle(p, offset)
            points2_offset.append(result)

        # transformed points without associated covariance
        poly2 = []
        for p in points2_offset:
            poly2.append([p[0], p[1]])

        # get the circles and radii
        radius2, center2 = computeEnclosingCircle(points2_offset)
        radius1, center1 = computeEnclosingCircle(points1)

        for i in range(len(points2_offset)):
            p_2 = poly2[i]

            if isInCircle(p_2, radius1, center1):
                # for every transformed point of A, find it's closest neighbor in B
                # p_1, minDist = findClosestPointInB(points1, p_2, [0.0,0.0,0.0])
                p_1, i_1, minDist = findClosestPointInA(points1, p_2)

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
                p_2, i_2, minDist = findClosestPointInA(points2_offset, p_1)

                if minDist <= minMatchDist:
                    # add to the list of match pairs less than 1.0 distance apart
                    # keep A points and covariances untransformed
                    C2 = points2[i_2][2]

                    C1 = points1[i][2]

                    # we store the untransformed point, but the transformed
                    # covariance of the A point
                    match_pairs.append([points2[i_2], points1[i], C2, C1])

        if plotIter:
            # set the origin of pose 1
            poseOrigin = Pose(estPose1)

            pylab.clf()
            pylab.axes()
            match_global = []

            for pair in match_pairs:
                p1 = pair[0]
                p2 = pair[1]

                p1_o = dispOffset(p1, offset)

                p1_g = poseOrigin.convertLocalToGlobal(p1_o)
                p2_g = poseOrigin.convertLocalToGlobal(p2)
                match_global.append([p1_g, p2_g])

            draw_matches(match_global, [0.0, 0.0, 0.0])

            xP = []
            yP = []
            for b in poly1:
                p1 = poseOrigin.convertLocalToGlobal(b)

                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

            xP = []
            yP = []
            for b in points2:
                p = [b[0], b[1]]
                p = dispOffset(p, offset)

                p1 = poseOrigin.convertLocalToGlobal(p)
                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

            point2_trans = dispOffset(point2, offset)
            p1 = poseOrigin.convertLocalToGlobal(point1)
            p2 = poseOrigin.convertLocalToGlobal(point2_trans)

            xP = [p1[0], p2[0]]
            yP = [p1[1], p2[1]]
            pylab.scatter(xP, yP, color="b")

            gpac2_trans = dispOffset(rootPose1, offset)
            gpac1 = poseOrigin.convertLocalToGlobal(rootPose2)
            gpac2 = poseOrigin.convertLocalToGlobal(gpac2_trans)

            xP = [gpac1[0], gpac2[0]]
            yP = [gpac1[1], gpac2[1]]
            pylab.scatter(xP, yP, color="r")

            plotEnv()

            lowCount, midCount, highCount = overlapHistogram(
                [currU, currAng], match_pairs, medialSpline1, medialSpline2, u1
            )
            if run_output.plots:
                pylab.title(
                    "%s %s, ang = %1.3f, hist = %d %d %d"
                    % (repr(n1), repr(n2), currAng, lowCount, midCount, highCount)
                )
                pylab.xlim(estPose1[0] - 4, estPose1[0] + 4)
                pylab.ylim(estPose1[1] - 3, estPose1[1] + 3)
                pylab.savefig("ICP_plot_%06u_0.png" % numIterations)
            pylab.clf()

        newParam = scipy.optimize.fmin(
            medialOverlapCostFunc,
            [currU, currAng],
            (match_pairs, poses_1, poses_2, uHigh, uLow, u1),
            disp=0,
        )
        newU = newParam[0]
        newAng = newParam[1]

        # get the current cost
        newCost = medialOverlapCostFunc(
            [newU, newAng], match_pairs, poses_1, poses_2, uHigh, uLow, u1
        )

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

        # save the current offset and cost
        offset = newOffset

        # check for convergence condition, different between last and current cost is
        # below threshold
        if abs(lastCost - newCost) < costThresh or (numIterations - startIteration) > 10:
            break

        # update after check for termination condition
        lastCost = newCost

        # optionally draw the position of the points in current transform
        if plotIter:
            # set the origin of pose 1
            poseOrigin = Pose(estPose1)

            pylab.clf()
            pylab.axes()
            match_global = []

            for pair in match_pairs:
                p1 = pair[0]
                p2 = pair[1]

                p1_o = dispOffset(p1, offset)

                p1_g = poseOrigin.convertLocalToGlobal(p1_o)
                p2_g = poseOrigin.convertLocalToGlobal(p2)
                match_global.append([p1_g, p2_g])

            draw_matches(match_global, [0.0, 0.0, 0.0])

            xP = []
            yP = []
            for b in poly1:
                p1 = poseOrigin.convertLocalToGlobal(b)

                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

            xP = []
            yP = []
            for b in points2:
                p = [b[0], b[1]]
                p = dispOffset(p, offset)

                p1 = poseOrigin.convertLocalToGlobal(p)
                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

            point2_trans = dispOffset(point2, offset)
            p1 = poseOrigin.convertLocalToGlobal(point1)
            p2 = poseOrigin.convertLocalToGlobal(point2_trans)

            xP = [p1[0], p2[0]]
            yP = [p1[1], p2[1]]

            pylab.scatter(xP, yP, color="b")

            gpac2_trans = dispOffset(rootPose1, offset)
            gpac1 = poseOrigin.convertLocalToGlobal(rootPose2)
            gpac2 = poseOrigin.convertLocalToGlobal(gpac2_trans)

            xP = [gpac1[0], gpac2[0]]
            yP = [gpac1[1], gpac2[1]]
            pylab.scatter(xP, yP, color="r")

            plotEnv()

            lowCount, midCount, highCount = overlapHistogram(
                [currU, currAng], match_pairs, medialSpline1, medialSpline2, u1
            )
            if run_output.plots:
                pylab.title(
                    "%s %s, ang = %1.3f, hist = %d %d %d"
                    % (repr(n1), repr(n2), currAng, lowCount, midCount, highCount)
                )
                pylab.xlim(estPose1[0] - 4, estPose1[0] + 4)
                pylab.ylim(estPose1[1] - 3, estPose1[1] + 3)
                pylab.savefig("ICP_plot_%06u_1.png" % numIterations)
            pylab.clf()

        numIterations += 1

        # reduce the minMatch distance for each step down to a floor value

    histogram = overlapHistogram([currU, currAng], match_pairs, medialSpline1, medialSpline2, u1)

    offset[2] = functions.normalizeAngle(offset[2])
    return offset, histogram


@logFunction
def overlapICP_GPU2(
    estPose1,
    initGuess,
    medialPoints1,
    medialPoints2,
    rootPose1,
    rootPose2,
    inPlace=False,
    plotIter=False,
    n1=0,
    n2=0,
    uRange=1.5,
):

    global numIterations
    global globalPlotCount

    u1 = initGuess[0]
    u2 = initGuess[1]

    currU = u2
    currAng = initGuess[2]
    medialSpline1 = SplineFit(medialPoints1, smooth=0.1)
    medialSpline2 = SplineFit(medialPoints2, smooth=0.1)

    uSet = [i * 0.01 for i in range(100)]
    poses_1 = medialSpline1.getUVecSet(uSet)
    poses_2 = medialSpline2.getUVecSet(uSet)

    uHigh = medialSpline2.getUOfDist(u2, uRange, distIter=0.001)
    uLow = medialSpline2.getUOfDist(u2, -uRange, distIter=0.001)

    if inPlace:
        uHigh = u2 + 0.08
        uLow = u2 - 0.08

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

    costThresh = 0.004
    minMatchDist = 2.0
    lastCost = 1e100

    startIteration = numIterations

    # set the initial guess
    poseOrigin = Pose(estPose1)

    # sample a series of points from the medial curves
    # augment points with point-to-line covariances
    # treat the points with the point-to-line constraint

    points1 = addGPACVectorCovariance(
        medialSpline1.getUniformSamples(), high_var=0.05, low_var=0.001
    )
    points2 = addGPACVectorCovariance(
        medialSpline2.getUniformSamples(), high_var=0.05, low_var=0.001
    )

    # transform pose 2 by initial offset guess
    # transform the new pose
    points2_offset = []
    for p in points2:
        result = dispPoint(p, offset)
        points2_offset.append(result)

    # kdInput1 = []
    # for i in range(0,len(points1)):
    # 	p_1 = points1[i]
    # 	kdInput1.append(p_1[0:2])
    # kdTree1 = cKDTree(array(kdInput1))

    poly1 = []
    for p in points1:
        poly1.append([p[0], p[1]])

    # points1 does not change in the loop
    xs1, ys1 = xy_arrays(points1)
    radius1, center1 = computeEnclosingCircle(points1)

    while True:
        # find the matching pairs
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
        xs2, ys2 = xy_arrays(points2_offset)

        for i in range(len(points2_offset)):
            p_2 = poly2[i]

            if isInCircle(p_2, radius1, center1):
                # for every transformed point of A, find it's closest neighbor in B
                # p_1, minDist = findClosestPointInB(points1, p_2, [0.0,0.0,0.0])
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

        flatMatchPairs = []
        for pair in match_pairs:
            p1 = pair[0]
            p2 = pair[1]
            C1 = pair[2]
            C2 = pair[3]

            flatMatchPairs.append(p1[0])
            flatMatchPairs.append(p1[1])
            flatMatchPairs.append(C1[0][0])
            flatMatchPairs.append(C1[0][1])
            flatMatchPairs.append(C1[1][0])
            flatMatchPairs.append(C1[1][1])
            flatMatchPairs.append(p2[0])
            flatMatchPairs.append(p2[1])
            flatMatchPairs.append(C2[0][0])
            flatMatchPairs.append(C2[0][1])
            flatMatchPairs.append(C2[1][0])
            flatMatchPairs.append(C2[1][1])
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

        newU = newParam[0]
        newAng = newParam[1]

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

        # save the current offset and cost
        offset = newOffset

        # check for convergence condition, different between last and current cost is
        # below threshold
        if abs(lastCost - newCost) < costThresh or (numIterations - startIteration) > 10:
            break

        # update after check for termination condition
        lastCost = newCost

        numIterations += 1

    if plotIter:
        # set the origin of pose 1
        poseOrigin = Pose(estPose1)

        fig1 = pylab.figure(1)
        fig1.clf()

        axes2 = fig1.add_subplot(111)

        xP = []
        yP = []
        for b in poly1:
            p1 = poseOrigin.convertLocalToGlobal(b)

            xP.append(p1[0])
            yP.append(p1[1])

        axes2.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

        xP = []
        yP = []
        for b in points2:
            p = [b[0], b[1]]
            p = dispOffset(p, offset)

            p1 = poseOrigin.convertLocalToGlobal(p)
            xP.append(p1[0])
            yP.append(p1[1])

        axes2.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

        point2_trans = dispOffset(point2, offset)
        p1 = poseOrigin.convertLocalToGlobal(point1)
        p2 = poseOrigin.convertLocalToGlobal(point2_trans)

        xP = [p1[0], p2[0]]
        yP = [p1[1], p2[1]]
        axes2.scatter(xP, yP, color="b")

        gpac2_trans = dispOffset(rootPose1, offset)
        gpac1 = poseOrigin.convertLocalToGlobal(rootPose2)
        gpac2 = poseOrigin.convertLocalToGlobal(gpac2_trans)

        xP = [gpac1[0], gpac2[0]]
        yP = [gpac1[1], gpac2[1]]
        axes2.scatter(xP, yP, color="r")

        plotEnv(axes2)

        if run_output.plots:
            axes2.set_title(
                "%s %s, ang = %1.3f, inplace=%d" % (repr(n1), repr(n2), currAng, inPlace)
            )
            axes2.set_xlim(estPose1[0] - 4, estPose1[0] + 4)
            axes2.set_ylim(estPose1[1] - 3, estPose1[1] + 3)
            fig1.savefig("ICP_plot_%06u_%06u_%06u.png" % (n1, n2, globalPlotCount))
        globalPlotCount += 1
        pylab.clf()
        pylab.figure(1)

        numIterations += 1

    histogram = overlapHistogram([currU, currAng], match_pairs, medialSpline1, medialSpline2, u1)

    offset[2] = functions.normalizeAngle(offset[2])
    return offset, histogram


@logFunction
def globalOverlapICP_GPU2(
    initGuess, globalPath, medialPoints, plotIter=False, n1=0, n2=0, minMatchDist=1.0, arcLimit=0.5
):

    global numIterations
    global globalPlotCount

    u1 = initGuess[0]
    u2 = initGuess[1]

    uHigh = u2 + 0.2
    uLow = u2 - 0.2

    currU = u2
    currAng = initGuess[2]

    globalSpline = SplineFit(globalPath, smooth=0.1)
    medialSpline = SplineFit(medialPoints, smooth=0.1)

    uSet = [i * 0.01 for i in range(100)]
    poses_1 = globalSpline.getUVecSet(uSet)
    poses_2 = medialSpline.getUVecSet(uSet)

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

    currPose = computeOffset(point1, point2, ang1, ang2 + currAng)

    costThresh = 0.004
    lastCost = 1e100

    startIteration = numIterations

    # set the initial guess

    # sample a series of points from the medial curves
    # augment points with point-to-line covariances
    # treat the points with the point-to-line constraint
    globalPoints = addGPACVectorCovariance(
        globalSpline.getUniformSamples(), high_var=0.05, low_var=0.001
    )
    points = addGPACVectorCovariance(medialSpline.getUniformSamples(), high_var=0.05, low_var=0.001)

    # transform pose 2 by initial offset guess
    # transform the new pose
    points_offset = []

    globalPoly = []
    for p in globalPoints:
        globalPoly.append([p[0], p[1]])

    while True:
        # find the matching pairs
        match_pairs = []

        # transform the target Hull with the latest offset
        points_offset = []
        for p in points:
            result = dispPoint(p, currPose)
            points_offset.append(result)

        match_pairs = matchPairs(points, points_offset, globalPoints, minMatchDist)

        flatMatchPairs = []
        for pair in match_pairs:
            p1 = pair[0]
            p2 = pair[1]
            C1 = pair[2]
            C2 = pair[3]

            flatMatchPairs.append(p1[0])
            flatMatchPairs.append(p1[1])
            flatMatchPairs.append(C1[0][0])
            flatMatchPairs.append(C1[0][1])
            flatMatchPairs.append(C1[1][0])
            flatMatchPairs.append(C1[1][1])
            flatMatchPairs.append(p2[0])
            flatMatchPairs.append(p2[1])
            flatMatchPairs.append(C2[0][0])
            flatMatchPairs.append(C2[0][1])
            flatMatchPairs.append(C2[1][0])
            flatMatchPairs.append(C2[1][1])
        c_poses_1 = [item for sublist in poses_1 for item in sublist]
        c_poses_2 = [item for sublist in poses_2 for item in sublist]

        newParam, newCost = nelminICP.ICPmin(
            flatMatchPairs,
            len(match_pairs),
            [u1, currU, currAng],
            uHigh,
            uLow,
            c_poses_1,
            c_poses_2,
            len(poses_1),
        )

        newU = newParam[0]
        newAng = newParam[1]

        # set the current parameters
        currAng = functions.normalizeAngle(newAng)
        currU = newU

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

        currPose = computeOffset(point1, point2, ang1, ang2 + currAng)

        # check for convergence condition, different between last and current cost is
        # below threshold

        isTerminate = False
        if abs(lastCost - newCost) < costThresh or (numIterations - startIteration) > 10:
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

        if isTerminate:
            break

        # draw final position
        if plotIter:
            # set the origin of pose 1
            Pose(currPose)

            pylab.clf()
            pylab.axes()
            match_global = []

            for pair in match_pairs:
                p1 = pair[0]
                p2 = pair[1]

                p1_o = dispOffset(p1, currPose)

                p1_g = p1_o
                p2_g = p2
                match_global.append([p1_g, p2_g])

            draw_matches(match_global, [0.0, 0.0, 0.0])

            xP = []
            yP = []
            for b in globalPoly:
                p1 = b
                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

            pylab.scatter([pose1[0]], [pose1[1]], color=(0.0, 0.0, 1.0))

            xP = []
            yP = []
            for b in points:
                p = [b[0], b[1]]
                p1 = dispOffset(p, currPose)

                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

            plotEnv()
            if run_output.plots:
                pylab.title(
                    "(%u,%u) u1 = %1.3f, u2 = %1.3f, ang = %1.3f, cost = %f"
                    % (n1, n2, u1, currU, currAng, newCost)
                )

                pylab.xlim(currPose[0] - 4, currPose[0] + 4)
                pylab.ylim(currPose[1] - 3, currPose[1] + 3)
                pylab.savefig("ICP_plot_%06u.png" % globalPlotCount)
            pylab.clf()

            globalPlotCount += 1

    return currPose, newCost, len(match_pairs)


@logFunction
def globalPathToNodeOverlapICP2(
    initGuess,
    globalPath,
    medialPoints,
    plotIter=False,
    n1=0,
    n2=0,
    minMatchDist=1.0,
    arcLimit=0.5,
    origPose=None,
):

    if origPose is None:
        origPose = [0.0, 0.0, 0.0]
    global numIterations
    global globalPlotCount

    u1 = initGuess[0]
    u2 = initGuess[1]
    u3 = u1

    currU = u3
    currAng = initGuess[2]

    globalSpline = SplineFit(globalPath, smooth=0.1)
    medialSpline = SplineFit(medialPoints, smooth=0.1)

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

    uSet = [i * 0.01 for i in range(100)]
    poses_1 = globalSpline.getUVecSet(uSet)
    poses_2 = medialSpline.getUVecSet(uSet)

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
    # globalPath2 = []
    # pathLocal = []
    # for p in globalPath:
    # 	result = dispOffset(p, toLocalOffset)
    # 	pathLocal.append(result)
    # 	result2 = dispOffset(result, deOffset)
    # 	globalPath2.append(result2)

    poses_3 = []
    p3Origin = Pose(toLocalOffset)
    p3Restore = Pose(deOffset)
    for p1 in poses_1:
        p3 = p3Origin.convertLocalOffsetToGlobal(p1)
        poses_3.append(p3)

    globalPoints = globalSpline.getUniformSamples()
    localPathPoints = []
    for p1 in globalPoints:
        p3 = p3Origin.convertLocalOffsetToGlobal(p1)
        localPathPoints.append(p3)

    localPathPoints = addGPACVectorCovariance(localPathPoints, high_var=0.05, low_var=0.001)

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
    points = addGPACVectorCovariance(medialSpline.getUniformSamples(), high_var=0.05, low_var=0.001)

    # transform pose 2 by initial offset guess
    # transform the new pose

    globalPoly = []
    for p in globalPoints:
        globalPoly.append([p[0], p[1]])

    medialPoly = []
    for p in points:
        medialPoly.append([p[0], p[1]])

    while True:
        # find the matching pairs
        match_pairs = []

        # transform the target Hull with the latest offset
        localPathPoints_offset = []
        for p in localPathPoints:
            result = dispPoint(p, currPose)
            localPathPoints_offset.append(result)

        match_pairs = matchPairs(localPathPoints, localPathPoints_offset, points, minMatchDist)

        flatMatchPairs = []
        for pair in match_pairs:
            p1 = pair[0]
            p2 = pair[1]
            C1 = pair[2]
            C2 = pair[3]

            flatMatchPairs.append(p1[0])
            flatMatchPairs.append(p1[1])
            flatMatchPairs.append(C1[0][0])
            flatMatchPairs.append(C1[0][1])
            flatMatchPairs.append(C1[1][0])
            flatMatchPairs.append(C1[1][1])
            flatMatchPairs.append(p2[0])
            flatMatchPairs.append(p2[1])
            flatMatchPairs.append(C2[0][0])
            flatMatchPairs.append(C2[0][1])
            flatMatchPairs.append(C2[1][0])
            flatMatchPairs.append(C2[1][1])
        c_poses_2 = [item for sublist in poses_2 for item in sublist]
        c_poses_3 = [item for sublist in poses_3 for item in sublist]

        # if plotIter and pose2[0] > 1.8:
        # 	print "input:", len(match_pairs), [u2, currU, currAng], uHigh, uLow, pose2, len(poses_2)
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

        # if plotIter and pose2[0] > 1.8:
        # 	print poses_2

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
        if abs(lastCost - newCost) < costThresh or (numIterations - startIteration) > 10:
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

        if plotIter:
            trueCost = shapeCostC(currPose, match_pairs)
            numPairs = len(match_pairs)
            numPoses = len(poses_3)
            trueCost2, resultParam, resultOffset = nelminICP.ICPcost(
                flatMatchPairs,
                numPairs,
                [u2, currU, currAng],
                uHigh,
                uLow,
                c_poses_2,
                c_poses_3,
                numPoses,
            )
            trueCost3 = shapeCostC(resultOffset, match_pairs)

            pylab.clf()

            pLocal = doUnPoseOffset.convertLocalOffsetToGlobal([0.0, 0.0, 0.0])
            resultPose = p3Restore.convertLocalOffsetToGlobal(pLocal)

            xP = []
            yP = []
            for b in medialPoly:
                p1 = dispOffset(b, resultPose)
                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

            xP = []
            yP = []
            for b in medialPoly:
                p1 = dispOffset(b, origPose)
                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0), alpha=0.5)

            if currU >= 1.0:
                newPose1 = poses_1[-1]
            elif currU < 0.0:
                newPose1 = poses_1[0]
            else:
                newPose1 = poses_1[int(currU * 100)]

            pylab.scatter([resultPose[0]], [resultPose[1]], color=(0.0, 0.0, 1.0))
            pylab.scatter([newPose1[0]], [newPose1[1]], color="k")

            zeroPose = dispOffset([0.0, 0.0, 0.0], resultPose)
            pylab.scatter([zeroPose[0]], [zeroPose[1]], color="y")

            xP = []
            yP = []
            for b in globalPath:
                xP.append(b[0])
                yP.append(b[1])

            if run_output.plots:
                pylab.title(
                    "(%u,%u) u2 = %1.3f, u3 = %1.3f, ang = %1.3f, iter = %d"
                    % (n1, n2, u2, currU, currAng, numIterations)
                )
                pylab.xlim(-5, 10)
                pylab.ylim(-8, 8)

                pylab.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))
                pylab.savefig("ICP_plot_%06u.png" % globalPlotCount)

            globalPlotCount += 1

        if isTerminate:
            break

    if False:
        if False:
            pylab.clf()

            # transform the target Hull with the latest offset
            localPathPoints_offset = []
            for p in localPathPoints:
                result = dispPoint(p, currPose)
                localPathPoints_offset.append(result)

            # set the origin of pose 1
            Pose(currPose)

            match_global = []

            for pair in match_pairs:
                p1 = pair[0]
                p2 = pair[1]

                p1_g = dispOffset(p1, deOffset)

                p2Local = dispOffset(p2, unPoseOffset)
                p2_g = dispOffset(p2Local, deOffset)

                match_global.append([p1_g, p2_g])

            draw_matches(match_global, [0.0, 0.0, 0.0])

            xP = []
            yP = []
            for b in globalPoly:
                p1 = b
                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

            pylab.scatter([pose1[0]], [pose1[1]], color=(0.0, 0.0, 1.0))

            xP = []
            yP = []
            for b in localPathPoints_offset:
                pLocal = dispOffset(b, unPoseOffset)
                p1 = dispOffset(pLocal, deOffset)
                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(0.0, 1.0, 0.0))

            p3 = p3Restore.convertLocalOffsetToGlobal(pose3)

            pylab.scatter([p3[0]], [p3[1]], color=(0.0, 1.0, 0.0))

            xP = []
            yP = []
            for b in points:
                p1 = [b[0], b[1]]

                p1Local = dispOffset(p1, unPoseOffset)
                p1_g = dispOffset(p1Local, deOffset)
                xP.append(p1_g[0])
                yP.append(p1_g[1])

            pylab.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

            p2Local = dispOffset(pose2, unPoseOffset)
            p2 = dispOffset(p2Local, deOffset)
            pylab.scatter([p2[0]], [p2[1]], color=(1.0, 0.0, 0.0))

            plotEnv()
            if run_output.plots:
                pylab.title(
                    "(%u,%u) u1 = %1.3f, U = %1.3f, A = %1.3f, cost = %1.3f, %1.3f, %1.3f"
                    % (n1, n2, u1, currU, currAng, newCost, trueCost, trueCost2)
                )

                pylab.xlim(-5, 10)
                pylab.ylim(-8, 8)

                pylab.savefig("ICP_plot_%06u_001.png" % globalPlotCount)

            pylab.clf()

            # set the origin of pose 1
            Pose(currPose)

            match_global = []

            for pair in match_pairs:
                p2 = pair[0]
                p3 = pair[1]

                p2_o = dispOffset(p2, currPose)

                p2_g = p2_o
                p3_g = p3
                match_global.append([p2_g, p3_g])

            draw_matches(match_global, [0.0, 0.0, 0.0])

            xP = []
            yP = []
            for b in medialPoly:
                p1 = b
                xP.append(p1[0])
                yP.append(p1[1])

            pylab.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

            pylab.scatter([pose2[0]], [pose2[1]], color=(0.0, 0.0, 1.0))

            xP = []
            yP = []
            for b in localPathPoints_offset:
                xP.append(b[0])
                yP.append(b[1])

            pylab.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

            plotEnv()
            if run_output.plots:
                pylab.title(
                    "(%u,%u) u2 = %1.3f, u3 = %1.3f, ang = %1.3f, cost = %f"
                    % (n1, n2, u2, currU, currAng, trueCost)
                )

                pylab.xlim(-5, 10)
                pylab.ylim(-8, 8)
                pylab.savefig("ICP_plot_%06u_002.png" % globalPlotCount)

        globalPlotCount += 1

    # draw final position
    if plotIter:
        trueCost = shapeCostC(currPose, match_pairs)

        numPairs = len(match_pairs)
        numPoses = len(poses_3)
        trueCost2, resultParam, resultOffset = nelminICP.ICPcost(
            flatMatchPairs,
            numPairs,
            [u2, currU, currAng],
            uHigh,
            uLow,
            c_poses_2,
            c_poses_3,
            numPoses,
        )
        trueCost3 = shapeCostC(resultOffset, match_pairs)

        logger.debug("%s %s", "currPose:", currPose)
        logger.debug("%s %s", "resultOffset:", resultOffset)
        logger.debug("%s %s", "trueCost:", trueCost)
        logger.debug("%s %s", "trueCost2:", trueCost2)
        logger.debug("%s %s", "trueCost3:", trueCost3)

        figPlot, (ax1, ax2) = plt.subplots(2, sharex=True, sharey=True)

        # doPoseOffset = Pose(currPose)
        # unPoseOffset = doPoseOffset.doInverse(currPose)
        # doUnPoseOffset = Pose(unPoseOffset)

        # transform the target Hull with the latest offset
        localPathPoints_offset = []
        for p in localPathPoints:
            result = dispPoint(p, currPose)
            localPathPoints_offset.append(result)

        # set the origin of pose 1
        Pose(currPose)

        match_global = []

        for pair in match_pairs:
            p1 = pair[0]
            p2 = pair[1]

            p1_g = dispOffset(p1, deOffset)

            p2Local = dispOffset(p2, unPoseOffset)
            p2_g = dispOffset(p2Local, deOffset)

            match_global.append([p1_g, p2_g])

        draw_matches(match_global, [0.0, 0.0, 0.0], ax1)

        xP = []
        yP = []
        for b in globalPoly:
            p1 = b
            xP.append(p1[0])
            yP.append(p1[1])

        ax1.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

        ax1.scatter([pose1[0]], [pose1[1]], color=(0.0, 0.0, 1.0))

        xP = []
        yP = []
        for b in localPathPoints_offset:
            pLocal = dispOffset(b, unPoseOffset)
            p1 = dispOffset(pLocal, deOffset)
            xP.append(p1[0])
            yP.append(p1[1])

        ax1.plot(xP, yP, linewidth=1, color=(0.0, 1.0, 0.0))

        p3 = p3Restore.convertLocalOffsetToGlobal(pose3)

        ax1.scatter([p3[0]], [p3[1]], color=(0.0, 1.0, 0.0))

        xP = []
        yP = []
        for b in points:
            p1 = [b[0], b[1]]

            p1Local = dispOffset(p1, unPoseOffset)
            p1_g = dispOffset(p1Local, deOffset)
            xP.append(p1_g[0])
            yP.append(p1_g[1])

        ax1.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

        p2Local = dispOffset(pose2, unPoseOffset)
        p2 = dispOffset(p2Local, deOffset)
        ax1.scatter([p2[0]], [p2[1]], color=(1.0, 0.0, 0.0))

        plotEnv(ax1)
        ax1.set_title(
            "(%u,%u) u1 = %1.3f, U = %1.3f, A = %1.3f, cost = %1.3f, %1.3f, %1.3f"
            % (n1, n2, u1, currU, currAng, newCost, trueCost, trueCost2)
        )

        ax1.set_xlim(-4, 4)
        ax1.set_ylim(-3, 3)

        # set the origin of pose 1
        Pose(currPose)

        match_global = []

        for pair in match_pairs:
            p2 = pair[0]
            p3 = pair[1]

            p2_o = dispOffset(p2, currPose)

            p2_g = p2_o
            p3_g = p3
            match_global.append([p2_g, p3_g])

        draw_matches(match_global, [0.0, 0.0, 0.0], ax2)

        xP = []
        yP = []
        for b in medialPoly:
            p1 = b
            xP.append(p1[0])
            yP.append(p1[1])

        ax2.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

        ax2.scatter([pose2[0]], [pose2[1]], color=(0.0, 0.0, 1.0))

        xP = []
        yP = []
        for b in localPathPoints_offset:
            xP.append(b[0])
            yP.append(b[1])

        ax2.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

        plotEnv(ax2)
        if run_output.plots:
            ax2.set_title(
                "(%u,%u) u2 = %1.3f, u3 = %1.3f, ang = %1.3f, cost = %f"
                % (n1, n2, u2, currU, currAng, trueCost)
            )

            ax2.set_xlim(-4, 4)
            ax2.set_ylim(-3, 3)
            plt.savefig("ICP_plot_%06u.png" % globalPlotCount)
        plt.clf()
        plt.close()

        globalPlotCount += 1

    pLocal = doUnPoseOffset.convertLocalOffsetToGlobal([0.0, 0.0, 0.0])
    resultPose = p3Restore.convertLocalOffsetToGlobal(pLocal)

    return resultPose, newCost, len(match_pairs), currAng, currU


def plotEnv(axes=0):
    # Y - junction, test 1
    """
    WLEN2 = 7.0
    wall1 = [[-14.0, -0.2], [-4.0, -0.2], [-4.0 + WLEN2*cos(pi/3), -0.2 - WLEN2*sin(pi/3)]]
    wall2 = [[-4.0 + WLEN2*cos(pi/3), 0.2 + WLEN2*sin(pi/3)], [-4.0, 0.2] ,[-14.0, 0.2]]
    wall5 = [wall2[2],wall1[0]]
    w1 = wall1[-1]
    w2 = wall2[0]

    wall3 = [[w1[0] + 0.4*cos(pi/6), w1[1] + 0.4*sin(pi/6)], [0.4*cos(pi/6) - 4, 0.0], [w2[0] + 0.4*cos(pi/6), w2[1] - 0.4*sin(pi/6)], w2]
    wall4 = [w1, [w1[0] + 0.4*cos(pi/3-pi/2), w1[1] - 0.4*sin(pi/3-pi/2)]]

    walls = [wall1, wall2, wall3, wall4, wall5]

    for wall in walls:
            for i in range(len(wall)):
                    p = copy(wall[i])
                    p[0] += 6.0
                    wall[i] = p
    """

    # cross - junctions, test 6

    if not run_output.plots:
        return
    wall1 = [
        [-14.0, -0.2],
        [-4.0, -0.2],
        [-4, -5.2],
        [-3.6, -5.2],
        [-3.6, -0.2],
        [2.0, -0.2],
        [2.0, 0.2],
    ]
    wall2 = [[-14.0, 0.2], [-4.0, 0.2], [-4.0, 5.2], [-3.6, 5.2], [-3.6, 0.2], [2.0, 0.2]]
    wall2.reverse()
    wall5 = [wall2[-1], wall1[0]]
    walls = [wall1, wall2, wall5]

    for wall in walls:
        for i in range(len(wall)):
            p = copy(wall[i])
            p[0] += 6.0
            wall[i] = p

    if axes == 0:
        for wall in walls:
            xP = []
            yP = []
            for i in range(len(wall)):
                p = copy(wall[i])
                xP.append(p[0])
                yP.append(p[1])

            pylab.plot(xP, yP, linewidth=2, color="g")

    else:
        for wall in walls:
            xP = []
            yP = []
            for i in range(len(wall)):
                p = copy(wall[i])
                xP.append(p[0])
                yP.append(p[1])

            axes.plot(xP, yP, linewidth=2, color="g")


def draw_matches(match_pairs, offset, axes=0):

    if not run_output.plots:
        return
    if axes == 0:
        for pair in match_pairs:
            a_off = dispOffset(pair[0], offset)
            b = pair[1]

            pylab.plot([a_off[0], b[0]], [a_off[1], b[1]], color="k")

    else:
        for pair in match_pairs:
            a_off = dispOffset(pair[0], offset)
            b = pair[1]

            axes.plot([a_off[0], b[0]], [a_off[1], b[1]], color="k")


class ControlError(Exception):
    def __init__(self, value):
        self.value = value

    def __str__(self):
        return repr(self.value)
