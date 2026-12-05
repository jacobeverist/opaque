"""Departure and divergence points between a path and a node's medial axis (from shoots.py)."""

import logging
import math
from copy import copy, deepcopy
from math import acos, cos, fabs, pi, sin, sqrt

import pylab
from numpy import array
from scipy.spatial import cKDTree  # pyright: ignore[reportAttributeAccessIssue]

from darkmapper import output as run_output

from . import icp_geometry
from .functions import (
    Intersect,
    diffAngle,
    logFunction,
    normalizeAngle,
    printStack,
)
from .splices import orientPath
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)


@logFunction
def getTangentIntersections(
    path1,
    path2,
    frontDepI,
    backDepI,
    path1FrontDepI,
    path1BackDepI,
    path2JuncI,
    path1JuncI,
    plotCount,
    hypothesisID=0,
    nodeID=0,
    plotIter=False,
):
    # for tangent on path2, find the intersection point on path1

    interPoints = []
    indices1 = []
    foreEdges = []
    backEdges = []

    forePoints = []
    backPoints = []

    frontDepI = path2JuncI
    backDepI = path2JuncI

    frontBoundI = frontDepI - 40
    if frontBoundI < 0:
        frontBoundI = 0

    backBoundI = backDepI + 40
    if backBoundI >= len(path2):
        backBoundI = len(path2) - 1

    frontDepI = frontDepI - 10
    if frontDepI < 0:
        frontDepI = 0

    backDepI = backDepI + 10
    if backDepI >= len(path2):
        backDepI = len(path2) - 1

    logger.debug("%s %s %s", "frontBoundI, frontDepI:", frontBoundI, frontDepI)
    logger.debug("%s %s %s", "backBoundI, backDepI:", backBoundI, backDepI)

    for i in range(frontBoundI, frontDepI + 1):
        p = path2[i]

        # generate tangent segment
        angle2 = p[2]

        pA = [p[0] + 3 * cos(angle2), p[1] + 3 * sin(angle2)]
        pB = [p[0] - 3 * cos(angle2), p[1] - 3 * sin(angle2)]

        edge2 = deepcopy([pA, pB])
        foreEdges.append(edge2)

        # find the intersection with path1

        for k in range(len(path1) - 1):
            pathEdge = [path1[k], path1[k + 1]]
            isIntersect1, point1 = Intersect(edge2, pathEdge)
            if isIntersect1:
                vec = [p[0] - point1[0], p[1] - point1[1]]
                mag = sqrt(vec[0] * vec[0] + vec[1] * vec[1])

                vec[0] /= mag
                vec[1] /= mag

                tanAng = acos(vec[0])
                if vec[1] < 0.0:
                    tanAng = -tanAng

                # save point and index on path1
                interPoints.append(point1 + [tanAng])
                indices1.append(k)

                if k <= path1FrontDepI:
                    forePoints.append(point1 + [tanAng])

    for i in range(backDepI, backBoundI + 1):
        p = path2[i]

        # generate tangent segment
        angle2 = p[2]

        logger.debug("%s %s %s %s", i, ":", angle2, p[:2])

        pA = [p[0] + 3 * cos(angle2), p[1] + 3 * sin(angle2)]
        pB = [p[0] - 3 * cos(angle2), p[1] - 3 * sin(angle2)]

        edge2 = deepcopy([pA, pB])
        # print "back edge:", p, edge2
        backEdges.append(edge2)

        # find the intersection with path1

        for k in range(len(path1) - 1):
            pathEdge = [path1[k], path1[k + 1]]
            isIntersect1, point1 = Intersect(edge2, pathEdge)
            if isIntersect1:
                vec = [p[0] - point1[0], p[1] - point1[1]]
                mag = sqrt(vec[0] * vec[0] + vec[1] * vec[1])

                vec[0] /= mag
                vec[1] /= mag

                tanAng = acos(vec[0])
                if vec[1] < 0.0:
                    tanAng = -tanAng

                # save point and index on path1
                interPoints.append(point1 + [tanAng])
                indices1.append(k)

                if k >= path1BackDepI:
                    backPoints.append(point1 + [tanAng])

    foreDists = [0.0 for k in range(len(forePoints))]
    if len(forePoints) > 1:
        for k in range(0, len(forePoints)):
            if k == 0:
                dist1 = sqrt(
                    (forePoints[k][0] - forePoints[k + 1][0]) ** 2
                    + (forePoints[k][1] - forePoints[k + 1][1]) ** 2
                )
                totalDist = 2 * dist1

            elif k == len(forePoints) - 1:
                dist2 = sqrt(
                    (forePoints[k][0] - forePoints[k - 1][0]) ** 2
                    + (forePoints[k][1] - forePoints[k - 1][1]) ** 2
                )
                totalDist = 2 * dist2

            else:
                dist1 = sqrt(
                    (forePoints[k][0] - forePoints[k + 1][0]) ** 2
                    + (forePoints[k][1] - forePoints[k + 1][1]) ** 2
                )
                dist2 = sqrt(
                    (forePoints[k][0] - forePoints[k - 1][0]) ** 2
                    + (forePoints[k][1] - forePoints[k - 1][1]) ** 2
                )

                totalDist = dist1 + dist2

            foreDists[k] = totalDist

    maxForeDist = 0.0
    minForeDist = 1e100
    minForeI = 0
    newForeDists = [0.0 for k in range(len(forePoints))]
    for k in range(0, len(forePoints)):
        leftI = k - 2
        rightI = k + 2

        if leftI < 0:
            leftI = 0

        if rightI > len(forePoints) - 1:
            rightI = len(forePoints) - 1

        leftDist = foreDists[leftI]
        rightDist = foreDists[rightI]

        totalDist = leftDist + rightDist + foreDists[k]
        newForeDists[k] = totalDist

        if totalDist > maxForeDist:
            maxForeDist = totalDist

        if totalDist < minForeDist:
            minForeDist = totalDist
            minForeI = k

    foreDists = newForeDists

    backDists = [0.0 for k in range(len(backPoints))]
    if len(backPoints) > 1:
        for k in range(0, len(backPoints)):
            if k == 0:
                dist1 = sqrt(
                    (backPoints[k][0] - backPoints[k + 1][0]) ** 2
                    + (backPoints[k][1] - backPoints[k + 1][1]) ** 2
                )
                totalDist = 2 * dist1

            elif k == len(backPoints) - 1:
                dist2 = sqrt(
                    (backPoints[k][0] - backPoints[k - 1][0]) ** 2
                    + (backPoints[k][1] - backPoints[k - 1][1]) ** 2
                )
                totalDist = 2 * dist2

            else:
                dist1 = sqrt(
                    (backPoints[k][0] - backPoints[k + 1][0]) ** 2
                    + (backPoints[k][1] - backPoints[k + 1][1]) ** 2
                )
                dist2 = sqrt(
                    (backPoints[k][0] - backPoints[k - 1][0]) ** 2
                    + (backPoints[k][1] - backPoints[k - 1][1]) ** 2
                )

                totalDist = dist1 + dist2

            backDists[k] = totalDist

    maxBackDist = 0.0
    minBackDist = 1e100
    minBackI = 0
    newBackDists = [0.0 for k in range(len(backPoints))]
    for k in range(0, len(backPoints)):
        leftI = k - 2
        rightI = k + 2

        if leftI < 0:
            leftI = 0

        if rightI > len(backPoints) - 1:
            rightI = len(backPoints) - 1

        leftDist = backDists[leftI]
        rightDist = backDists[rightI]

        totalDist = leftDist + rightDist + backDists[k]
        newBackDists[k] = totalDist

        if totalDist > maxBackDist:
            maxBackDist = totalDist

        if totalDist < minBackDist:
            minBackDist = totalDist
            minBackI = k

    backDists = newBackDists

    logger.debug("%s %s", "foreDists:", foreDists)
    logger.debug("%s %s", "backDists:", backDists)
    # print "interPoints:", interPoints

    foreAvg = [0.0, 0.0, 0.0]
    foreWeight = 0.0
    for k in range(len(forePoints)):
        if maxForeDist > 0.0:
            foreAvg[0] += forePoints[k][0] * (1.0 - foreDists[k] / maxForeDist)
            foreAvg[1] += forePoints[k][1] * (1.0 - foreDists[k] / maxForeDist)
            foreAvg[2] += forePoints[k][2] * (1.0 - foreDists[k] / maxForeDist)
            foreWeight += 1.0 - foreDists[k] / maxForeDist
        else:
            foreAvg[0] += forePoints[k][0]
            foreAvg[1] += forePoints[k][1]
            foreAvg[2] += forePoints[k][2]
            foreWeight += 1.0

    if len(forePoints) > 0:
        if foreWeight >= 0:
            foreAvg[0] /= foreWeight
            foreAvg[1] /= foreWeight
            foreAvg[2] /= foreWeight
            foreAvg[2] = normalizeAngle(foreAvg[2])

        tempAvg = copy(forePoints[minForeI])
        tempAvg[2] = foreAvg[2]
        foreAvg = tempAvg

    else:
        p_f = path1[path1FrontDepI]
        if len(forePoints) > 0:
            a_f, i_af, minDist_af = icp_geometry.findClosestPointInA(forePoints, p_f)
            juncForeAng = forePoints[i_af][2]
        elif len(interPoints) > 0:
            a_f, i_af, minDist_af = icp_geometry.findClosestPointInA(interPoints, p_f)
            juncForeAng = interPoints[i_af][2]
        else:
            juncForeAng = 0.0

        foreAvg = copy(path1[path1FrontDepI])
        foreAvg[2] = juncForeAng

    backAvg = [0.0, 0.0, 0.0]
    backWeight = 0.0
    for k in range(len(backPoints)):
        if maxBackDist > 0.0:
            backAvg[0] += backPoints[k][0] * (1.0 - backDists[k] / maxBackDist)
            backAvg[1] += backPoints[k][1] * (1.0 - backDists[k] / maxBackDist)
            backAvg[2] += backPoints[k][2] * (1.0 - backDists[k] / maxBackDist)
            backWeight += 1.0 - backDists[k] / maxBackDist
        else:
            backAvg[0] += backPoints[k][0]
            backAvg[1] += backPoints[k][1]
            backAvg[2] += backPoints[k][2]
            backWeight += 1.0

    if len(backPoints) > 0:
        if backWeight > 0:
            backAvg[0] /= backWeight
            backAvg[1] /= backWeight
            backAvg[2] /= backWeight
            backAvg[2] = normalizeAngle(backAvg[2])

        tempAvg = copy(backPoints[minBackI])
        tempAvg[2] = backAvg[2]
        backAvg = tempAvg

    else:
        p_b = path1[path1BackDepI]

        if len(backPoints) > 0:
            a_b, i_ab, minDist_ab = icp_geometry.findClosestPointInA(backPoints, p_b)
            juncBackAng = backPoints[i_ab][2]
        elif len(interPoints) > 0:
            a_b, i_ab, minDist_ab = icp_geometry.findClosestPointInA(interPoints, p_b)
            juncBackAng = interPoints[i_ab][2]
        else:
            juncBackAng = 0.0

        backAvg = copy(path1[path1BackDepI])
        backAvg[2] = juncBackAng

    juncForeAng1 = foreAvg[2]
    juncBackAng1 = backAvg[2]

    p_f, i_f, minDist_f = icp_geometry.findClosestPointInA(path1, foreAvg)
    p_b, i_b, minDist_b = icp_geometry.findClosestPointInA(path1, backAvg)

    if len(forePoints) > 0:
        a_f, i_af, minDist_af = icp_geometry.findClosestPointInA(forePoints, p_f)
        juncForeAng = forePoints[i_af][2]
    elif len(interPoints) > 0:
        a_f, i_af, minDist_af = icp_geometry.findClosestPointInA(interPoints, p_f)
        juncForeAng = interPoints[i_af][2]
    else:
        juncForeAng = 0.0

    if len(backPoints) > 0:
        a_b, i_ab, minDist_ab = icp_geometry.findClosestPointInA(backPoints, p_b)
        juncBackAng = backPoints[i_ab][2]
    elif len(interPoints) > 0:
        a_b, i_ab, minDist_ab = icp_geometry.findClosestPointInA(interPoints, p_b)
        juncBackAng = interPoints[i_ab][2]
    else:
        juncBackAng = 0.0

    if plotIter:
        pylab.clf()
        xP = []
        yP = []
        for p in path2:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color=(0.5, 0.5, 1.0), zorder=500)

        if True:
            # draw the tangents
            for edge in foreEdges:
                xP = [edge[0][0], edge[1][0]]
                yP = [edge[0][1], edge[1][1]]
                pylab.plot(xP, yP, color=(0.5, 1.0, 0.5), linewidth=1, alpha=0.5, zorder=1)

            for edge in backEdges:
                xP = [edge[0][0], edge[1][0]]
                yP = [edge[0][1], edge[1][1]]
                pylab.plot(xP, yP, color=(1.0, 0.5, 0.5), linewidth=1, alpha=0.5, zorder=1)

            for pnt in forePoints + backPoints:
                xP = [
                    pnt[0],
                ]
                yP = [
                    pnt[1],
                ]
                pylab.scatter(xP, yP, color="k", linewidth=1, zorder=502)

            pylab.scatter(
                [foreAvg[0], backAvg[0]],
                [foreAvg[1], backAvg[1]],
                color="m",
                linewidth=1,
                zorder=503,
            )
            pylab.scatter(
                [
                    p_f[0],
                ],
                [
                    p_f[1],
                ],
                color="r",
                linewidth=1,
                zorder=504,
            )
            pylab.scatter(
                [
                    p_b[0],
                ],
                [
                    p_b[1],
                ],
                color="g",
                linewidth=1,
                zorder=504,
            )

            pylab.scatter(
                [
                    path2[path2JuncI][0],
                ],
                [
                    path2[path2JuncI][1],
                ],
                color="y",
                linewidth=1,
                zorder=504,
            )

        xP = []
        yP = []
        for p in path1:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color=(1.0, 0.5, 0.5), zorder=500)

        logger.debug("%s %s", "intersectDeparture:", plotCount)
        printStack()

        if run_output.plots:
            pylab.title(
                "%d intersections, %d %d tangent segments, angles %1.2f %1.2f %1.2f %1.2f %d %d"
                % (
                    len(interPoints),
                    len(foreEdges),
                    len(backEdges),
                    juncForeAng1,
                    juncBackAng1,
                    juncForeAng,
                    juncBackAng,
                    hypothesisID,
                    nodeID,
                )
            )
            pylab.savefig(
                "intersectDeparture_%04u_%04u_%04u.png" % (nodeID, hypothesisID, plotCount)
            )

        return i_f, i_b, juncForeAng, juncBackAng


@logFunction
def getOverlapDeparture(
    globalJunctionPose, parentPathID, childPathID, path1, path2, plotIter=False
):
    # Assumption:  one section of the medial axis is closely aligned with the path

    logger.debug("getOverlapDeparture():")

    isExist1 = False
    isInterior1 = False
    isExist2 = False
    isInterior2 = False

    # orienting the medial axis of the branch node correctly

    # return exception if we receive an invalid path
    if len(path1) == 0:
        logger.debug("path1 has zero length")
        raise

    # make sure the overlap of both paths are oriented the same way
    path1Spline = SplineFit(path1, smooth=0.1)
    path2Spline = SplineFit(path2, smooth=0.1)

    path2Reverse = deepcopy(path2)
    path2Reverse.reverse()
    SplineFit(path2Reverse, smooth=0.1)

    orientedPath2 = orientPath(path2, path1, dist_thresh=0.1)

    path2Spline = SplineFit(orientedPath2, smooth=0.1)

    # for each point on the child path, find its closest pair on the parent path

    pathPoints1 = path1Spline.getUniformSamples()
    pathPoints2 = path2Spline.getUniformSamples()

    distances = []
    indices = []
    for i in range(0, len(pathPoints2)):
        p_2 = pathPoints2[i]
        p_1, i_1, minDist = icp_geometry.findClosestPointInA(pathPoints1, p_2)

        # keep the distance information
        distances.append(minDist)
        # and the associated index of the point on the parent path
        indices.append(i_1)

    # match distances of the tip points of child path
    maxFront = distances[0]
    maxBack = distances[-1]
    logger.debug("%s %s %s", "match distances of tip points:", maxFront, maxBack)

    # walk back from tip point until we have a non-monotic increase in match distance
    # this becomes our departure point

    # TODO:	why is there a 3-offset in this comparison?
    currI = 1
    try:
        while distances[currI + 3] < maxFront:
            maxFront = distances[currI]
            currI += 1
    except Exception:
        pass

    # departure index on child path
    frontDepI = currI

    # departure index of child path and match distance
    frontPoint = [frontDepI, distances[frontDepI]]

    # FIXME:  index out of bounds case
    currI = 2
    try:
        while distances[-currI - 3] < maxBack:
            maxBack = distances[-currI]
            currI += 1
    except Exception:
        pass

    # departure index on child path
    backDepI = len(distances) - currI

    # departure index of child path and match distance
    backPoint = [backDepI, distances[backDepI]]

    logger.debug(
        "%s %s %s", "lengths of parent and child paths:", len(pathPoints1), len(pathPoints2)
    )
    logger.debug(
        "%s %s %s %s %s", "non monotonic departures:", maxFront, maxBack, frontPoint, backPoint
    )

    # reset to the tip match distance
    maxFront = distances[0]
    maxBack = distances[-1]

    # count the number of times a matched point on the parent path is used
    foo = indices[0 : frontDepI + 1]
    d1 = {}
    for i in set(foo):
        d1[i] = foo.count(i)

    foo = indices[backDepI:]
    d2 = {}
    for i in set(foo):
        d2[i] = foo.count(i)

    # select the match point that is used the most on the parent path
    max1 = max(d1, key=lambda i: d1[i])
    max2 = max(d2, key=lambda i: d2[i])

    # NOTE:  This guarantees detection of a departure.	We've assumed that there exists a
    # departure between these two paths

    # compute two candidate departure points

    # NOTE:  departure point on parent path is not used here
    if True:
        # departurePoint1 = pathPoints1[max1]
        isExist1 = True

        # if the highest match point is either of the tips of the parent path, then this
        # is an external departure
        if max1 == 0 or max1 == len(pathPoints1) - 1:
            isInterior1 = False
        else:
            isInterior1 = True

    if True:
        # departurePoint2 = pathPoints1[max2]
        isExist2 = True

        # if the highest match point is either of the tips of the parent path, then this
        # is an external departure
        if max2 == 0 or max2 == len(pathPoints1) - 1:
            isInterior2 = False
        else:
            isInterior2 = True

    logger.debug("%s %s %s %s", "isExist1 =", isExist1, "isInterior1 =", isInterior1)
    logger.debug("%s %s %s %s", "isExist2 =", isExist2, "isInterior2 =", isInterior2)

    # sum of closest points on front and back
    # select the one with minimal cost

    # now we compare our candidates to the known direction and location of the branching point
    angleSum1 = 0.0
    overlapSum1 = 0.0
    matchCount1 = 0

    # path section for our front departure hypothesis
    pathSec1 = pathPoints2[: frontDepI + 1]
    pathSec1.reverse()

    angleSum2 = 0.0
    overlapSum2 = 0.0
    matchCount2 = 0

    # path section for our back departure hypothesis
    pathSec2 = pathPoints2[backDepI:]

    logger.debug(
        "%s %s %s %s",
        "pathSec1 hypothesis angle and overlap sum and match count:",
        angleSum1,
        overlapSum1,
        matchCount1,
    )
    logger.debug(
        "%s %s %s %s",
        "pathSec2 hypothesis angle and overlap sum and match count:",
        angleSum2,
        overlapSum2,
        matchCount2,
    )

    # distance of departure point from known junction point
    p0 = pathSec1[0]
    juncDist1 = sqrt((globalJunctionPose[0] - p0[0]) ** 2 + (globalJunctionPose[1] - p0[1]) ** 2)

    p0 = pathSec2[0]
    juncDist2 = sqrt((globalJunctionPose[0] - p0[0]) ** 2 + (globalJunctionPose[1] - p0[1]) ** 2)

    # juncAngle
    pathSec1[0][2]
    pathSec2[0][2]

    frontVec = [
        pathPoints2[frontDepI][0] - pathPoints2[frontDepI + 1][0],
        pathPoints2[frontDepI][0] - pathPoints2[frontDepI + 1][0],
    ]
    frontMag = math.sqrt(frontVec[0] * frontVec[0] + frontVec[1] * frontVec[1])
    frontVec[0] /= frontMag
    frontVec[1] /= frontMag

    frontJuncAng = acos(-frontVec[0])
    if -frontVec[1] < 0.0:
        frontJuncAng = -frontJuncAng

    backVec = [
        pathPoints2[backDepI][0] - pathPoints2[backDepI - 1][0],
        pathPoints2[backDepI][0] - pathPoints2[backDepI - 1][0],
    ]
    # backVec = [pathSec2[1][0] - pathSec2[0][0], pathSec2[1][0] - pathSec2[0][0]]
    backMag = math.sqrt(backVec[0] * backVec[0] + backVec[1] * backVec[1])
    backVec[0] /= backMag
    backVec[1] /= backMag

    backJuncAng = acos(-backVec[0])
    if -backVec[1] < 0.0:
        backJuncAng = -backJuncAng

    # ang1 = diffAngle(pathSec1[0][2],math.pi)
    # ang2 = pathSec2[0][2]
    # secP2 = pathPoints2[frontDepI]
    # secP1 = pathPoints2[backDepI]

    logger.debug(
        "%s %s %s %s %s %s",
        "hypothesis discrepancy distance:",
        juncDist1,
        juncDist2,
        globalJunctionPose[2],
        diffAngle(frontJuncAng, globalJunctionPose[2]),
        diffAngle(backJuncAng, globalJunctionPose[2]),
    )

    # if plotIter:
    if False:
        hypothesisID = 0
        numNodes = 0
        pathPlotCount = 0

        pylab.clf()
        xP = []
        yP = []
        for p in path2:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color=(0.5, 0.5, 1.0))

        if True:
            P1 = pathPoints2[0]
            P2 = pathPoints2[frontDepI]

            P3 = pathPoints2[backDepI]
            P4 = pathPoints2[-1]

            # 0, frontDepI
            xP = [P1[0], P2[0]]
            yP = [P1[1], P2[1]]
            pylab.scatter(xP, yP, color="b")

            # backDepI, -1
            xP = [P3[0], P4[0]]
            yP = [P3[1], P4[1]]
            pylab.scatter(xP, yP, color="g")

        pylab.scatter([globalJunctionPose[0]], [globalJunctionPose[1]], color="r")

        xP = []
        yP = []
        for p in path1:
            xP.append(p[0])
            yP.append(p[1])
        if run_output.plots:
            pylab.plot(xP, yP, color=(1.0, 0.5, 0.5))

            pylab.xlim(-5, 10)
            pylab.ylim(-8, 8)
            pylab.title(
                "hyp %d nodeID %d, %d %d %d %d %d %3.2f %3.2f %3.2f %d %3.2f %3.2f %3.2f"
                % (
                    hypothesisID,
                    numNodes,
                    isExist1,
                    isExist2,
                    isInterior1,
                    isInterior2,
                    matchCount1,
                    overlapSum1,
                    angleSum1,
                    juncDist1,
                    matchCount2,
                    overlapSum2,
                    angleSum2,
                    juncDist2,
                )
            )
            pylab.savefig("trimDeparture_%04u_%04u.png" % (hypothesisID, pathPlotCount))

            logger.debug("%s", "saving trimDeparture_%04u_%04u.png" % (hypothesisID, pathPlotCount))

        pathPlotCount += 1

    secP1 = []
    secP2 = []

    """
	cases
	1) near-zero length of path section, never departs, not the path, high juncDist
	2) near-zero length, no match count, low juncDist, correct path
	3) high path length, high match count, low juncDist, incorrect path
	4) no match count, high junc dist, incorrect
	5) no match count, low junc dist, correct
	"""

    if juncDist1 < juncDist2:
        # FIXME: if [0,frontDepI] has high overlap compared to total length, then we reject it

        secP1 = pathPoints2[0]
        secP2 = pathPoints2[frontDepI]
    else:
        # FIXME: if [backDepI,len(distances)-1] has high overlap compared to total length,
        # then we reject it
        secP1 = pathPoints2[backDepI]
        secP2 = pathPoints2[len(distances) - 1]

    if len(secP1) == 0:
        logger.debug("no departures found")
        raise

    return secP1, secP2


@logFunction
def getSoupDivergence(
    globalJunctionPose,
    pointSoup,
    path2,
    angThresh=0.8,
    hypothesisID=0,
    numNodes=0,
    pathID=0,
    plotIter=False,
):
    # return exception if we receive an invalid path
    if len(path2) == 0:
        logger.debug("path2 has zero length")
        raise

    pointSoupTree = cKDTree(array(pointSoup))

    # for each point on the child path, find its closest pair on the parent path
    path2Spline = SplineFit(path2, smooth=0.1)
    pathPoints2 = path2Spline.getUniformSamples()

    distances = []
    indices = []
    for i in range(0, len(pathPoints2)):
        p_2 = pathPoints2[i]
        queryPoint = p_2[0:2]
        minDist, i_1 = pointSoupTree.query(array(queryPoint))
        # p_1, i_1, minDist = icp_geometry.findClosestPointInA(pathPoints1, p_2)

        # keep the distance information
        distances.append(minDist)
        # and the associated index of the point on the parent path
        indices.append(i_1)

    DIST_THRESH = 0.3

    # find the point that first crosses distance threshold
    currI = 0
    try:
        while distances[currI] > DIST_THRESH:
            currI += 1
    except Exception:
        # index out of bounds, back track
        currI -= 1

    frontPoint = pointSoup[indices[currI]]
    frontIndex = currI
    frontDist = distances[0]

    currI = len(distances) - 1
    try:
        while currI >= 0 and distances[currI] > DIST_THRESH:
            currI -= 1
    except Exception:
        # index out of bounds, back track
        currI += 1

    if currI < 0:
        currI = 0

    backPoint = pointSoup[indices[currI]]
    backIndex = currI
    backDist = distances[-1]

    juncDist1 = sqrt(
        (globalJunctionPose[0] - frontPoint[0]) ** 2 + (globalJunctionPose[1] - frontPoint[1]) ** 2
    )
    juncDist2 = sqrt(
        (globalJunctionPose[0] - backPoint[0]) ** 2 + (globalJunctionPose[1] - backPoint[1]) ** 2
    )

    frontNoDiverge = False
    backNoDiverge = False

    # pathPoints2[0:frontIndex+1]
    frontIndexEnd = frontIndex - 20
    if frontIndexEnd < 0:
        frontIndexEnd = 0
    if frontIndex - frontIndexEnd > 0:
        frontVecSum = [0.0, 0.0]

        revRange = list(range(frontIndexEnd + 1, frontIndex + 1))
        revRange.reverse()
        for k in revRange:
            p1 = pathPoints2[k]
            p2 = pathPoints2[k - 1]
            frontVecSum[0] += p2[0] - p1[0]
            frontVecSum[1] += p2[1] - p1[1]

        vecMag = sqrt(frontVecSum[0] ** 2 + frontVecSum[1] ** 2)

        frontVec = [frontVecSum[0] / vecMag, frontVecSum[1] / vecMag]

        frontVecAngle = acos(frontVec[0])
        if frontVec[1] < 0.0:
            frontVecAngle = -frontVecAngle

        frontPose = [frontPoint[0], frontPoint[1], frontVecAngle]
    else:
        # frontPose = None
        frontNoDiverge = True
        frontPose = [frontPoint[0], frontPoint[1], 0.0]

    # pathPoints2[backIndex:len(distances)]

    backIndexEnd = backIndex + 20
    if backIndexEnd >= len(distances):
        backIndexEnd = len(distances) - 1
    if backIndexEnd - backIndex > 0:
        backVecSum = [0.0, 0.0]
        for k in range(backIndex, backIndexEnd):
            p1 = pathPoints2[k]
            p2 = pathPoints2[k + 1]
            backVecSum[0] += p2[0] - p1[0]
            backVecSum[1] += p2[1] - p1[1]

        vecMag = sqrt(backVecSum[0] ** 2 + backVecSum[1] ** 2)

        backVec = [backVecSum[0] / vecMag, backVecSum[1] / vecMag]

        backVecAngle = acos(backVec[0])
        if backVec[1] < 0.0:
            backVecAngle = -backVecAngle

        backPose = [backPoint[0], backPoint[1], backVecAngle]
    else:
        # backPose = None
        backNoDiverge = True
        backPose = [backPoint[0], backPoint[1], 0.0]

    angDiff1 = fabs(diffAngle(globalJunctionPose[2], frontPose[2]))
    angDiff2 = fabs(diffAngle(globalJunctionPose[2], backPose[2]))

    logger.debug(
        "%s %s %s %s %s %s %s %s %s %s %s %s %s",
        "getSoupDivergence:",
        juncDist1,
        angDiff1,
        juncDist2,
        angDiff2,
        frontPose,
        backPose,
        len(pathPoints2),
        frontIndex,
        backIndex,
        frontNoDiverge,
        backNoDiverge,
        globalJunctionPose,
    )

    if plotIter:
        pylab.clf()

        xP = []
        yP = []
        for p in pointSoup:
            xP.append(p[0])
            yP.append(p[1])
        pylab.scatter(xP, yP, color="k", linewidth=1, alpha=0.1)

        xP = []
        yP = []
        for p in pathPoints2:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color="r", linewidth=1)

        xP = [frontPose[0], backPose[0]]
        yP = [frontPose[1], backPose[1]]

        pylab.scatter(xP, yP, color="b", linewidth=1, zorder=2)

        pylab.axis("equal")
        # pylab.title("hyp %d nodeID %d %1.2f %d %1.2f" % ( hypothesisID, numNodes,
        # newBranchPoses_L[pathID][2], totalMatchCount, distSum ))
        pylab.title(
            "hyp %d nodeID %d %d %d %1.2f %1.2f"
            % (hypothesisID, numNodes, frontNoDiverge, backNoDiverge, frontDist, backDist)
        )
        nameStr = "soupDivergence_%04u_%04u_%04u.png" % (hypothesisID, numNodes, pathID)

        if run_output.plots:
            pylab.savefig(nameStr)
            logger.debug("%s %s", "saving", nameStr)

    return frontNoDiverge, backNoDiverge


@logFunction
def getSimpleSoupDeparture(
    tipPoint_G,
    globalJunctionPose,
    pointSoup,
    path2,
    angThresh=0.8,
    hypothesisID=0,
    numNodes=0,
    pathID=0,
    plotIter=False,
):
    # return exception if we receive an invalid path
    if len(path2) == 0:
        logger.debug("path2 has zero length")
        raise

    pointSoupTree = cKDTree(array(pointSoup))

    # for each point on the child path, find its closest pair on the parent path
    path2Spline = SplineFit(path2, smooth=0.1)
    pathPoints2 = path2Spline.getUniformSamples()

    distances = []
    indices = []
    for i in range(0, len(pathPoints2)):
        p_2 = pathPoints2[i]
        queryPoint = p_2[0:2]
        minDist, i_1 = pointSoupTree.query(array(queryPoint))
        # p_1, i_1, minDist = icp_geometry.findClosestPointInA(pathPoints1, p_2)

        # keep the distance information
        distances.append(minDist)
        # and the associated index of the point on the parent path
        indices.append(i_1)

    DIST_THRESH = 0.1

    # find the point that first crosses distance threshold
    currI = 0
    try:
        while distances[currI] > DIST_THRESH:
            currI += 1
    except Exception:
        # index out of bounds, back track
        currI -= 1

    frontPoint = pointSoup[indices[currI]]
    frontIndex = currI

    currI = len(distances) - 1
    try:
        while currI >= 0 and distances[currI] > DIST_THRESH:
            currI -= 1
    except Exception:
        # index out of bounds, back track
        currI += 1

    if currI < 0:
        currI = 0

    backPoint = pointSoup[indices[currI]]
    backIndex = currI

    juncDist1 = sqrt(
        (globalJunctionPose[0] - frontPoint[0]) ** 2 + (globalJunctionPose[1] - frontPoint[1]) ** 2
    )
    juncDist2 = sqrt(
        (globalJunctionPose[0] - backPoint[0]) ** 2 + (globalJunctionPose[1] - backPoint[1]) ** 2
    )

    if tipPoint_G is not None:
        # p_1, i_1, tipDist1 = icp_geometry.findClosestPointInA(pathPoints2[0:frontIndex+1], tipPoint_G)
        tipDist1 = sqrt(
            (pathPoints2[0][0] - tipPoint_G[0]) ** 2 + (pathPoints2[0][1] - tipPoint_G[1]) ** 2
        )
        # p_2, i_2, tipDist2 = icp_geometry.findClosestPointInA(pathPoints2[backIndex:], tipPoint_G)
        tipDist2 = sqrt(
            (pathPoints2[-1][0] - tipPoint_G[0]) ** 2 + (pathPoints2[-1][1] - tipPoint_G[1]) ** 2
        )
    else:
        tipDist1 = 0.0
        tipDist2 = 0.0

    frontNoDiverge = False
    backNoDiverge = False

    # pathPoints2[0:frontIndex+1]
    frontIndexEnd = frontIndex - 20
    if frontIndexEnd < 0:
        frontIndexEnd = 0
    if frontIndex - frontIndexEnd > 0:
        frontVecSum = [0.0, 0.0]

        revRange = list(range(frontIndexEnd + 1, frontIndex + 1))
        revRange.reverse()
        for k in revRange:
            p1 = pathPoints2[k]
            p2 = pathPoints2[k - 1]
            frontVecSum[0] += p2[0] - p1[0]
            frontVecSum[1] += p2[1] - p1[1]

        vecMag = sqrt(frontVecSum[0] ** 2 + frontVecSum[1] ** 2)

        frontVec = [frontVecSum[0] / vecMag, frontVecSum[1] / vecMag]

        frontVecAngle = acos(frontVec[0])
        if frontVec[1] < 0.0:
            frontVecAngle = -frontVecAngle

        frontPose = [frontPoint[0], frontPoint[1], frontVecAngle]
    else:
        # frontPose = None
        frontNoDiverge = True
        frontPose = [frontPoint[0], frontPoint[1], 0.0]

    # pathPoints2[backIndex:len(distances)]

    backIndexEnd = backIndex + 20
    if backIndexEnd >= len(distances):
        backIndexEnd = len(distances) - 1
    if backIndexEnd - backIndex > 0:
        backVecSum = [0.0, 0.0]
        for k in range(backIndex, backIndexEnd):
            p1 = pathPoints2[k]
            p2 = pathPoints2[k + 1]
            backVecSum[0] += p2[0] - p1[0]
            backVecSum[1] += p2[1] - p1[1]

        vecMag = sqrt(backVecSum[0] ** 2 + backVecSum[1] ** 2)

        backVec = [backVecSum[0] / vecMag, backVecSum[1] / vecMag]

        backVecAngle = acos(backVec[0])
        if backVec[1] < 0.0:
            backVecAngle = -backVecAngle

        backPose = [backPoint[0], backPoint[1], backVecAngle]
    else:
        # backPose = None
        backNoDiverge = True
        backPose = [backPoint[0], backPoint[1], 0.0]

    angDiff1 = fabs(diffAngle(globalJunctionPose[2], frontPose[2]))
    angDiff2 = fabs(diffAngle(globalJunctionPose[2], backPose[2]))

    logger.debug(
        "%s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s",
        "getSimpleSoupDeparture:",
        juncDist1,
        angDiff1,
        tipDist1,
        juncDist2,
        angDiff2,
        tipDist2,
        frontPose,
        backPose,
        len(pathPoints2),
        frontIndex,
        backIndex,
        frontNoDiverge,
        backNoDiverge,
        globalJunctionPose,
        tipPoint_G,
        pathPoints2[0],
        pathPoints2[-1],
    )
    # print "distances:", distances

    if plotIter:
        pylab.clf()

        xP = []
        yP = []
        for p in pointSoup:
            xP.append(p[0])
            yP.append(p[1])
        pylab.scatter(xP, yP, color="k", linewidth=1, alpha=0.1)

        xP = []
        yP = []
        for p in pathPoints2:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color="r", linewidth=1)

        xP = [frontPose[0], backPose[0]]
        yP = [frontPose[1], backPose[1]]

        pylab.scatter(xP, yP, color="b", linewidth=1, zorder=2)

        pylab.axis("equal")
        # pylab.title("hyp %d nodeID %d %1.2f %d %1.2f" % ( hypothesisID, numNodes,
        # newBranchPoses_L[pathID][2], totalMatchCount, distSum ))
        pylab.title(
            "hyp %d nodeID %d %d %d" % (hypothesisID, numNodes, frontNoDiverge, backNoDiverge)
        )
        nameStr = "simpleSoupDivergence_%04u_%04u_%04u.png" % (hypothesisID, numNodes, pathID)

        if run_output.plots:
            pylab.savefig(nameStr)
            logger.debug("%s %s", "saving", nameStr)

    if tipPoint_G is not None:
        if tipDist1 < tipDist2:
            return frontPose, frontNoDiverge, tipDist1, pathPoints2[0]

        if tipDist2 <= tipDist1:
            return backPose, backNoDiverge, tipDist2, pathPoints2[-1]

    if juncDist1 < juncDist2 and angDiff1 < angThresh:
        return frontPose, frontNoDiverge, None, pathPoints2[0]

    if juncDist2 < juncDist1 and angDiff2 < angThresh:
        return backPose, backNoDiverge, None, pathPoints2[-1]

    if angDiff1 < angThresh:
        return frontPose, frontNoDiverge, None, pathPoints2[0]

    if angDiff2 < angThresh:
        return backPose, backNoDiverge, None, pathPoints2[-1]

    # no suitable answer, exception
    raise

    # DEAD CODE
    if juncDist1 < juncDist2:
        return frontPose, frontNoDiverge
    else:
        return backPose, backNoDiverge

    if juncDist1 < juncDist2:
        if frontPose is not None:
            return frontPose
        elif backPose is not None:
            return backPose

    else:
        if backPose is not None:
            return backPose
        elif frontPose is not None:
            return frontPose

    # no suitable answer, exception
    raise


@logFunction
def getAngleDerivatives(pathPoints1):
    # compute the angle derivative at each point of the curves

    angDerivs1 = []
    for k in range(len(pathPoints1)):
        if (k - 6) > 0 and (k + 6) < len(pathPoints1):
            diffs = []

            for l in range(0, 7):
                if (k - 6 + l) >= 0 and (k + l) < len(pathPoints1):
                    ang1 = pathPoints1[k - 6 + l][2]
                    ang2 = pathPoints1[k + l][2]
                    diffs.append(fabs(ang1 - ang2))

            angDeriv = sum(diffs) / float(len(diffs))

            angDerivs1.append(angDeriv)
        else:
            angDerivs1.append(0.0)

    return angDerivs1


@logFunction
def getClosestPairs(pathPoints2, pathPoints1):
    # for each point on the child path, find its closest pair on the parent path
    distances = []
    indices = []

    for i in range(0, len(pathPoints2)):
        p_2 = pathPoints2[i]
        p_1, i_1, minDist = icp_geometry.findClosestPointInA(pathPoints1, p_2)

        # keep the distance information
        distances.append(minDist)
        # and the associated index of the point on the parent path
        indices.append(i_1)

    return distances, indices


@logFunction
def getPointDistances(pathPoints2, globalJunctionPose):

    juncDists = []
    minDist2 = 1e100
    juncI = 0

    for i in range(0, len(pathPoints2)):
        p_2 = pathPoints2[i]

        juncDist = sqrt(
            (p_2[0] - globalJunctionPose[0]) ** 2 + (p_2[1] - globalJunctionPose[1]) ** 2
        )

        if juncDist < minDist2:
            minDist2 = juncDist
            juncI = i

        juncDists.append(juncDist)

    return juncDists, minDist2, juncI


@logFunction
def computeDivergencePoint(juncI, frontInd, distances, indices, pathPoints1, pathPoints2):
    """initial distances of the indexed point on the child shoot, here classified as
    the first point within radius of the temporary junction point

    pathPoints2 are aligned with distances and indices
    """
    maxFront = distances[frontInd]
    # maxBack = distances[backInd]
    logger.debug("%s %s", "match distances of tip points:", maxFront)  # , maxBack

    # walk back from first point until we have a non-monotic increase in match distance
    # this becomes our departure point

    INDEX_DELTA = 3
    # FIXME:  index out of bounds case, occurs when the number of shoot points is smaller than
    # various deltas

    # the 3-offset is so that the any small blips do not affect the distance increase threshold
    currI = frontInd + 1
    try:
        while distances[currI + INDEX_DELTA] < maxFront or distances[currI + INDEX_DELTA] > 0.1:
            maxFront = distances[currI]
            currI += 1
    except Exception:
        pass

    # departure index on child shoot
    frontDepI = currI

    if frontDepI + 3 >= len(pathPoints2) - 1:
        frontDepI = juncI

    # departure index of child path and match distance
    [frontDepI, distances[frontDepI]]

    # starting from the frontDepI, reverse direction and step until the distance is greater than 0.1
    frontAngleRefI = frontDepI
    while distances[frontAngleRefI] < 0.1:
        frontAngleRefI -= 1

        if frontAngleRefI < 0:
            frontAngleRefI = 0
            break

    # corresponding point on the parent shoot, the angle on parent becomes our reference angle
    forePathIndex = indices[frontAngleRefI]
    forePathAngle = pathPoints1[forePathIndex][2]
    forePathAngle = normalizeAngle(forePathAngle)

    """ 40 steps away from initial departure point on child shoot,
		step back towards the parent until the angle difference is
		< pi/3
	"""
    newFrontDepI = frontDepI - 40
    if newFrontDepI < 4:
        newFrontDepI = 4

    while fabs(diffAngle(normalizeAngle(pathPoints2[newFrontDepI][2]), forePathAngle)) > pi / 3.0:
        if newFrontDepI < frontDepI:
            newFrontDepI += 1
        else:
            break

    # compute the angle difference from the parent shoot reference angle
    frontDiffAngles = []
    for k in range(len(pathPoints2)):
        if k == newFrontDepI:
            frontDiffAngles.append(None)
        else:
            frontDiffAngles.append(
                fabs(diffAngle(normalizeAngle(pathPoints2[k][2]), forePathAngle))
            )

    # print "frontDepI, backDepI:", frontDepI, backDepI
    # print "frontAngleRefI, backAngleRefI:", frontAngleRefI, backAngleRefI
    # print "forePathAngle, backPathAngle:", forePathAngle, backPathAngle
    # print "newFrontDepI, newBackDepI:", newFrontDepI, newBackDepI
    # print "foreDiff, backDiff:", diffAngle(normalizeAngle(pathPoints2[newFrontDepI][2]+pi),
    # forePathAngle), diffAngle(normalizeAngle(pathPoints2[newBackDepI][2]), backPathAngle)
    # print "frontDiffAngles:", frontDiffAngles
    # print "backDiffAngles:", backDiffAngles
    # print "non monotonic departures:", maxFront, maxBack, frontPoint, backPoint

    return frontDepI, newFrontDepI, forePathIndex, maxFront, frontDiffAngles
