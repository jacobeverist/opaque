"""Departure and divergence points between a path and a node's medial axis (from shoots.py)."""

import logging
from math import acos, fabs, sqrt

from numpy import array
from scipy.spatial import cKDTree  # pyright: ignore[reportAttributeAccessIssue]

from darkmapper.errors import DegenerateInputError, InvariantError, NoSolutionError

from . import icp_geometry
from .functions import (
    diffAngle,
)
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)


def getSoupDivergence(
    globalJunctionPose,
    pointSoup,
    path2,
    angThresh=0.8,
):
    # return exception if we receive an invalid path
    if len(path2) == 0:
        logger.debug("path2 has zero length")
        raise DegenerateInputError("getSoupDivergence: len(path2) == 0")

    pointSoupTree = cKDTree(array(pointSoup))

    # for each point on the child path, find its closest pair on the parent path
    path2Spline = SplineFit(path2)
    pathPoints2 = path2Spline.getUniformSamples()

    distances = []
    indices = []
    for i in range(0, len(pathPoints2)):
        p_2 = pathPoints2[i]
        queryPoint = p_2[0:2]
        minDist, i_1 = pointSoupTree.query(array(queryPoint))

        # keep the distance information
        distances.append(minDist)
        # and the associated index of the point on the parent path
        indices.append(i_1)

    DIST_THRESH = 0.3

    if not distances:
        raise DegenerateInputError("departure check on an empty path")

    # find the point that first crosses distance threshold, else the last point
    currI = 0
    while currI < len(distances) - 1 and distances[currI] > DIST_THRESH:
        currI += 1

    frontPoint = pointSoup[indices[currI]]
    frontIndex = currI

    currI = len(distances) - 1
    while currI >= 0 and distances[currI] > DIST_THRESH:
        currI -= 1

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

    frontNoDiverge = False
    backNoDiverge = False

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
        frontNoDiverge = True
        frontPose = [frontPoint[0], frontPoint[1], 0.0]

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

    return frontNoDiverge, backNoDiverge


def getSimpleSoupDeparture(
    tipPoint_G,
    globalJunctionPose,
    pointSoup,
    path2,
    angThresh=0.8,
):
    # return exception if we receive an invalid path
    if len(path2) == 0:
        logger.debug("path2 has zero length")
        raise DegenerateInputError("getSimpleSoupDeparture: len(path2) == 0")

    pointSoupTree = cKDTree(array(pointSoup))

    # for each point on the child path, find its closest pair on the parent path
    path2Spline = SplineFit(path2)
    pathPoints2 = path2Spline.getUniformSamples()

    distances = []
    indices = []
    for i in range(0, len(pathPoints2)):
        p_2 = pathPoints2[i]
        queryPoint = p_2[0:2]
        minDist, i_1 = pointSoupTree.query(array(queryPoint))

        # keep the distance information
        distances.append(minDist)
        # and the associated index of the point on the parent path
        indices.append(i_1)

    DIST_THRESH = 0.1

    if not distances:
        raise DegenerateInputError("departure check on an empty path")

    # find the point that first crosses distance threshold, else the last point
    currI = 0
    while currI < len(distances) - 1 and distances[currI] > DIST_THRESH:
        currI += 1

    frontPoint = pointSoup[indices[currI]]
    frontIndex = currI

    currI = len(distances) - 1
    while currI >= 0 and distances[currI] > DIST_THRESH:
        currI -= 1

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
        tipDist1 = sqrt(
            (pathPoints2[0][0] - tipPoint_G[0]) ** 2 + (pathPoints2[0][1] - tipPoint_G[1]) ** 2
        )
        tipDist2 = sqrt(
            (pathPoints2[-1][0] - tipPoint_G[0]) ** 2 + (pathPoints2[-1][1] - tipPoint_G[1]) ** 2
        )
    else:
        tipDist1 = 0.0
        tipDist2 = 0.0

    frontNoDiverge = False
    backNoDiverge = False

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
        frontNoDiverge = True
        frontPose = [frontPoint[0], frontPoint[1], 0.0]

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
    raise NoSolutionError("getSimpleSoupDeparture: unexpected state")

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
    raise InvariantError("getSimpleSoupDeparture: unexpected state")


def getClosestPairs(pathPoints2, pathPoints1):
    # for each point on the child path, find its closest pair on the parent path
    distances = []
    indices = []

    find1 = icp_geometry.closest_finder(pathPoints1)
    for i in range(0, len(pathPoints2)):
        p_2 = pathPoints2[i]
        i_1, minDist = find1(p_2)

        # keep the distance information
        distances.append(minDist)
        # and the associated index of the point on the parent path
        indices.append(i_1)

    return distances, indices
