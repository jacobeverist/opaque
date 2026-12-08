import logging
from copy import copy, deepcopy
from math import acos, cos, fabs, pi, sin, sqrt
from typing import Any, NamedTuple

import numpy
import pylab
from numpy import array
from scipy.spatial import KDTree

from darkmapper import output as run_output
from darkmapper.errors import DegenerateInputError

from .constants import CONTIG_DIST, DEP_DIST, DEP_THRESH
from .functions import diffAngle, normalizeAngle
from .icp_compat import matchErrors
from .icp_geometry import closestPointsWithAngle
from .legacy_pose import Pose
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)


class Departure(NamedTuple):
    """Where a node's medial axis leaves a path, at its front (1) and back (2) ends, and how
    well the two overlap (``getMultiDeparturePoint``)."""

    departurePoint1: Any
    angle1: float
    isInterior1: bool
    isExist1: bool
    dist1: float
    maxFront: float
    departurePoint2: Any
    angle2: float
    isInterior2: bool
    isExist2: bool
    dist2: float
    maxBack: float
    contigFrac: float
    overlapSum: float
    angDiff2: float


def getMultiDeparturePoint(
    currPath,
    medial2,
    initPose2,
    estPose2,
    pathIDs,
    nodeID,
    pathPlotCount=0,
    hypID=0,
    particleIndex=0,
    spliceIndex=0,
    plotIter=False,
):

    isExist1 = False
    isInterior1 = False
    departurePoint1 = 0
    angle1 = 0.0
    isExist2 = False
    isInterior2 = False
    departurePoint2 = 0
    angle2 = 0.0

    if len(currPath) == 0:
        # same 15 fields as the final return (dist, maxFront, ..., dist, maxBack, contigFrac,
        # overlapSum, angDiff2)
        return Departure(
            departurePoint1,
            angle1,
            isInterior1,
            isExist1,
            0.0,
            0.0,
            departurePoint2,
            angle2,
            isInterior2,
            isExist2,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        )

    # Assumption:  one section of the medial axis is closely aligned with the path
    poseOrigin = Pose(estPose2)

    points2 = medial2

    points2_offset = poseOrigin.convertLocalOffsetsToGlobal(medial2)

    # 		val1 = pathVec1[0]*pathVec2[0] + pathVec1[1]*pathVec2[1]
    # 		if val1 > 1.0:
    # 			val1 = 1.0
    # 		elif val1 < -1.0:
    # 			val1 = -1.0
    # 		ang1 = acos(val1)

    # 		val2 = pathVec1[0]*pathVec2_R[0] + pathVec1[1]*pathVec2_R[1]
    # 		if val2 > 1.0:
    # 			val2 = 1.0
    # 		elif val2 < -1.0:
    # 			val2 = -1.0
    # 		ang2 = acos(val2)
    #
    # 		angleSum1 += ang1
    # 		angleSum2 += ang2

    # select global path orientation based on which has the smallest angle between tangent vectors
    # print "getDeparturePoint:", i, "angleSum1 =", angleSum1, "angleSum2 =", angleSum2
    # if angleSum1 > angleSum2:
    # pathPoints = pathPointsReverse
    # pathSpline = pathSplineReverse

    pathPoints = currPath

    # tip angles
    angSum1 = 0.0
    angSum2 = 0.0
    angs1 = []
    angs2 = []
    phi1 = normalizeAngle(points2_offset[0][2])
    phi2 = normalizeAngle(points2_offset[-1][2])
    for i in range(10):
        ang1 = normalizeAngle(points2_offset[i][2] - phi1)
        ang2 = normalizeAngle(points2_offset[-i - 1][2] - phi2)
        angSum1 += ang1
        angSum2 += ang2

        angs1.append(ang1 + phi1)
        angs2.append(ang2 + phi2)

    angle1 = angSum1 / 10.0 + phi1
    angle2 = angSum2 / 10.0 + phi2

    # invert one angle so opposite tips have opposite angles
    angle1 = normalizeAngle(angle1 + pi)

    logger.debug("%s %s %s", "ang1:", angle1, angs1)
    logger.debug("%s %s %s", "ang2:", angle2, angs2)
    logger.debug("%s %s", "diff:", diffAngle(angle1, angle2))

    distSum = 0.0
    contigCount = 0
    maxContig = 0
    distances = []
    indices = []
    kdInput = []

    for j in range(0, len(pathPoints)):
        p_1 = pathPoints[j]
        kdInput.append(p_1[0:2])
    kdTree = KDTree(array(kdInput))

    # one query for all points; per point the same search as a query of that point alone
    minDists, nearest = (
        numpy.asarray(v) for v in kdTree.query(array([p[0:2] for p in points2_offset]))
    )
    for i in range(0, len(points2_offset)):
        minDist, i_1 = minDists[i], nearest[i]

        distances.append(minDist)
        indices.append(i_1)
        distSum += minDist

        if minDist < CONTIG_DIST:
            contigCount += 1
            if contigCount > maxContig:
                maxContig = contigCount
        else:
            contigCount = 0

    overlapSum = distSum / float(len(points2_offset))

    DEP_ANG = pi / 6.0

    # Compute the front and back departure points by finding the inflection point on the
    # distance curve
    # these indices become frontDepI and backDepI respectively
    if len(distances) < 5:
        raise DegenerateInputError(f"departure check needs 5 points, got {len(distances)}")
    maxFront = distances[0]
    maxBack = distances[-1]

    currI = 1
    while currI + 3 < len(distances) and distances[currI + 3] < maxFront:
        maxFront = distances[currI]
        currI += 1

    frontDepI = currI

    frontAngleRefI = frontDepI
    while distances[frontAngleRefI] < DEP_DIST:
        frontAngleRefI -= 1

        if frontAngleRefI < 0:
            frontAngleRefI = 0
            break

    forePathIndex = indices[frontAngleRefI]
    forePathAngle = pathPoints[forePathIndex][2]
    forePathAngle = normalizeAngle(forePathAngle + pi)

    # angle checking assumes that the tip angle and the parent ref angle are not oriented the
    # same way
    # such a circumstance arises from a branch event from a featureless node through an intersection
    newFrontDepI = 4
    while (
        fabs(diffAngle(normalizeAngle(points2_offset[newFrontDepI][2] + pi), forePathAngle))
        > DEP_ANG
        or distances[newFrontDepI] > 1.5 * DEP_DIST
    ):
        if newFrontDepI < frontDepI:
            newFrontDepI += 1
        else:
            break

    # print "front:", nodeID, frontDepI, distances[frontDepI], frontAngleRefI, forePathIndex,
    # forePathAngle, angle1, foreDiffAngle, newFrontDepI,
    # diffAngle(normalizeAngle(points2_offset[newFrontDepI][2]+pi), forePathAngle)

    currI = 2
    while currI + 3 <= len(distances) and distances[-currI - 3] < maxBack:
        maxBack = distances[-currI]
        currI += 1

    backDepI = len(distances) - currI

    backAngleRefI = backDepI
    while distances[backAngleRefI] < DEP_DIST:
        backAngleRefI += 1

        if backAngleRefI >= len(distances):
            backAngleRefI = len(distances) - 1
            break

    backPathIndex = indices[backAngleRefI]
    backPathAngle = pathPoints[backPathIndex][2]

    # angle checking assumes that the tip angle and the parent ref angle are not oriented the
    # same way
    # such a circumstance arises from a branch event from a featureless node through an intersection
    newBackDepI = len(distances) - 5
    while (
        fabs(diffAngle(points2_offset[newBackDepI][2], backPathAngle)) > DEP_ANG
        or distances[newBackDepI] > 1.5 * DEP_DIST
    ):
        if newBackDepI > backDepI:
            newBackDepI -= 1
        else:
            break

    # print "back:", nodeID, backDepI, distances[backDepI], backAngleRefI, backPathIndex,
    # backPathAngle, angle2, backDiffAngle, newBackDepI,
    # diffAngle(points2_offset[newBackDepI][2], backPathAngle)

    foreAngDiffs = []
    for i in range(0, len(points2_offset)):
        foreAngDiffs.append(
            fabs(diffAngle(normalizeAngle(points2_offset[i][2] + pi), forePathAngle))
        )

    backAngDiffs = []
    for i in range(0, len(points2_offset)):
        backAngDiffs.append(fabs(diffAngle(points2_offset[i][2], backPathAngle)))

    # reset to the maximum distances
    maxFront = distances[0]
    maxBack = distances[-1]

    # for all the points matched from the local curve to the path curve
    # count the number of times they are matched
    foo = indices[0 : frontDepI + 1]
    d1 = {}
    for i in set(foo):
        d1[i] = foo.count(i)

    foo = indices[backDepI:]
    d2 = {}
    for i in set(foo):
        d2[i] = foo.count(i)

    # find the point that has the most matches
    max1 = max(d1, key=d1.__getitem__)
    max2 = max(d2, key=d2.__getitem__)

    arr1 = numpy.array(deepcopy(indices[0 : frontDepI + 1]))
    arr2 = numpy.array(deepcopy(indices[backDepI:]))
    matchVar1 = arr1.var()
    matchVar2 = arr2.var()

    tipMatch1 = pathPoints[indices[0]]

    # discrepancy distance between tip closest point and average departure point
    dist1 = sqrt(
        (tipMatch1[0] - pathPoints[max1][0]) ** 2 + (tipMatch1[1] - pathPoints[max1][1]) ** 2
    )

    tipMatch2 = pathPoints[indices[-1]]

    # discrepancy distance between tip closest point and average departure point
    dist2 = sqrt(
        (tipMatch2[0] - pathPoints[max2][0]) ** 2 + (tipMatch2[1] - pathPoints[max2][1]) ** 2
    )

    if maxFront > DEP_THRESH:
        departurePoint1 = pathPoints[max1]

        departurePoint1 = deepcopy(points2_offset[newFrontDepI])
        departurePoint1[2] = normalizeAngle(departurePoint1[2] + pi)

        isExist1 = True

        if max1 == 0 or max1 == len(pathPoints) - 1:
            isInterior1 = False
        else:
            isInterior1 = True

    if maxBack > DEP_THRESH:
        departurePoint2 = pathPoints[max2]

        departurePoint2 = points2_offset[newBackDepI]

        isExist2 = True

        if max2 == 0 or max2 == len(pathPoints) - 1:
            isInterior2 = False
        else:
            isInterior2 = True

    contigFrac = float(maxContig) / float(len(points2_offset))

    angDiff2 = abs(diffAngle(initPose2[2], estPose2[2]))

    logger.debug("%s %s %s %s", "returning:", angDiff2, contigFrac, overlapSum)

    # sum of closest points on front and back
    # select the one with minimal cost

    if plotIter:
        pylab.clf()
        xP = []
        yP = []
        for p in points2_offset:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color="b")

        poseOrigin2 = Pose(initPose2)
        points2_offset2 = []
        for p in points2:
            result = poseOrigin2.convertLocalOffsetToGlobal(p)
            points2_offset2.append(result)

        xP = []
        yP = []
        for p in points2_offset2:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color="b", alpha=0.5)

        if True:
            xP = [pathPoints[max1][0]]
            yP = [pathPoints[max1][1]]
            pylab.scatter(xP, yP, color="b")

            xP = [tipMatch1[0]]
            yP = [tipMatch1[1]]
            pylab.scatter(xP, yP, color="r")

            xP = [points2_offset[frontDepI][0]]
            yP = [points2_offset[frontDepI][1]]
            pylab.scatter(xP, yP, color="g")

            xP = [pathPoints[forePathIndex][0]]
            yP = [pathPoints[forePathIndex][1]]
            pylab.scatter(xP, yP, color="y")

            xP = [points2_offset[newFrontDepI][0]]
            yP = [points2_offset[newFrontDepI][1]]
            pylab.scatter(xP, yP, color="m")

        if True:
            xP = [pathPoints[max2][0]]
            yP = [pathPoints[max2][1]]
            pylab.scatter(xP, yP, color="b")

            xP = [tipMatch2[0]]
            yP = [tipMatch2[1]]
            pylab.scatter(xP, yP, color="r")

            xP = [points2_offset[backDepI][0]]
            yP = [points2_offset[backDepI][1]]
            pylab.scatter(xP, yP, color="g")

            xP = [pathPoints[backPathIndex][0]]
            yP = [pathPoints[backPathIndex][1]]
            pylab.scatter(xP, yP, color="y")

            xP = [points2_offset[newBackDepI][0]]
            yP = [points2_offset[newBackDepI][1]]
            pylab.scatter(xP, yP, color="m")

        xP = []
        yP = []
        for p in pathPoints:
            xP.append(p[0])
            yP.append(p[1])
        if run_output.plots:
            pylab.plot(xP, yP, color="r")

            pylab.axis("equal")
            # pylab.xlim(-5,10)
            # pylab.ylim(-8,8)
            # pylab.title("nodeID %d: %d %d" % (nodeID, isInterior, isExist))
            # pylab.title("%d: %1.2f, %1.2f, %1.2f, %1.2f, %1.2f, %1.2f, %1.2f, %1.2f, [%d,%d]
            # [%d,%d]" % (nodeID, maxFront, maxBack, dist1, dist2, matchVar1, matchVar2,
            # angle1, angle2, isExist1, isExist2, isInterior1, isInterior2))
            pylab.title(
                "%d %s: [%d,%d] [%d,%d] %1.2f %1.2f %1.2f %1.2f"
                % (
                    nodeID,
                    repr(pathIDs),
                    isExist1,
                    isExist2,
                    isInterior1,
                    isInterior2,
                    contigFrac,
                    angDiff2,
                    angle1,
                    angle2,
                )
            )
            pylab.savefig(
                "multi_departure_%04u_%02u_%04u_%03u_%01u.png"
                % (nodeID, hypID, pathPlotCount, spliceIndex, particleIndex)
            )

    logger.debug(
        "%s",
        "multi_departure %d: %1.2f %1.2f %1.2f, %1.2f, %1.2f, %1.2f, %1.2f, %1.2f, %1.2f, %1.2f, [%d,%d] [%d,%d], [%d,%d]"
        % (
            nodeID,
            angDiff2,
            contigFrac,
            maxFront,
            maxBack,
            dist1,
            dist2,
            matchVar1,
            matchVar2,
            angle1,
            angle2,
            isExist1,
            isExist2,
            isInterior1,
            isInterior2,
            frontDepI,
            backDepI,
        ),
    )

    # if the medial axis does not overlap the path contiguously enough, mark a high discrepancy
    # if float(maxContig)/float(len(points2_offset)) < 0.4:
    # 	dist1 = 1e100
    # 	dist2 = 1e100

    # return departurePoint, isInterior, isExist
    # return departurePoint1, angle1, isInterior1, isExist1, dist1, departurePoint2, angle2,
    # isInterior2, isExist2, dist2
    return Departure(
        departurePoint1,
        angle1,
        isInterior1,
        isExist1,
        dist1,
        maxFront,
        departurePoint2,
        angle2,
        isInterior2,
        isExist2,
        dist2,
        maxBack,
        contigFrac,
        overlapSum,
        angDiff2,
    )


def orientPath(globalPath, globalRefPath, dist_thresh=0.5):

    # read only: SplineFit keeps its points and does not change them
    globalPathReverse = globalPath[::-1]

    refSpline1 = SplineFit(globalRefPath, smooth=0.1)
    globalSpline = SplineFit(globalPath, smooth=0.1)
    globalSplineReverse = SplineFit(globalPathReverse, smooth=0.1)

    pathPoints = globalSpline.getUniformSamples()
    pathPointsReverse = globalSplineReverse.getUniformSamples()

    angleSum1 = 0.0
    angleSum2 = 0.0

    kdTree = KDTree(array([p[0:2] for p in globalPath]))

    # the closest path point of each reference point, and the u and tangent of each matched pair,
    # in one batch per spline: per point the same searches and arithmetic
    queryPoints = array([p[0:2] for p in globalRefPath], dtype=float).reshape(-1, 2)
    minDists, nearest = (numpy.asarray(v) for v in kdTree.query(queryPoints))
    matched = [i for i in range(len(globalRefPath)) if minDists[i] < dist_thresh]
    points1 = [globalRefPath[i] for i in matched]
    points2 = [globalPath[nearest[i]] for i in matched]
    vecs1 = refSpline1.getUVectorSet(refSpline1.findUSet(points1))
    vecs2 = globalSpline.getUVectorSet(globalSpline.findUSet(points2))
    vecs2_R = globalSplineReverse.getUVectorSet(globalSplineReverse.findUSet(points2))

    for pathVec1, pathVec2, pathVec2_R in zip(vecs1, vecs2, vecs2_R, strict=True):
        val1 = pathVec1[0] * pathVec2[0] + pathVec1[1] * pathVec2[1]
        if val1 > 1.0:
            val1 = 1.0
        elif val1 < -1.0:
            val1 = -1.0
        ang1 = acos(val1)

        val2 = pathVec1[0] * pathVec2_R[0] + pathVec1[1] * pathVec2_R[1]
        if val2 > 1.0:
            val2 = 1.0
        elif val2 < -1.0:
            val2 = -1.0
        ang2 = acos(val2)

        angleSum1 += ang1
        angleSum2 += ang2

    # select global path orientation based on which has the smallest angle between tangent vectors
    logger.debug("%s %s %s %s", "angleSum1 =", angleSum1, "angleSum2 =", angleSum2)
    if angleSum1 > angleSum2:
        orientedGlobalPath = pathPointsReverse
    else:
        orientedGlobalPath = pathPoints

    return orientedGlobalPath


def orientPathLean(globalPath, globalRefPath, dist_thresh=0.5):
    # orientation detection without SplineFit object
    if not globalPath:
        # nothing to orient; getMultiDeparturePoint takes an empty path
        return []

    # new point lists: the path points are flat [x, y, angle]
    globalPathReverse = [[*p[:2], normalizeAngle(p[2] + pi), *p[3:]] for p in reversed(globalPath)]

    pathPoints = globalPath
    pathPointsReverse = globalPathReverse

    angleSum1 = 0.0
    angleSum2 = 0.0

    kdInput = []
    for j in range(0, len(globalPath)):
        p_2 = globalPath[j]
        kdInput.append(p_2[0:2])
    kdTree = KDTree(array(kdInput))

    kdInput_R = []
    for j in range(0, len(globalPathReverse)):
        p_2_R = globalPathReverse[j]
        kdInput_R.append(p_2_R[0:2])
    kdTree_R = KDTree(array(kdInput_R))

    # one query per tree for all points; per point the same search as a query of it alone
    queryPoints = array([p[0:2] for p in globalRefPath]).reshape(-1, 2)
    nearest = numpy.asarray(kdTree.query(queryPoints)[1])
    minDists_R, nearest_R = (numpy.asarray(v) for v in kdTree_R.query(queryPoints))
    for i in range(0, len(globalRefPath)):
        p_1 = globalRefPath[i]
        p_2 = globalPath[nearest[i]]
        minDist = minDists_R[i]
        p_2_R = globalPathReverse[nearest_R[i]]

        if minDist < dist_thresh:
            pathVec1 = [cos(p_1[2]), sin(p_1[2])]
            pathVec2 = [cos(p_2[2]), sin(p_2[2])]
            pathVec2_R = [cos(p_2_R[2]), sin(p_2_R[2])]

            val1 = pathVec1[0] * pathVec2[0] + pathVec1[1] * pathVec2[1]
            if val1 > 1.0:
                val1 = 1.0
            elif val1 < -1.0:
                val1 = -1.0
            ang1 = acos(val1)

            val2 = pathVec1[0] * pathVec2_R[0] + pathVec1[1] * pathVec2_R[1]
            if val2 > 1.0:
                val2 = 1.0
            elif val2 < -1.0:
                val2 = -1.0
            ang2 = acos(val2)

            angleSum1 += ang1
            angleSum2 += ang2

    # select global path orientation based on which has the smallest angle between tangent vectors
    logger.debug("%s %s %s %s", "angleSum1 =", angleSum1, "angleSum2 =", angleSum2)
    if angleSum1 > angleSum2:
        orientedGlobalPath = pathPointsReverse
    else:
        orientedGlobalPath = pathPoints

    return orientedGlobalPath


def computeVectorCovariance(vec, x_var, y_var):

    c11 = x_var
    c12 = c21 = 0.0
    c22 = y_var

    mag = sqrt(vec[0] ** 2 + vec[1] ** 2)
    normVec = [vec[0] / mag, vec[1] / mag]

    if normVec[1] == 0:
        r22 = r11 = 1.0
        r12 = r21 = 0.0

    else:
        B = -1 / (normVec[1] + normVec[0] ** 2 / normVec[1])
        A = -normVec[0] * B / normVec[1]

        r22 = r11 = A
        r12 = -B
        r21 = B

    res11 = r11 * (c11 * r11 + c12 * r21) + r21 * (c21 * r11 + c22 * r21)
    res12 = r11 * (c11 * r12 + c12 * r22) + r21 * (c21 * r12 + c22 * r22)
    res21 = r12 * (c11 * r11 + c12 * r21) + r22 * (c21 * r11 + c22 * r21)
    res22 = r12 * (c11 * r12 + c12 * r22) + r22 * (c21 * r12 + c22 * r22)

    Ca = [[res11, res12], [res21, res22]]

    return Ca


def addGPACVectorCovariance(points, high_var=1.0, low_var=0.001):

    newPoints = []

    for p in points:
        # C = numpy.matrix([	[high_var, 0.0],
        # 		[0.0, high_var]
        # 		])
        C = [[high_var, 0.0], [0.0, high_var]]

        # the covariance matrix that enforces the point-to-plane constraint
        normVec = [cos(p[2] + pi / 2.0), sin(p[2] + pi / 2.0)]
        C = computeVectorCovariance(normVec, low_var, high_var)

        newPoints.append([p[0], p[1], C])

    return newPoints


def findClosestPointInA(a_trans, b):

    minDist = 1e100
    minPoint = None
    min_i = 0

    for i in range(len(a_trans)):
        p = a_trans[i]

        dist = sqrt((p[0] - b[0]) ** 2 + (p[1] - b[1]) ** 2)
        if dist < minDist:
            minPoint = copy(p)
            minDist = dist
            min_i = i

    if minPoint is not None:
        return minPoint, min_i, minDist
    else:
        raise DegenerateInputError("findClosestPointInA: not (minPoint is not None)")


def getCurveOverlap(curve1, curve2, plotIter=False, overlapPlotCount=0):

    if len(curve1) == 0 or len(curve2) == 0:
        return 1e100

    minMatchDist2 = 0.2

    # read only: addGPACVectorCovariance builds new points
    vecPoints1 = curve1
    vecPoints2 = curve2

    curvePoints1 = addGPACVectorCovariance(vecPoints1, high_var=0.05, low_var=0.001)
    curvePoints2 = addGPACVectorCovariance(vecPoints2, high_var=0.05, low_var=0.001)

    # for every point of curve2, its closest point of curve1 within pi/8 of its angle (or of the
    # opposite angle)
    nearest, nearestDist = closestPointsWithAngle(vecPoints1, vecPoints2, pi / 8.0)

    support_pairs = []
    for i in range(len(vecPoints2)):
        minI, minDist = nearest[i], nearestDist[i]

        if minDist <= minMatchDist2:
            C2 = curvePoints2[i][2]
            C1 = curvePoints1[minI][2]

            # we store the untransformed point, but the transformed covariance of the A point
            support_pairs.append([curvePoints2[i], curvePoints1[minI], C2, C1])

    cost = 0.0
    if len(support_pairs) == 0:
        cost = 1e100
    else:
        # match error of every pair in one call (was computeMatchErrorP per pair)
        vals = matchErrors([0.0, 0.0, 0.0], support_pairs)
        sum1 = sum(vals, 0.0)

        cost = sum1 / len(support_pairs)

    if plotIter:
        pylab.clf()

        xP = []
        yP = []
        for p in vecPoints1:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color="r")

        xP = []
        yP = []
        for p in vecPoints2:
            xP.append(p[0])
            yP.append(p[1])
        if run_output.plots:
            pylab.plot(xP, yP, color="b")

            for pair in support_pairs:
                p1 = pair[0]
                p2 = pair[1]
                xP = [p1[0], p2[0]]
                yP = [p1[1], p2[1]]
                pylab.plot(xP, yP)

            pylab.xlim(-5, 10)
            pylab.ylim(-8, 8)
            pylab.title("cost = %f, count = %d" % (cost, len(support_pairs)))
            pylab.savefig("overlapCost_%04u.png" % overlapPlotCount)

    if len(support_pairs) == 0:
        return 1e100

    return cost


# displace the point by the offset only.  No covariance


def dispOffset(p, offset):
    xd = offset[0]
    yd = offset[1]
    theta = offset[2]

    px = p[0]
    py = p[1]

    p_off = [px * cos(theta) - py * sin(theta) + xd, px * sin(theta) + py * cos(theta) + yd]

    return p_off


# displace the point by the offset plus modify it's covariance


def dispPoint(p, offset):

    xd = offset[0]
    yd = offset[1]
    theta = offset[2]

    # T = numpy.matrix([	[math.cos(theta), -math.sin(theta), xd],
    # 		[math.sin(theta), math.cos(theta), yd],
    # 		[0.0, 0.0, 1.0]
    # 		])

    px = p[0]
    py = p[1]

    tx = px * cos(theta) - py * sin(theta) + xd
    ty = px * sin(theta) + py * cos(theta) + yd

    p_off = [tx, ty]

    Cv = p[2]

    r11 = cos(theta)
    r12 = -sin(theta)
    r21 = sin(theta)
    r22 = r11

    c11 = Cv[0][0]
    c12 = Cv[0][1]
    c21 = Cv[1][0]
    c22 = Cv[1][1]

    res11 = r11 * (c11 * r11 + c12 * r12) + r12 * (c21 * r11 + c22 * r12)
    res12 = r11 * (c11 * r21 + c12 * r22) + r12 * (c21 * r21 + c22 * r22)
    res21 = r21 * (c11 * r11 + c12 * r12) + r22 * (c21 * r11 + c22 * r12)
    res22 = r21 * (c11 * r21 + c12 * r22) + r22 * (c21 * r21 + c22 * r22)

    Ca = [[res11, res12], [res21, res22]]
    p_off.append(Ca)

    return p_off


def draw_matches(match_pairs, offset, axes: Any = 0):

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
