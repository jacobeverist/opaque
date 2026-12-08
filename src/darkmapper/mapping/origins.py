"""Common origin of two paths: the point where their alignment is computed (moved from branches)."""

import logging
import math
from operator import itemgetter

import numpy

from darkmapper.errors import DegenerateInputError

from .legacy_pose import Pose
from .skeleton_paths import (
    computePathAngleVariance,
)
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)


def selectCommonOrigin(globalPath1, globalPath2):
    # FIXME:  change function so that it always returns a common pair, biasing towards it's
    # current location
    # alternately, make a new function that gives the option to enforce locality to common pair

    globalSpline1 = SplineFit(globalPath1, smooth=0.1)
    globalSpline2 = SplineFit(globalPath2, smooth=0.1)

    globalSamples1 = globalSpline1.getUniformSamples(spacing=0.04)
    globalSamples2 = globalSpline2.getUniformSamples(spacing=0.04)

    # compute the local variance of the angle
    globalVar1 = computePathAngleVariance(globalSamples1)
    globalVar2 = computePathAngleVariance(globalSamples2)

    # now lets find closest points and save their local variances
    closestPairs = []
    allPairs = []

    # stay 1/20th away from terminators of both shoot curves
    pathRail1 = int(len(globalSamples1) / 20.0)
    pathRail2 = int(len(globalSamples2) / 20.0)

    logger.debug(
        "%s %s %s %s %s", "rails:", len(globalSamples1), len(globalSamples2), pathRail1, pathRail2
    )

    for i in range(pathRail1, len(globalSamples1) - pathRail1):
        pG = globalSamples1[i]
        minDist = 1e100
        minJ = -1
        for j in range(pathRail2, len(globalSamples2) - pathRail2):
            pM = globalSamples2[j]
            dist = math.sqrt((pG[0] - pM[0]) ** 2 + (pG[1] - pM[1]) ** 2)

            if dist < minDist:
                minDist = dist
                minJ = j

        if minJ >= 0:  # a match inside the end margins (none when a curve is too short)
            allPairs.append(
                (
                    i,
                    minJ,
                    minDist,
                    globalVar1[i][0],
                    globalVar2[minJ][0],
                    globalVar1[i][1],
                    globalVar2[minJ][1],
                )
            )

    for j in range(pathRail2, len(globalSamples2) - pathRail2):
        pM = globalSamples2[j]
        minDist = 1e100
        minI = -1
        for i in range(pathRail1, len(globalSamples1) - pathRail1):
            pG = globalSamples1[i]
            dist = math.sqrt((pG[0] - pM[0]) ** 2 + (pG[1] - pM[1]) ** 2)

            if dist < minDist:
                minDist = dist
                minI = i

        if minI >= 0:  # a match inside the end margins (none when a curve is too short)
            allPairs.append(
                (
                    minI,
                    j,
                    minDist,
                    globalVar1[minI][0],
                    globalVar2[j][0],
                    globalVar1[minI][1],
                    globalVar2[j][1],
                )
            )

    # remove duplicates
    allPairs = list(set(allPairs))

    # sorty by match distance
    if not allPairs:
        raise DegenerateInputError("selectCommonOrigin: curves too short to match")

    allPairs = sorted(allPairs, key=itemgetter(2))

    maxDistThresh = allPairs[-1][2]
    minDistThresh = 0.1

    # ensure that the while loop is executed at least once
    if minDistThresh > maxDistThresh:
        maxDistThresh = minDistThresh

    logger.debug("%s %s %s", "minDistThresh,maxDistThresh =", allPairs[0][2], allPairs[-1][2])

    originU2 = 0.5
    originU1 = 0.5

    cPoint2 = []
    cPoint1 = []

    while minDistThresh <= maxDistThresh:
        closestPairs = []
        for pair in allPairs:
            if pair[2] < minDistThresh:
                closestPairs.append(pair)

        # sort by lowest angular variance
        closestPairs = sorted(closestPairs, key=itemgetter(5, 6))

        logger.debug("%s %s %s", len(closestPairs), "closest pairs for dist", minDistThresh)

        if len(closestPairs) > 0:
            originU2 = globalSpline2.findU(globalSamples2[closestPairs[0][1]])
            originU1 = globalSpline1.findU(globalSamples1[closestPairs[0][0]])

            cPoint2 = globalSamples2[closestPairs[0][1]]
            cPoint1 = globalSamples1[closestPairs[0][0]]

            break

        minDistThresh += 0.1

    u2 = originU2
    u1 = originU1

    return u1, u2, cPoint1, cPoint2


def selectLocalCommonOrigin(globalPath, medial1, estPose1):

    poseOrigin = Pose(estPose1)

    # FIXME:  change function so that it always returns a common pair, biasing towards it's
    # current location
    # alternately, make a new function that gives the option to enforce locality to common pair

    globalSpline = SplineFit(globalPath, smooth=0.1)
    medialSpline1 = SplineFit(medial1, smooth=0.1)

    globalSamples = globalSpline.getUniformSamples(spacing=0.04)
    medialSamples = medialSpline1.getUniformSamples(spacing=0.04)

    globalMedialSamples = []
    for p in medialSamples:
        result = poseOrigin.convertLocalOffsetToGlobal(p)
        globalMedialSamples.append(result)

    # compute the local variance of the angle
    globalVar = computePathAngleVariance(globalSamples)
    medialVar = computePathAngleVariance(globalMedialSamples)

    # now lets find closest points and save their local variances
    closestPairs = []
    allPairs = []

    pathRail = int(len(globalSamples) / 20.0)
    medialRail = int(len(globalMedialSamples) / 20.0)

    logger.debug(
        "%s %s %s %s %s",
        "rails:",
        len(globalSamples),
        len(globalMedialSamples),
        pathRail,
        medialRail,
    )

    # the closest medial sample of each path sample and the closest path sample of each medial
    # sample, inside the end margins: the per-pair distances of the former double loops
    # (libm pow, as Python's float ** 2) and their first minimum
    iRange = range(pathRail, len(globalSamples) - pathRail)
    jRange = range(medialRail, len(globalMedialSamples) - medialRail)
    if len(iRange) > 0 and len(jRange) > 0:
        g = numpy.array([p[:2] for p in globalSamples[iRange.start : iRange.stop]], dtype=float)
        m = numpy.array(
            [p[:2] for p in globalMedialSamples[jRange.start : jRange.stop]], dtype=float
        )
        dx = g[:, 0:1] - m[:, 0]
        dy = g[:, 1:2] - m[:, 1]
        two = numpy.full(dx.shape, 2.0)
        dist = numpy.sqrt(numpy.power(dx, two) + numpy.power(dy, two))
        rowJ = numpy.argmin(dist, axis=1)
        colI = numpy.argmin(dist, axis=0)
        rowDist = dist[numpy.arange(len(iRange)), rowJ].tolist()
        colDist = dist[colI, numpy.arange(len(jRange))].tolist()
        for k, (minJ, minDist) in enumerate(zip(rowJ.tolist(), rowDist, strict=True)):
            i, minJ = iRange[k], jRange[minJ]
            allPairs.append(
                (
                    i,
                    minJ,
                    minDist,
                    globalVar[i][0],
                    medialVar[minJ][0],
                    globalVar[i][1],
                    medialVar[minJ][1],
                )
            )
        for k, (minI, minDist) in enumerate(zip(colI.tolist(), colDist, strict=True)):
            j, minI = jRange[k], iRange[minI]
            allPairs.append(
                (
                    minI,
                    j,
                    minDist,
                    globalVar[minI][0],
                    medialVar[j][0],
                    globalVar[minI][1],
                    medialVar[j][1],
                )
            )

    # remove duplicates
    allPairs = list(set(allPairs))

    if not allPairs:
        raise DegenerateInputError("selectLocalCommonOrigin: curves too short to match")

    allPairs = sorted(allPairs, key=itemgetter(2))

    maxDistThresh = allPairs[-1][2]
    minDistThresh = 0.1

    # ensure that the while loop is executed at least once
    if minDistThresh > maxDistThresh:
        maxDistThresh = minDistThresh

    logger.debug("%s %s %s", "minDistThresh,maxDistThresh =", allPairs[0][2], allPairs[-1][2])

    originU2 = 0.5
    originU1 = 0.5

    while minDistThresh <= maxDistThresh:
        closestPairs = []
        for pair in allPairs:
            if pair[2] < minDistThresh:
                closestPairs.append(pair)

        # sort by lowest angular variance
        closestPairs = sorted(closestPairs, key=itemgetter(5, 6))

        logger.debug("%s %s %s", len(closestPairs), "closest pairs for dist", minDistThresh)

        if len(closestPairs) > 0:
            originU2 = medialSpline1.findU(medialSamples[closestPairs[0][1]])
            originU1 = globalSpline.findU(globalSamples[closestPairs[0][0]])

            break

        minDistThresh += 0.1

    u2 = originU2
    u1 = originU1

    return u1, u2
