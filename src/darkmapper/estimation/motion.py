"""Motion model: the pose of a new node pair from the previous pair (a step or a pose change
in place) and the medial-axis overlap constraints behind it (moved from map_process.py)."""

import logging
from copy import deepcopy
from math import sqrt

from numpy import matrix

from darkmapper.mapping import gen_icp, icp_geometry
from darkmapper.mapping.functions import diffAngle, logFunction
from darkmapper.mapping.legacy_pose import Pose
from darkmapper.mapping.spline_fit import SplineFit
from darkmapper.mapping.stable_curve import StableCurve

logger = logging.getLogger(__name__)


@logFunction
def getInPlaceGuess(poseData, nodeID1, nodeID2, estPose1, estPose2, supportLine, direction):
    # poseData = mapHyp.poseData

    # PERFORM INPLACE CONSTRAINT BETWEEN PAIR
    # supportLine = mapHyp.paths[0]

    # posture1 = poseData.correctedPostures[nodeID1]
    # posture2 = poseData.correctedPostures[nodeID2]
    # medial1 = poseData.medialLongPaths[nodeID1][0]
    # medial2 = poseData.medialLongPaths[nodeID2][0]

    # estPose1 = mapHyp.nodePoses[nodeID1]
    # estPose2 = mapHyp.nodePoses[nodeID2]

    transform = makeInPlaceConstraint(poseData, nodeID1, nodeID2)

    offset1 = [transform[0, 0], transform[1, 0], transform[2, 0]]

    if len(supportLine) == 0:
        resultSum1 = 1e100
    else:
        # def checkSupport(estPose1, medial2, nodeID1, nodeID2, offset, supportLine):
        medial2 = poseData.medialAxes[nodeID2]
        # estPose1 = mapHyp.nodePoses[nodeID1]
        resultSum1 = checkSupport(estPose1, medial2, nodeID1, nodeID2, offset1, supportLine)

    if poseData.numLeafs[nodeID1] > 2 or poseData.numLeafs[nodeID2] > 2:
        transform, overHist = makeMultiJunctionMedialOverlapConstraint(
            poseData,
            nodeID1,
            nodeID2,
            estPose1,
            estPose2,
            isMove=False,
            inPlace=False,
            isForward=direction,
        )
    else:
        transform, overHist = makeMedialOverlapConstraint(
            poseData,
            nodeID1,
            nodeID2,
            estPose1,
            estPose2,
            isMove=False,
            inPlace=True,
            isForward=direction,
        )

    offset3 = [transform[0, 0], transform[1, 0], transform[2, 0]]
    if len(supportLine) == 0:
        resultSum3 = 1e100
    else:
        # def checkSupport(estPose1, medial2, nodeID1, nodeID2, offset, supportLine):
        medial2 = poseData.medialAxes[nodeID2]
        # estPose1 = mapHyp.nodePoses[nodeID1]
        resultSum3 = checkSupport(estPose1, medial2, nodeID1, nodeID2, offset3, supportLine)

    logger.debug("%s %s %s", "INPLACE sums:", resultSum1, resultSum3)

    # poseOrigin = Pose(mapHyp.nodePoses[nodeID1])
    poseOrigin = Pose(estPose1)

    if len(supportLine) > 0 and resultSum1 < resultSum3 and resultSum3 - resultSum1 > 100.0:
        newEstPose2 = poseOrigin.convertLocalOffsetToGlobal(offset1)
        # mapHyp.nodePoses[nodeID2] = estPose2
    else:
        newEstPose2 = poseOrigin.convertLocalOffsetToGlobal(offset3)
        # mapHyp.nodePoses[nodeID2] = estPose2

    return newEstPose2


@logFunction
def getStepGuess(poseData, nodeID0, nodeID2, estPose0, estPose2, direction, distEst=0.5):
    # poseData = mapHyp.poseData

    # ESTIMATE TRAVEL WITH MEDIAL OVERLAP CONSTRAINT OF EVEN NUMBER POSE
    if nodeID2 >= 2:
        # estPose0 = mapHyp.nodePoses[nodeID0]
        # estPose2 = mapHyp.nodePoses[nodeID2]

        if poseData.numLeafs[nodeID0] > 2 or poseData.numLeafs[nodeID2] > 2:
            transform, hist1 = makeMultiJunctionMedialOverlapConstraint(
                poseData, nodeID0, nodeID2, estPose0, estPose2, isMove=True, isForward=direction
            )
        else:
            transform1, hist1 = makeMedialOverlapConstraint(
                poseData,
                nodeID0,
                nodeID2,
                estPose0,
                estPose2,
                isMove=True,
                isForward=direction,
                distEst=distEst,
            )
            if hist1[2] > 0 or hist1[1] > 10 and hist1[2] == 0:
                transform2, hist2 = makeMedialOverlapConstraint(
                    poseData,
                    nodeID0,
                    nodeID2,
                    estPose0,
                    estPose2,
                    isMove=True,
                    isForward=not direction,
                    distEst=distEst,
                )

                if hist1[2] < hist2[2]:
                    transform = transform1
                else:
                    if hist1[1] <= hist2[1]:
                        transform = transform1
                    else:
                        transform = transform2
            else:
                transform = transform1

        offset = [transform[0, 0], transform[1, 0], transform[2, 0]]
        poseOrigin = Pose(estPose0)
        newEstPose2 = poseOrigin.convertLocalOffsetToGlobal(offset)
        return newEstPose2

    # mapHyp.nodePoses[nodeID2] = estPose2

    return estPose2


@logFunction
def makeInPlaceConstraint(poseData, nodeID1, nodeID2):

    # poseData = mapHyp.poseData
    originPosture = poseData.correctedPostures[nodeID1]
    newPosture = poseData.correctedPostures[nodeID2]
    medial1 = poseData.medialLongPaths[nodeID1][0]
    medial2 = poseData.medialLongPaths[nodeID2][0]

    # compute the new posture
    # 1. compute the GPAC pose
    # 2. perform correction of GPAC pose
    # 3. compute location of rootPose from corrected GPAC pose

    # node1 is the front poke node
    # nodes is the back poke node

    # originPosture = posture1
    # newPosture = posture2

    originCurve = StableCurve(originPosture)
    originForePose, originBackPose = originCurve.getPoses()

    originForeProfile = Pose(originForePose)
    originBackProfile = Pose(originBackPose)

    originForePosture = []
    originBackPosture = []
    for i in range(len(originPosture)):
        originForePosture.append(originForeProfile.convertGlobalPoseToLocal(originPosture[i]))
    for i in range(len(originPosture)):
        originBackPosture.append(originBackProfile.convertGlobalPoseToLocal(originPosture[i]))

    localPosture = newPosture
    localCurve = StableCurve(localPosture)

    localForePose, localBackPose = localCurve.getPoses()

    localForeProfile = Pose(localForePose)
    localBackProfile = Pose(localBackPose)

    localForePosture = []
    localBackPosture = []
    for i in range(len(localPosture)):
        localForePosture.append(localForeProfile.convertGlobalPoseToLocal(localPosture[i]))
    for i in range(len(localPosture)):
        localBackPosture.append(localBackProfile.convertGlobalPoseToLocal(localPosture[i]))

    foreCost = 0.0
    for j in range(0, 20):
        p1 = originForePosture[j]
        p2 = localForePosture[j]

        foreCost += sqrt((p2[0] - p1[0]) ** 2 + (p2[1] - p1[1]) ** 2)

    backCost = 0.0
    for j in range(20, 39):
        p1 = originBackPosture[j]
        p2 = localBackPosture[j]

        backCost += sqrt((p2[0] - p1[0]) ** 2 + (p2[1] - p1[1]) ** 2)

    angle = 0.0

    correctedGPACPose1 = localBackProfile.convertLocalOffsetToGlobal([0.0, 0.0, angle])
    correctedGPACPose2 = localForeProfile.convertLocalOffsetToGlobal([0.0, 0.0, angle])
    correctedProfile1 = Pose(correctedGPACPose1)
    correctedProfile2 = Pose(correctedGPACPose2)

    localRootOffset3_1 = correctedProfile1.convertGlobalPoseToLocal([0.0, 0.0, 0.0])
    localRootOffset3_2 = correctedProfile2.convertGlobalPoseToLocal([0.0, 0.0, 0.0])

    offset1 = originBackProfile.convertLocalOffsetToGlobal(localRootOffset3_1)
    offset2 = originForeProfile.convertLocalOffsetToGlobal(localRootOffset3_2)

    # except the case where one node has not updated
    cost1, matchCount1 = computeMedialError(nodeID1, nodeID2, offset1, medial1, medial2)
    cost2, matchCount2 = computeMedialError(nodeID1, nodeID2, offset2, medial1, medial2)

    if cost1 < cost2:
        correctedGPACPose = localBackProfile.convertLocalOffsetToGlobal([0.0, 0.0, angle])
    else:
        correctedGPACPose = localForeProfile.convertLocalOffsetToGlobal([0.0, 0.0, angle])

    correctedProfile = Pose(correctedGPACPose)

    # offset from 0,0 to newGPACPose
    # rootPose from neg. offset from correctedGPACPose
    localRootOffset3 = correctedProfile.convertGlobalPoseToLocal([0.0, 0.0, 0.0])

    if cost1 < cost2:
        offset = originBackProfile.convertLocalOffsetToGlobal(localRootOffset3)
    else:
        offset = originForeProfile.convertLocalOffsetToGlobal(localRootOffset3)

    transform = matrix([[offset[0]], [offset[1]], [offset[2]]])

    return transform


@logFunction
def computeMedialError(nodeID1, nodeID2, offset, medial1, medial2, minMatchDist=2.0):

    # poseData = mapHyp.poseData
    # medial1 = poseData.medialLongPaths[nodeID1][tail1]
    # medial2 = poseData.medialLongPaths[nodeID2][tail2]

    medialSpline1 = SplineFit(medial1, smooth=0.1)
    medialSpline2 = SplineFit(medial2, smooth=0.1)

    points1 = icp_geometry.addGPACVectorCovariance(
        medialSpline1.getUniformSamples(), high_var=0.05, low_var=0.001
    )
    points2 = icp_geometry.addGPACVectorCovariance(
        medialSpline2.getUniformSamples(), high_var=0.05, low_var=0.001
    )

    # transform pose 2 by initial offset guess
    # transform the new pose
    points2_offset = []
    for p in points2:
        result = icp_geometry.dispPoint(p, offset)
        points2_offset.append(result)

    poly1 = []
    for p in points1:
        poly1.append([p[0], p[1]])

    # find the matching pairs
    match_pairs = []

    # transformed points without associated covariance
    poly2 = []
    for p in points2_offset:
        poly2.append([p[0], p[1]])

    # get the circles and radii
    radius2, center2 = icp_geometry.computeEnclosingCircle(points2_offset)
    radius1, center1 = icp_geometry.computeEnclosingCircle(points1)

    for i in range(len(points2_offset)):
        p_2 = poly2[i]

        if icp_geometry.isInCircle(p_2, radius1, center1):
            # for every transformed point of A, find it's closest neighbor in B
            p_1, minDist = icp_geometry.findClosestPointInB(points1, p_2, [0.0, 0.0, 0.0])

            if minDist <= minMatchDist:
                # add to the list of match pairs less than 1.0 distance apart
                # keep A points and covariances untransformed
                C2 = points2_offset[i][2]
                C1 = p_1[2]

                # we store the untransformed point, but the transformed covariance of the A point
                match_pairs.append([points2_offset[i], p_1, C2, C1])

    for i in range(len(points1)):
        p_1 = poly1[i]

        if icp_geometry.isInCircle(p_1, radius2, center2):
            # for every point of B, find it's closest neighbor in transformed A
            p_2, i_2, minDist = icp_geometry.findClosestPointInA(points2_offset, p_1)

            if minDist <= minMatchDist:
                # add to the list of match pairs less than 1.0 distance apart
                # keep A points and covariances untransformed
                C2 = points2_offset[i_2][2]

                C1 = points1[i][2]

                # we store the untransformed point, but the transformed covariance of the A point
                match_pairs.append([points2_offset[i_2], points1[i], C2, C1])

    # match error of every pair in one call (was computeMatchErrorP per pair)
    vals = gen_icp.matchErrors([0.0, 0.0, 0.0], match_pairs)
    sum1 = sum(vals, 0.0)

    matchCount = len(vals)

    return sum1, matchCount


@logFunction
def checkSupport(estPose1, medial2, nodeID1, nodeID2, offset, supportLine):

    # poseData = mapHyp.poseData

    # medial2 = poseData.medialAxes[nodeID2]
    # estPose1 = mapHyp.nodePoses[nodeID1]

    minMatchDist2 = 2.0

    # set the initial guess
    poseOrigin = Pose(estPose1)

    localSupport = []
    for pnt in supportLine:
        localSupport.append(poseOrigin.convertGlobalToLocal(pnt))

    supportSpline = SplineFit(localSupport, smooth=0.1)
    supportPoints = icp_geometry.addGPACVectorCovariance(
        supportSpline.getUniformSamples(), high_var=0.05, low_var=0.001
    )

    medialSpline2 = SplineFit(medial2, smooth=0.1)
    points2 = icp_geometry.addGPACVectorCovariance(
        medialSpline2.getUniformSamples(), high_var=0.05, low_var=0.001
    )

    # transform pose 2 by initial offset guess
    # transform the new pose
    points2_offset = []
    for p in points2:
        result = icp_geometry.dispPoint(p, offset)
        points2_offset.append(result)

    # transformed points without associated covariance
    poly2 = []
    for p in points2_offset:
        poly2.append([p[0], p[1]])

    # get the circles and radii
    radius2, center2 = icp_geometry.computeEnclosingCircle(points2_offset)

    support_pairs = []
    for i in range(len(poly2)):
        p_2 = poly2[i]

        # for every transformed point of A, find it's closest neighbor in B
        p_1, minDist = icp_geometry.findClosestPointInB(supportPoints, p_2, [0.0, 0.0, 0.0])

        if icp_geometry.isInCircle(p_1, radius2, center2):
            if minDist <= minMatchDist2:
                C2 = points2[i][2]
                C1 = p_1[2]

                # we store the untransformed point, but the transformed covariance of the A point
                support_pairs.append([points2[i], p_1, C2, C1])

    # match error of every pair in one call (was computeMatchErrorP per pair)
    vals = gen_icp.matchErrors(offset, support_pairs)
    sum1 = sum(vals, 0.0)

    return sum1


@logFunction
def makeMultiJunctionMedialOverlapConstraint(
    poseData,
    nodeID1,
    nodeID2,
    estPose1,
    estPose2,
    isMove=True,
    isForward=True,
    inPlace=False,
    uRange=1.5,
):

    # poseData = mapHyp.poseData

    def computeOffset(point1, point2, ang1, ang2):
        # corner points and orientations
        corner1Pose = [point1[0], point1[1], ang1]
        corner2Pose = [point2[0], point2[1], ang2]

        # convert the desired intersection point on curve 1 into global coordinates
        poseProfile1 = Pose([0.0, 0.0, 0.0])

        # now convert this point into a pose, and perform the inverse transform using corner2Pose
        desGlobalPose2 = Pose(corner1Pose)

        # perform inverse offset from the destination pose
        negCurve2Pose = desGlobalPose2.doInverse(corner2Pose)

        # relative pose between pose 1 and pose 2 to make corners coincide and same angle
        resPose2 = desGlobalPose2.convertLocalOffsetToGlobal(negCurve2Pose)
        localOffset = poseProfile1.convertGlobalPoseToLocal(resPose2)

        return [localOffset[0], localOffset[1], localOffset[2]]

    poseData.aHulls[nodeID1]
    poseData.aHulls[nodeID2]

    # estPose1 = mapHyp.nodePoses[nodeID1]
    # estPose2 = mapHyp.nodePoses[nodeID2]

    originProfile = Pose(estPose1)
    diffOffset = originProfile.convertGlobalPoseToLocal(estPose2)

    diffAngle(estPose2[2], estPose1[2])

    results = []

    for k in range(len(poseData.medialLongPaths[nodeID1])):
        medial1 = poseData.medialLongPaths[nodeID1][k]
        for l in range(len(poseData.medialLongPaths[nodeID2])):
            medial2 = poseData.medialLongPaths[nodeID2][l]

            if isMove:
                medialSpline1 = SplineFit(medial1, smooth=0.1)
                medialSpline2 = SplineFit(medial2, smooth=0.1)

                pose1 = medialSpline1.getUVecSet([0.5, 0.5 + 0.02])[0]
                pose2 = medialSpline2.getUVecSet([0.5, 0.5 + 0.02])[0]

                point1 = [pose1[0], pose1[1]]
                point2 = [pose2[0], pose2[1]]
                ang1 = pose1[2]
                ang2 = pose2[2]

                offset = computeOffset(point1, point2, ang1, ang2)

                points1 = medialSpline1.getUniformSamples()
                points2 = medialSpline2.getUniformSamples()

                # transform the past poses
                points2_offset = []
                medialProfile = Pose(offset)
                for p in points2:
                    result = medialProfile.convertLocalOffsetToGlobal(p)
                    points2_offset.append(result)

                # transform the past poses
                medial2_offset = []
                for p in medial2:
                    result = medialProfile.convertLocalToGlobal(p)
                    medial2_offset.append(result)

                # if isMove is True, then we align medial2 with medial1
                points2R_offset = deepcopy(points2_offset)
                points2R_offset.reverse()

                overlapMatch = []
                angleSum1 = 0.0
                angleSum2 = 0.0
                for i in range(0, len(points1)):
                    p_1 = points1[i]
                    p_2, j, minDist = icp_geometry.findClosestPointInA(points2_offset, p_1)
                    if minDist < 0.5:
                        p_2R, j, minDist = icp_geometry.findClosestPointInA(points2R_offset, p_2)

                        ang1 = abs(diffAngle(p_1[2], p_2[2]))
                        ang2 = abs(diffAngle(p_1[2], p_2R[2]))

                        angleSum1 += ang1
                        angleSum2 += ang2

                # select global path orientation based on which has the smallest
                # angle between tangent vectors
                logger.debug(
                    "%s %s %s %s %s", i, "angleSum1 =", angleSum1, "angleSum2 =", angleSum2
                )
                if angleSum1 > angleSum2:
                    medial2Reverse = deepcopy(medial2)
                    medial2Reverse.reverse()
                    orientedMedial2 = deepcopy(medial2Reverse)
                else:
                    orientedMedial2 = deepcopy(medial2)

                # orientedMedial2 = orientPath(medial2, medial1)
                medialSpline1 = SplineFit(medial1, smooth=0.1)
                medialSpline2 = SplineFit(orientedMedial2, smooth=0.1)

                originU1 = medialSpline1.findU([0.0, 0.0])
                originU2 = medialSpline2.findU([0.0, 0.0])

                if isForward:
                    moveDist = 0.3

                    if len(poseData.frontProbeError[nodeID2]) > 0:
                        frontSum = 0.0
                        frontProbeError = poseData.frontProbeError[nodeID2]
                        for n in frontProbeError:
                            frontSum += n
                        foreAvg = frontSum / len(frontProbeError)

                        if foreAvg >= 1.4:
                            u2 = medialSpline2.getUOfDist(originU2, 0.0, distIter=0.001)
                        else:
                            u2 = medialSpline2.getUOfDist(originU2, moveDist, distIter=0.001)
                    else:
                        u2 = medialSpline2.getUOfDist(originU2, moveDist, distIter=0.001)

                else:
                    moveDist = -0.3
                    u2 = medialSpline2.getUOfDist(originU2, moveDist, distIter=0.001)

                logger.debug("%s %s %s %s", "computed u2 =", u2, "from originU2 =", originU2)

                u1 = originU1
                angGuess = 0.0

                result, hist = gen_icp.overlapICP(
                    estPose1,
                    [u1, u2, angGuess],
                    medial1,
                    orientedMedial2,
                    [0.0, 0.0],
                    [0.0, 0.0],
                    inPlace=inPlace,
                    plotIter=False,
                    n1=(nodeID1, k),
                    n2=(nodeID2, l),
                    uRange=uRange,
                )

                transform = matrix([[result[0]], [result[1]], [result[2]]])

                logger.debug(
                    "%s %s %s %s", "making overlap constraint:", result[0], result[1], result[2]
                )

                angDiff = abs(diffAngle(diffOffset[2], transform[2, 0]))
                # totalGuesses.append((angDiff, result[2], result[3], result[4]))

                points1 = medialSpline1.getUniformSamples()
                points2 = medialSpline2.getUniformSamples()
                p_1 = medialSpline1.getU(0.5)

                offset = [transform[0, 0], transform[1, 0], transform[2, 0]]
                fitProfile = Pose(offset)

                points2_offset = []
                for p in points2:
                    result = fitProfile.convertLocalOffsetToGlobal(p)
                    points2_offset.append(result)

                overlapMatch = []
                matchCount = 0
                overlapSum = 0.0
                angleSum = 0.0
                for m in range(0, len(points2_offset)):
                    p_2 = points2_offset[m]
                    p_1, n, minDist = icp_geometry.findClosestPointInA(points1, p_2)

                    if minDist < 0.1:
                        overlapMatch.append((m, n, minDist))
                        matchCount += 1

                        overlapSum += minDist

                        ang1 = p_1[2]
                        ang2 = p_2[2]

                        angleSum += abs(diffAngle(ang1, ang2))

                if matchCount > 0:
                    angleSum /= matchCount
                    overlapSum /= matchCount

                # medialError, matchCount = computeMedialError(nodeID1, nodeID2,
                # offset, minMatchDist = 0.5, tail1=k, tail2=l)

                # poseData = mapHyp.poseData
                medial1 = poseData.medialLongPaths[nodeID1][k]
                medial2 = poseData.medialLongPaths[nodeID2][l]
                medialError, matchCount = computeMedialError(
                    nodeID1, nodeID2, offset, medial1, medial2, minMatchDist=0.5
                )

                # None result used to be covariance matrix
                results.append(
                    (
                        hist[0],
                        angleSum,
                        medialError,
                        matchCount,
                        angDiff,
                        k,
                        l,
                        transform,
                        hist,
                        matchCount,
                        overlapSum,
                        angleSum,
                    )
                )

            else:
                medialSpline1 = SplineFit(medial1, smooth=0.1)
                medialSpline2 = SplineFit(medial2, smooth=0.1)

                pose1 = medialSpline1.getUVecSet([0.5, 0.5 + 0.02])[0]
                pose2 = medialSpline2.getUVecSet([0.5, 0.5 + 0.02])[0]

                point1 = [pose1[0], pose1[1]]
                point2 = [pose2[0], pose2[1]]
                ang1 = pose1[2]
                ang2 = pose2[2]

                offset = computeOffset(point1, point2, ang1, ang2)

                points1 = medialSpline1.getUniformSamples()
                points2 = medialSpline2.getUniformSamples()

                # transform the past poses
                points2_offset = []
                medialProfile = Pose(offset)
                for p in points2:
                    result = medialProfile.convertLocalOffsetToGlobal(p)
                    points2_offset.append(result)

                # transform the past poses
                medial2_offset = []
                for p in medial2:
                    result = medialProfile.convertLocalToGlobal(p)
                    medial2_offset.append(result)

                # if isMove is True, then we align medial2 with medial1
                points2R_offset = deepcopy(points2_offset)
                points2R_offset.reverse()

                overlapMatch = []
                angleSum1 = 0.0
                angleSum2 = 0.0
                for i in range(0, len(points1)):
                    p_1 = points1[i]
                    p_2, j, minDist = icp_geometry.findClosestPointInA(points2_offset, p_1)
                    if minDist < 0.5:
                        p_2R, j, minDist = icp_geometry.findClosestPointInA(points2R_offset, p_2)

                        ang1 = abs(diffAngle(p_1[2], p_2[2]))
                        ang2 = abs(diffAngle(p_1[2], p_2R[2]))

                        angleSum1 += ang1
                        angleSum2 += ang2

                # select global path orientation based on which has the smallest
                # angle between tangent vectors
                logger.debug(
                    "%s %s %s %s %s", i, "angleSum1 =", angleSum1, "angleSum2 =", angleSum2
                )
                if angleSum1 > angleSum2:
                    medial2Reverse = deepcopy(medial2)
                    medial2Reverse.reverse()
                    orientedMedial2 = deepcopy(medial2Reverse)
                else:
                    orientedMedial2 = deepcopy(medial2)

                # medialSpline1 = SplineFit(medial1, smooth=0.1)
                medialSpline2 = SplineFit(orientedMedial2, smooth=0.1)

                originU1 = medialSpline1.findU([0.0, 0.0])
                originU2 = medialSpline2.findU([0.0, 0.0])

                if inPlace:
                    originU1 = 0.6
                    originU2 = 0.4
                    u2 = originU2
                    logger.debug("%s %s %s %s", "computed u2 =", u2, "from originU2 =", originU2)

                else:
                    poseOrigin = Pose(estPose1)
                    offset = poseOrigin.convertGlobalPoseToLocal(estPose2)

                    points2 = medialSpline2.getUniformSamples()
                    p_1 = medialSpline1.getU(0.5)

                    points2_offset = []
                    for p in points2:
                        result = icp_geometry.dispOffset(p, offset)
                        points2_offset.append(result)

                    p_2, i_2, minDist = icp_geometry.findClosestPointInA(points2_offset, p_1)

                    u2 = medialSpline2.findU(points2[i_2])

                u1 = originU1
                angGuess = 0.0

                # create the ground constraints

                result, hist = gen_icp.overlapICP(
                    estPose1,
                    [u1, u2, angGuess],
                    medial1,
                    orientedMedial2,
                    [0.0, 0.0],
                    [0.0, 0.0],
                    inPlace=inPlace,
                    plotIter=False,
                    n1=(nodeID1, k),
                    n2=(nodeID2, l),
                    uRange=uRange,
                )

                transform = matrix([[result[0]], [result[1]], [result[2]]])

                logger.debug(
                    "%s %s %s %s", "making overlap constraint:", result[0], result[1], result[2]
                )

                angDiff = abs(diffAngle(diffOffset[2], transform[2, 0]))

                points1 = medialSpline1.getUniformSamples()
                points2 = medialSpline2.getUniformSamples()
                p_1 = medialSpline1.getU(0.5)

                offset = [transform[0, 0], transform[1, 0], transform[2, 0]]
                fitProfile = Pose(offset)

                points2_offset = []
                for p in points2:
                    result = fitProfile.convertLocalOffsetToGlobal(p)
                    points2_offset.append(result)

                overlapMatch = []
                matchCount = 0
                overlapSum = 0.0
                angleSum = 0.0
                for m in range(0, len(points2_offset)):
                    p_2 = points2_offset[m]
                    p_1, n, minDist = icp_geometry.findClosestPointInA(points1, p_2)

                    if minDist < 0.1:
                        overlapMatch.append((m, n, minDist))
                        matchCount += 1

                        overlapSum += minDist

                        ang1 = p_1[2]
                        ang2 = p_2[2]

                        angleSum += abs(diffAngle(ang1, ang2))

                if matchCount > 0:
                    angleSum /= matchCount
                    overlapSum /= matchCount

                # poseData = mapHyp.poseData
                medial1 = poseData.medialLongPaths[nodeID1][k]
                medial2 = poseData.medialLongPaths[nodeID2][l]
                medialError, matchCount = computeMedialError(
                    nodeID1, nodeID2, offset, medial1, medial2, minMatchDist=0.5
                )

                # None result used to be covariance matrix
                results.append(
                    (
                        hist[0],
                        angleSum,
                        medialError,
                        matchCount,
                        angDiff,
                        k,
                        l,
                        transform,
                        hist,
                        matchCount,
                        overlapSum,
                        angleSum,
                    )
                )

    results.sort(reverse=True)

    logger.debug("%s %s %s %s", "Multi-Junction Overlap of", nodeID1, "and", nodeID2)
    selectedIndex = 0
    for k in range(len(results)):
        logger.debug("%s", results[k])

    for k in range(len(results)):
        if results[k][8][1] < 10 and results[k][8][2] == 0:
            selectedIndex = k
            break

    transform = results[selectedIndex][7]
    hist = results[selectedIndex][8]

    return transform, hist


@logFunction
def makeMedialOverlapConstraint(
    poseData,
    nodeID1,
    nodeID2,
    estPose1,
    estPose2,
    isMove=True,
    isForward=True,
    inPlace=False,
    uRange=0.1,
    distEst=0.5,
):
    # def makeMedialOverlapConstraint(mapHyp, nodeID1, nodeID2, isMove = True, isForward =
    # True, inPlace = False, uRange = 0.1 ):

    # poseData = mapHyp.poseData

    # print "recomputing hulls and medial axis"
    # compute the medial axis for each pose

    poseData.correctedPostures[nodeID1]
    poseData.correctedPostures[nodeID2]

    medial1 = poseData.medialAxes[nodeID1]
    medial2 = poseData.medialAxes[nodeID2]

    # estPose1 = mapHyp.nodePoses[nodeID1]
    # estPose2 = mapHyp.nodePoses[nodeID2]

    medialSpline1 = SplineFit(medial1, smooth=0.1)
    medialSpline2 = SplineFit(medial2, smooth=0.1)

    originU1 = medialSpline1.findU([0.0, 0.0])
    originU2 = medialSpline2.findU([0.0, 0.0])

    # distEst = 0.5

    if inPlace:
        # FULL LENGTH MEDIAL AXIS
        originU1 = 0.5
        originU2 = 0.5

        u2 = originU2
        logger.debug("%s %s %s %s", "computed u2 =", u2, "from originU2 =", originU2)

    elif isMove:
        if isForward:
            if len(poseData.frontProbeError[nodeID2]) > 0:
                frontSum = 0.0
                frontProbeError = poseData.frontProbeError[nodeID2]
                for n in frontProbeError:
                    frontSum += n
                foreAvg = frontSum / len(frontProbeError)

                if foreAvg >= 1.4:
                    u2 = medialSpline2.getUOfDist(originU2, 0.0, distIter=0.001)
                else:
                    u2 = medialSpline2.getUOfDist(originU2, distEst, distIter=0.001)
            else:
                u2 = medialSpline2.getUOfDist(originU2, distEst, distIter=0.001)

        else:
            # u2 = medialSpline2.getUOfDist(originU2, -0.3, distIter = 0.001)

            if len(poseData.backProbeError[nodeID2]) > 0:
                backSum = 0.0
                backProbeError = poseData.backProbeError[nodeID2]
                for n in backProbeError:
                    backSum += n
                backAvg = backSum / len(backProbeError)

                if backAvg >= 1.4:
                    u2 = medialSpline2.getUOfDist(originU2, 0.0, distIter=0.001)
                else:
                    u2 = medialSpline2.getUOfDist(originU2, -distEst, distIter=0.001)
            else:
                u2 = medialSpline2.getUOfDist(originU2, -distEst, distIter=0.001)

            # u2 = 0.4
        logger.debug("%s %s %s %s", "computed u2 =", u2, "from originU2 =", originU2)

    else:
        poseOrigin = Pose(estPose1)
        offset = poseOrigin.convertGlobalPoseToLocal(estPose2)

        points2 = medialSpline2.getUniformSamples()
        p_1 = medialSpline1.getU(0.5)

        points2_offset = []
        for p in points2:
            result = icp_geometry.dispOffset(p, offset)
            points2_offset.append(result)

        p_2, i_2, minDist = icp_geometry.findClosestPointInA(points2_offset, p_1)

        u2 = medialSpline2.findU(points2[i_2])

        if u2 > 0.9 or u2 < 0.1:
            raise

    u1 = originU1
    angGuess = 0.0

    # result, hist = gen_icp.overlapICP_GPU2(estPose1, [u1, u2, angGuess], medial1, medial2,
    # [0.0,0.0], [0.0,0.0], inPlace = inPlace, plotIter = False, n1 = nodeID1, n2 = nodeID2,
    # uRange = uRange)
    result, hist = gen_icp.overlapICP_GPU2(
        estPose1,
        [u1, u2, angGuess],
        medial1,
        medial2,
        [0.0, 0.0],
        [0.0, 0.0],
        inPlace=inPlace,
        plotIter=True,
        n1=nodeID1,
        n2=nodeID2,
        uRange=uRange,
    )

    transform = matrix([[result[0]], [result[1]], [result[2]]])

    logger.debug("%s %s %s %s", "making overlap constraint:", result[0], result[1], result[2])

    return transform, hist
