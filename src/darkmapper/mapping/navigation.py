"""Navigation paths and hypothesis evaluation (moved from MapState; each function takes the MapState as ``mapState``)."""

import logging
from math import sqrt
from operator import itemgetter

# from MapProcess import selectLocalCommonOrigin, selectCommonOrigin
from darkmapper.mapping.functions import logFunction
from darkmapper.mapping.landmarks import nodeToGlobalLandmarks
from darkmapper.mapping.skeleton_paths import computeGlobalControlPoses

logger = logging.getLogger(__name__)


@logFunction
def computeNavigationPath(mapState, startPose, endPose):
    # get the trimmed paths

    # select shortest one

    # get origin and target path

    # get splice of origin and target path
    # splice minJ1 and minJ2
    # orderPathIDs = mapState.getPathPath(minI1, minI2)

    # splicedPaths = mapState.splicePathIDs(orderPathIDs)

    # allSplices, terminals, junctions = mapState.getAllSplices()
    allSplices = mapState.getAllSplices2()

    # splicedPaths = allSplices

    splicedPaths = []
    # for k, result in allSplices.iteritems():
    for sPath in allSplices:
        path = sPath["skelPath"]
        splicedPaths.append(path)

    logger.debug("%s %s", len(splicedPaths), "spliced paths for path finding ")

    # again, find closest point of start and end pose

    minTotalDist = 3e100
    minSplicePathID = 0
    spliceIndex = (0, 1)
    for i in range(len(splicedPaths)):
        minDist1 = 1e100
        minDist2 = 1e100

        minJ1 = 0
        minJ2 = 0

        path = splicedPaths[i]

        for j in range(len(path)):
            p0 = path[j]
            dist1 = sqrt((startPose[0] - p0[0]) ** 2 + (startPose[1] - p0[1]) ** 2)

            if dist1 < minDist1:
                minDist1 = dist1
                minJ1 = j

            dist2 = sqrt((endPose[0] - p0[0]) ** 2 + (endPose[1] - p0[1]) ** 2)

            if dist2 < minDist2:
                minDist2 = dist2
                minJ2 = j

        totalDist = minDist1 + minDist2
        if totalDist < minTotalDist:
            minTotalDist = totalDist
            minSplicePathID = i
            spliceIndex = (minJ1, minJ2)

        logger.debug(
            "%s %s %s %s %s %s %s %s %s %s %s",
            i,
            path[0],
            path[-1],
            minJ1,
            minJ2,
            minDist1,
            minDist2,
            totalDist,
            minTotalDist,
            minSplicePathID,
            spliceIndex,
        )

    # return splicePath[startIndex:endIndex+1]
    if spliceIndex[0] < spliceIndex[1]:
        return splicedPaths[minSplicePathID]
        # pathSpline = SplineFit(splicedPaths[minSplicePathID])
        # newPath = pathSpline.getUniformSamples()
        # return newPath
    else:
        path = splicedPaths[minSplicePathID]
        path.reverse()
        return path


@logFunction
def computeEval(mapState):

    mapState.getParentHash()

    totalSum = 0.0

    if False in list(mapState.branchDiverges.values()):
        totalSum = 1e100

    # look for outlier landmarks to invalidate a map state
    # OUTLIER_THRESH = 1.5
    # OUTLIER_THRESH = 0.4

    logger.debug("%s %s", "controlPoses_L:", mapState.getControlPoses())

    controlPoses_G = computeGlobalControlPoses(mapState.getControlPoses(), mapState.getParentHash())

    logger.debug("%s %s", "controlPoses_G:", controlPoses_G)

    # collect the current landmarks
    landmarks_G = nodeToGlobalLandmarks(
        mapState.getControlPoses(),
        mapState.getPathIDs(),
        mapState.getParentHash(),
        mapState.nodeLandmarks,
        mapState.pathClasses,
    )

    logger.debug("%s %s", "check for outliers:", landmarks_G)

    logger.debug("%s %s", "computeEval:", mapState.hypothesisID)

    allNearestNeighbors = []
    bloomNearestNeighbors = []

    for j in range(len(landmarks_G)):
        p1 = landmarks_G[j][0]
        thresh1 = landmarks_G[j][1]
        landmarkType1 = landmarks_G[j][2]

        thisLandmarksBloomNeighbors = []
        thisLandmarksNeighbors = []

        for k in range(0, len(landmarks_G)):
            if j != k:
                p2 = landmarks_G[k][0]
                thresh2 = landmarks_G[k][1]
                landmarkType2 = landmarks_G[k][2]

                dist = sqrt((p2[0] - p1[0]) ** 2 + (p2[1] - p1[1]) ** 2)
                diffVal = sqrt(dist * dist / (thresh1 * thresh1 + thresh2 * thresh2))

                if (landmarkType1 == "archPoint" or landmarkType1 == "bloomPoint") and (
                    landmarkType2 == "archPoint" or landmarkType2 == "bloomPoint"
                ):
                    logger.debug("%s %s", landmarkType1, landmarkType2)
                    # bloom only nearest neighbors
                    thisLandmarksBloomNeighbors.append(
                        (
                            j,
                            k,
                            dist,
                            diffVal,
                            landmarks_G[j][1],
                            landmarks_G[k][1],
                            landmarks_G[j][0],
                            landmarks_G[k][0],
                        )
                    )

                # all nearest neighbors
                thisLandmarksNeighbors.append(
                    (
                        j,
                        k,
                        dist,
                        diffVal,
                        landmarks_G[j][1],
                        landmarks_G[k][1],
                        landmarks_G[j][0],
                        landmarks_G[k][0],
                    )
                )

        thisLandmarksBloomNeighbors = sorted(
            thisLandmarksBloomNeighbors, key=itemgetter(2), reverse=False
        )
        thisLandmarksNeighbors = sorted(thisLandmarksNeighbors, key=itemgetter(2), reverse=False)

        if len(thisLandmarksNeighbors) > 0:
            allNearestNeighbors.append(thisLandmarksNeighbors)

        if len(thisLandmarksBloomNeighbors) > 0:
            bloomNearestNeighbors.append(thisLandmarksBloomNeighbors)

    isReject = False
    logger.debug("%s %s", mapState.hypothesisID, "bloom neighbors:")
    for result in bloomNearestNeighbors:
        logger.debug("%s", result)

        if len(result) > 1:
            logger.debug("%s %s", result[0][2], result[1][2])
            if result[0][2] > 0.4 or result[1][2] > 0.4:
                isReject = True
        else:
            logger.debug("%s", result[0][2])
            if result[0][2] > 0.4:
                isReject = True

    if isReject:
        totalSum = 5e100

    logger.debug("%s %s", mapState.hypothesisID, "bloom/bend neighbors:")
    for result in allNearestNeighbors:
        logger.debug("%s", result)

        if len(result) > 1:
            logger.debug("%s %s", result[0][2], result[1][2])
            if result[0][2] > 1.0 or result[1][2] > 1.0:
                isReject = True
        else:
            logger.debug("%s", result[0][2])
            if result[0][2] > 1.0:
                isReject = True

    if isReject:
        totalSum = 6e100

    mapState.mapOverlapSum = totalSum
    # mapState.mapOverlapSum = 0.0

    return totalSum
