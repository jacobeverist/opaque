"""Navigation paths and hypothesis evaluation (moved from MapState; each function takes the MapState as ``mapState``)."""

import logging
from math import sqrt

logger = logging.getLogger(__name__)


def computeNavigationPath(mapState, startPose, endPose):
    # get the trimmed paths

    # select shortest one

    # get origin and target path

    # get splice of origin and target path
    # splice minJ1 and minJ2

    allSplices = mapState.getAllSplices2()

    splicedPaths = []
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

    if spliceIndex[0] < spliceIndex[1]:
        return splicedPaths[minSplicePathID]
    else:
        # a reversed copy: the path is the cached splice in mapState.allSplices2
        return splicedPaths[minSplicePathID][::-1]
