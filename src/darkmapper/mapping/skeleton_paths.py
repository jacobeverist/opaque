"""Paths on skeletons: global control poses, splicing skeletons, and the path through a skeleton between two points (moved from skeletons)."""

import functools
import logging
from copy import copy
from math import floor, sqrt
from typing import Any

from darkmapper.errors import DegenerateInputError
from darkmapper.geometry import graph

from .constants import SPLICE_DIST, VAR_WIDTH
from .departures import getClosestPairs
from .legacy_pose import Pose
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)


def computeGlobalControlPoses(controlPoses, parentPathIDs):

    pathIDs = list(parentPathIDs.keys())

    isComputed = {}

    finalPoses = {}

    for pathID in pathIDs:
        isComputed[pathID] = False

        if pathID == 0:
            finalPoses[pathID] = controlPoses[pathID]
            isComputed[pathID] = True

    while False in list(isComputed.values()):
        for pathID in pathIDs:
            if pathID != 0:
                parentPathID = parentPathIDs[pathID]

                if isComputed[parentPathID]:
                    localFrame = Pose(finalPoses[parentPathID])
                    localPose = controlPoses[pathID]

                    finalPoses[pathID] = localFrame.convertLocalOffsetToGlobal(localPose)
                    isComputed[pathID] = True

    return finalPoses


def spliceSkeletons(localSkeletons, controlPoses, junctionPoses, parentPathIDs):

    globalSkeletons = {}
    junctionNodes = {}

    pathIDs = list(localSkeletons.keys())

    for pathID in pathIDs:
        skel = localSkeletons[pathID]
        controlPose = controlPoses[pathID]
        juncPose = junctionPoses[pathID]
        parentPathID = parentPathIDs[pathID]

        origControlOrigin = Pose(controlPose)

        if parentPathID is not None:
            globalJuncPose: Any = origControlOrigin.convertLocalOffsetToGlobal(juncPose)
        else:
            globalJuncPose = None

        globalSkeletonGraph = graph.graph()

        minChildNode = None
        minChildDist = 1e100

        for edge in skel.edges():
            nodePoint1 = edge[0]
            nodePoint2 = edge[1]

            globalNodePoint1 = tuple(origControlOrigin.convertLocalToGlobal(nodePoint1))
            globalNodePoint2 = tuple(origControlOrigin.convertLocalToGlobal(nodePoint2))

            dist = sqrt(
                (globalNodePoint1[0] - globalNodePoint2[0]) ** 2
                + (globalNodePoint1[1] - globalNodePoint2[1]) ** 2
            )

            if parentPathID is not None:
                dist1 = sqrt(
                    (globalNodePoint1[0] - globalJuncPose[0]) ** 2
                    + (globalNodePoint1[1] - globalJuncPose[1]) ** 2
                )
                dist2 = sqrt(
                    (globalNodePoint2[0] - globalJuncPose[0]) ** 2
                    + (globalNodePoint2[1] - globalJuncPose[1]) ** 2
                )

                if dist1 < minChildDist:
                    minChildDist = dist1
                    minChildNode = globalNodePoint1

                if dist2 < minChildDist:
                    minChildDist = dist2
                    minChildNode = globalNodePoint2

            globalSkeletonGraph.add_node(
                globalNodePoint1,
                attrs=[
                    ("pathID", pathID),
                ],
            )
            globalSkeletonGraph.add_node(
                globalNodePoint2,
                attrs=[
                    ("pathID", pathID),
                ],
            )
            globalSkeletonGraph.add_edge(globalNodePoint1, globalNodePoint2, wt=dist)

        if parentPathID is not None:
            # add junction node and edge
            juncNode = (globalJuncPose[0], globalJuncPose[1])

            junctionNodes[pathID] = juncNode

            logger.debug("%s %s %s %s", "add child junc edge", juncNode, minChildNode, minChildDist)
            globalSkeletonGraph.add_node(
                juncNode,
                attrs=[
                    ("pathID", pathID),
                ],
            )
            globalSkeletonGraph.add_edge(juncNode, minChildNode, wt=minChildDist)

        else:
            junctionNodes[pathID] = None

        globalSkeletons[pathID] = globalSkeletonGraph

    spliceSkeleton = graph.graph()
    for k, skel in globalSkeletons.items():
        edges = skel.edges()

        for edge in edges:
            globalNodePoint1 = edge[0]
            globalNodePoint2 = edge[1]

            weight = skel.get_edge_weight(globalNodePoint1, globalNodePoint2)

            edgeAttr1 = skel.get_node_attributes(globalNodePoint1)
            edgeAttr2 = skel.get_node_attributes(globalNodePoint2)

            # dist = sqrt((globalNodePoint1[0]-globalNodePoint2[0])**2 +
            # (globalNodePoint1[1]-globalNodePoint2[1])**2)
            spliceSkeleton.add_node(globalNodePoint1, attrs=edgeAttr1)
            spliceSkeleton.add_node(globalNodePoint2, attrs=edgeAttr2)
            spliceSkeleton.add_edge(globalNodePoint1, globalNodePoint2, wt=weight)

    # connect the children to their parents via the junction node
    for pathID in pathIDs:
        juncNode = junctionNodes[pathID]
        parentPathID = parentPathIDs[pathID]

        if parentPathID is not None and juncNode is not None:
            parentSkel = globalSkeletons[parentPathID]

            minParentNode = None
            minParentDist = 1e100

            for edge in parentSkel.edges():
                globalNodePoint1 = edge[0]
                globalNodePoint2 = edge[1]

                dist1 = sqrt(
                    (globalNodePoint1[0] - juncNode[0]) ** 2
                    + (globalNodePoint1[1] - juncNode[1]) ** 2
                )
                dist2 = sqrt(
                    (globalNodePoint2[0] - juncNode[0]) ** 2
                    + (globalNodePoint2[1] - juncNode[1]) ** 2
                )

                if dist1 < minParentDist:
                    minParentDist = dist1
                    minParentNode = globalNodePoint1

                if dist2 < minParentDist:
                    minParentDist = dist2
                    minParentNode = globalNodePoint2

            logger.debug(
                "%s %s %s %s", "add parent junc edge", juncNode, minParentNode, minParentDist
            )
            spliceSkeleton.add_edge(juncNode, minParentNode, wt=minParentDist)

    skelIDs = list(globalSkeletons.keys())

    for j in range(len(skelIDs)):
        for k in range(j, len(skelIDs)):
            jID = skelIDs[j]
            kID = skelIDs[k]

            nodes1 = globalSkeletons[jID].nodes()
            nodes2 = globalSkeletons[kID].nodes()

            distances1, indices1 = getClosestPairs(nodes1, nodes2)
            distances2, indices2 = getClosestPairs(nodes2, nodes1)

            for m in range(len(distances1)):
                dist1 = distances1[m]

                node1 = nodes1[m]
                node2 = nodes2[indices1[m]]

                if dist1 <= SPLICE_DIST:
                    spliceSkeleton.add_edge(node1, node2, wt=dist1)

            for m in range(len(distances2)):
                dist2 = distances2[m]

                node2 = nodes2[m]
                node1 = nodes1[indices2[m]]

                if dist2 <= SPLICE_DIST:
                    spliceSkeleton.add_edge(node2, node1, wt=dist2)

    return spliceSkeleton


def ensureEnoughPoints(newPath2, max_spacing=0.08, minPoints=5) -> list[list[float]]:

    # a repeated point is a zero-length step: no direction to subdivide along
    newPath2 = [p for i, p in enumerate(newPath2) if i == 0 or p[:2] != newPath2[i - 1][:2]]
    if len(newPath2) < 2:
        logger.debug("%s %s %s", len(newPath2), "not enough points to expand with", newPath2)
        raise DegenerateInputError("ensureEnoughPoints: len(newPath2) < 2")

    max_spacing = 0.08
    newPath3 = []

    # make sure path is greater than 5 points
    while len(newPath3) <= minPoints:
        max_spacing /= 2
        logger.debug("%s %s", "max_spacing =", max_spacing)

        newPath3 = [copy(newPath2[0])]

        for i in range(len(newPath2) - 1):
            p0 = newPath2[i]
            p1 = newPath2[(i + 1)]
            dist = sqrt((p0[0] - p1[0]) ** 2 + (p0[1] - p1[1]) ** 2)

            vec = [p1[0] - p0[0], p1[1] - p0[1]]
            vec[0] /= dist
            vec[1] /= dist

            if dist > max_spacing:
                # cut into pieces max_spacing length or less
                numCount = int(floor(dist / max_spacing))

                for j in range(1, numCount + 1):
                    if j * max_spacing >= dist - 1e-9:
                        break  # p1 itself, appended below
                    newP = [j * max_spacing * vec[0] + p0[0], j * max_spacing * vec[1] + p0[1]]
                    newPath3.append(newP)

            newPath3.append(copy(p1))

    return newPath3


def getSkeletonPath(skeleton, term1, term2):

    minStartDist = 1e100
    minStartNode = None
    minEndDist = 1e100
    minEndNode = None

    for edge in skeleton.edges():
        globalNodePoint1 = edge[0]
        globalNodePoint2 = edge[1]

        dist1 = sqrt((globalNodePoint1[0] - term1[0]) ** 2 + (globalNodePoint1[1] - term1[1]) ** 2)
        dist2 = sqrt((globalNodePoint2[0] - term1[0]) ** 2 + (globalNodePoint2[1] - term1[1]) ** 2)

        if dist1 < minStartDist:
            minStartDist = dist1
            minStartNode = globalNodePoint1

        if dist2 < minStartDist:
            minStartDist = dist2
            minStartNode = globalNodePoint2

        dist1 = sqrt((globalNodePoint1[0] - term2[0]) ** 2 + (globalNodePoint1[1] - term2[1]) ** 2)
        dist2 = sqrt((globalNodePoint2[0] - term2[0]) ** 2 + (globalNodePoint2[1] - term2[1]) ** 2)

        if dist1 < minEndDist:
            minEndDist = dist1
            minEndNode = globalNodePoint1

        if dist2 < minEndDist:
            minEndDist = dist2
            minEndNode = globalNodePoint2

    startNode = minStartNode
    endNode = minEndNode

    logger.debug("%s %s %s %s", "nodes path from", startNode, "to", endNode)
    shortestSpliceTree, shortestSpliceDist = skeleton.shortest_path(endNode)
    currNode = shortestSpliceTree[startNode]

    splicedSkel = [startNode]
    while currNode != endNode:
        splicedSkel.append(currNode)
        nextNode = shortestSpliceTree[currNode]
        currNode = nextNode

    splicedSkel.append(currNode)

    splicedSkel = ensureEnoughPoints(splicedSkel, max_spacing=0.08, minPoints=5)
    spliceSpline1 = SplineFit(splicedSkel, smooth=0.1)
    splicePoints1 = spliceSpline1.getUniformSamples()

    return splicePoints1


def computePathAngleVariance(pathSamples):
    return _angleVariance(tuple(p[2] for p in pathSamples))


@functools.lru_cache(maxsize=256)
def _angleVariance(angles):
    pathVar = []

    # compute the local variance of the angle
    for i in range(len(angles)):
        lowK = i - VAR_WIDTH // 2
        if lowK < 0:
            lowK = 0

        highK = i + VAR_WIDTH // 2
        if highK >= len(angles):
            highK = len(angles) - 1

        localSamp = []
        for k in range(lowK, highK + 1):
            localSamp.append(angles[k])

        sum = 0.0
        for val in localSamp:
            sum += val

        meanSamp = sum / float(len(localSamp))

        sum = 0
        for k in range(len(localSamp)):
            sum += (localSamp[k] - meanSamp) * (localSamp[k] - meanSamp)

        varSamp = sum / float(len(localSamp))

        pathVar.append((meanSamp, varSamp))

    return pathVar
