"""Path graph edits and path generation for a map hypothesis (moved from MapState; each function takes the MapState as ``mapState``)."""

import logging
from copy import copy, deepcopy
from itertools import count
from math import floor, sqrt

import pylab

from darkmapper import output as run_output

# from MapProcess import selectLocalCommonOrigin, selectCommonOrigin
from darkmapper.mapping.branch_points import getInitSkeletonBranchPoint
from darkmapper.mapping.constants import BEND_THRESH
from darkmapper.mapping.functions import logFunction
from darkmapper.mapping.legacy_pose import Pose
from darkmapper.mapping.skeleton_paths import (
    computeGlobalControlPoses,
    ensureEnoughPoints,
    getSkeletonPath,
    spliceSkeletons,
)
from darkmapper.mapping.skeletons import computeShootSkeleton
from darkmapper.mapping.spline_fit import SplineFit

logger = logging.getLogger(__name__)

# path term IDs: unique across map hypotheses (MapUser.pathTermVisited marks a term in every
# hypothesis by ID) and the same from run to run; generatePaths runs in the main process only
_TERM_IDS = count()


@logFunction
def generatePaths(mapState):

    updateLandmarks(mapState)

    # COMPUTE MEDIAL AXIS FROM UNION OF PATH-CLASSIFIED NODES
    mapState.paths = {}
    mapState.hulls = {}
    mapState.localLeaf2LeafPathJunctions = {}
    mapState.localPaths = {}
    mapState.localHulls = {}

    mapState.localLongPaths = {}
    mapState.globalLongPaths = {}
    mapState.localSegments = {}
    mapState.globalSegments = {}
    mapState.localTerms = {}
    mapState.globalTerms = {}

    pathIDs = mapState.getPathIDs()
    for pathID in pathIDs:
        logger.debug(
            "%s %s %s %s", "computing path for node set", pathID, ":", mapState.getNodes(pathID)
        )
        localResults = computeShootSkeleton(
            mapState.poseData,
            pathID,
            mapState.pathClasses[pathID]["localJunctionPose"],
            mapState.getNodes(pathID),
            mapState.pathClasses[pathID]["localNodePoses"],
            mapState.localLandmarks[pathID],
            mapState.pathClasses[pathID]["tipPoint_L"],
            mapState.hypothesisID,
            mapState.colors[pathID],
            mapState.topCount,
            plotIter=True,
        )

        mapState.localLeaf2LeafPathJunctions[pathID] = localResults[0]
        mapState.localPaths[pathID] = localResults[1]
        mapState.localHulls[pathID] = localResults[2]

        mapState.topCount += 1

    mapState.localSkeletons = {}
    controlPoses = {}
    junctionPoses = {}
    for pathID in pathIDs:
        mapState.localSkeletons[pathID] = mapState.localLeaf2LeafPathJunctions[pathID][
            "skeletonGraph"
        ]
        controlPoses[pathID] = mapState.pathClasses[pathID]["controlPose"]
        junctionPoses[pathID] = mapState.pathClasses[pathID]["globalJunctionPose"]
        mapState.localTerms[pathID] = mapState.localLeaf2LeafPathJunctions[pathID]["leafTerms"]
        mapState.localSegments[pathID] = mapState.localLeaf2LeafPathJunctions[pathID][
            "localSegments"
        ]
        mapState.localLongPaths[pathID] = mapState.localLeaf2LeafPathJunctions[pathID]["longPaths"]

    # leaf2LeafPathJunctions["leafTerms"] = smoothLeafTerms
    # leaf2LeafPathJunctions["localSegments"] = localPathSegs

    parentPathIDs = mapState.getParentHash()

    finalPoses = computeGlobalControlPoses(controlPoses, parentPathIDs)

    logger.debug("%s %s", "controlPoses:", controlPoses)
    logger.debug("%s %s", "finalPoses:", finalPoses)
    logger.debug("%s %s", "junctionPoses:", junctionPoses)

    # convert local to max likelihood global
    for pathID, localPath in mapState.localPaths.items():
        shootFrame = Pose(finalPoses[pathID])

        globalPath = []
        for p in localPath:
            globalP = shootFrame.convertLocalToGlobal(p)
            globalPath.append(globalP)

        mapState.paths[pathID] = globalPath

    # convert local to max likelihood global
    for pathID, localHull in mapState.localHulls.items():
        shootFrame = Pose(finalPoses[pathID])

        globalHull = []
        for p in localHull:
            globalP = shootFrame.convertLocalToGlobal(p)
            globalHull.append(globalP)

        mapState.hulls[pathID] = globalHull

    for pathID, segs in mapState.localSegments.items():
        mapState.globalSegments[pathID] = []
        shootFrame = Pose(finalPoses[pathID])
        for seg in segs:
            globalSeg = []
            for p in seg:
                globalP = shootFrame.convertLocalOffsetToGlobal(p)
                globalSeg.append(globalP)

            mapState.globalSegments[pathID].append(globalSeg)

    for pathID, longPaths in mapState.localLongPaths.items():
        mapState.globalLongPaths[pathID] = []
        shootFrame = Pose(finalPoses[pathID])
        for path in longPaths:
            globalPath = []
            for p in path:
                globalP = shootFrame.convertLocalOffsetToGlobal(p)
                globalPath.append(globalP)

            mapState.globalLongPaths[pathID].append(globalPath)

    for pathID, terms in mapState.localTerms.items():
        mapState.globalTerms[pathID] = []
        shootFrame = Pose(finalPoses[pathID])
        for term in terms:
            globalP = shootFrame.convertLocalToGlobal(term)
            mapState.globalTerms[pathID].append(globalP)

    # mapState.trimmedPaths = mapState.trimPaths(mapState.paths)

    mapState.spliceSkeleton = spliceSkeletons(
        mapState.localSkeletons, finalPoses, junctionPoses, parentPathIDs
    )

    # find root terminal
    rootPath = mapState.paths[0]
    dist1 = sqrt(
        (rootPath[0][0] - mapState.rootPoint[0]) ** 2
        + (rootPath[0][1] - mapState.rootPoint[1]) ** 2
    )
    dist2 = sqrt(
        (rootPath[len(rootPath) - 1][0] - mapState.rootPoint[0]) ** 2
        + (rootPath[len(rootPath) - 1][1] - mapState.rootPoint[1]) ** 2
    )

    if dist1 < dist2:
        mapState.rootPoint = rootPath[0]
    else:
        mapState.rootPoint = rootPath[len(rootPath) - 1]

    # don't care about return values, are stored as object member variable
    computeAllSplices2(mapState, plotIter=True)

    mapState.controlCurves = {}
    for pathID in pathIDs:
        if mapState.pathClasses[pathID]["parentID"] is not None:
            parentPathID = parentPathIDs[pathID]
            parentSkeleton = mapState.localSkeletons[parentPathID]
            parentTerm1 = mapState.pathClasses[pathID]["controlTerm1_P"]
            parentTerm2 = mapState.pathClasses[pathID]["controlTerm2_P"]

            parentFrame = Pose(finalPoses[parentPathID])
            parentTerm1_G = parentFrame.convertLocalToGlobal(parentTerm1)
            parentTerm2_G = parentFrame.convertLocalToGlobal(parentTerm2)

            logger.debug(
                "%s %s %s %s %s",
                "controlCurve:",
                pathID,
                parentPathID,
                parentTerm1_G,
                parentTerm2_G,
            )

            mapState.controlCurves[pathID] = getSkeletonPath(
                parentSkeleton, parentTerm1, parentTerm2
            )
        else:
            mapState.controlCurves[pathID] = mapState.localPaths[pathID]

    mapState.isChanged = False


def computeAllSplices2(mapState, plotIter=False):
    """
    1) get all terminals of each skeleton
    2) eliminate terminals that are "subsumed" by other shoots
    3) find splices between the remaining terminals


    FIXME: how to eliminate so many possibilities when junctions are not aligned?
    FIXME: what if two terminals are very close to one another, how to select only one? not both or zero

    """
    DIST_THRESH = 0.2

    # of all the terms, find the ones that are not subsumed by other shoots

    mapState.branchDivergeCount = {}

    mapState.subsumedTerms_L = {}
    allTerms_L = {}
    allTerms_G = {}
    currKeys = list(mapState.globalSegments.keys())

    controlPoses_G = mapState.getGlobalControlPoses()

    # for pathID, terms in mapState.localTerms.iteritems():
    # 	mapState.globalTerms[pathID] = []
    # 	shootFrame = Pose(finalPoses[pathID])
    # 	for term in terms:
    # 		globalP = shootFrame.convertLocalToGlobal(term)
    # 		mapState.globalTerms[pathID].append(globalP)

    for currK1 in range(len(currKeys)):
        pathID1 = currKeys[currK1]
        mapState.branchDivergeCount[pathID1] = 0
        mapState.globalSegments[pathID1]

        terms_L = mapState.localTerms[pathID1]

        shootFrame = Pose(controlPoses_G[pathID1])

        allTerms_L[pathID1] = []
        allTerms_G[pathID1] = []

        for term1 in terms_L:
            term1_G = shootFrame.convertLocalToGlobal(term1)

            minDist2 = 1e100

            for currK2 in range(len(currKeys)):
                if currK2 != currK1:
                    pathID2 = currKeys[currK2]
                    segs2 = mapState.globalSegments[pathID2]

                    for seg2 in segs2:
                        for p in seg2:
                            dist2 = sqrt((p[0] - term1_G[0]) ** 2 + (p[1] - term1_G[1]) ** 2)

                            if dist2 < minDist2:
                                minDist2 = dist2

            logger.debug("%s %s %s %s", pathID1, minDist2, "terms:", term1_G)
            if minDist2 > DIST_THRESH:
                allTerms_L[pathID1].append(term1)
                allTerms_G[pathID1].append(term1_G)
                # print pathID1, "terms:", term1
            else:
                if pathID1 != 0:
                    mapState.branchDivergeCount[pathID1] += 1

                # check if this terminal is close to another terminal in different shoot
                isCoincident = False
                for currK2 in range(currK1 + 1, len(currKeys)):
                    pathID2 = currKeys[currK2]
                    otherTerms_G = mapState.globalTerms[pathID2]
                    for p in otherTerms_G:
                        dist = sqrt((p[0] - term1_G[0]) ** 2 + (p[1] - term1_G[1]) ** 2)

                        if dist < DIST_THRESH:
                            isCoincident = True
                if isCoincident:
                    allTerms_L[pathID1].append(term1)
                    allTerms_G[pathID1].append(term1_G)

    mapState.subsumedTerms_L = allTerms_L

    # previous terminal visitation status
    prevTermsData = mapState.pathTermsData
    # prevTermsVisited = mapState.pathTermsVisited
    # mapState.pathTermsVisited = {}
    mapState.pathTermsData = {}

    allPathIDs = mapState.getPathIDs()

    # previous terminals from last computation
    prevTermList = []
    for pathID, terms_L in mapState.subsumedTerms_L.items():
        shootFrame = Pose(controlPoses_G[pathID])

        for term_L in terms_L:
            term1_G = shootFrame.convertLocalToGlobal(term_L)

            prevTermList.append(term1_G)

            minDist = 1e100
            minMatchData = None
            minUUID = None

            # for termTuple, visitStatus in prevTermsVisited.iteritems():
            for termUUID, termData in prevTermsData.items():
                termShootID = termData["frameID"]
                prevTermPoint = termData["term_L"]
                termData["isVisited"]

                if termShootID in allPathIDs:
                    termFrame = Pose(controlPoses_G[termShootID])

                    prevTermPoint_G = termFrame.convertLocalToGlobal(prevTermPoint)

                    prevDist = sqrt(
                        (term1_G[0] - prevTermPoint_G[0]) ** 2
                        + (term1_G[1] - prevTermPoint_G[1]) ** 2
                    )

                    if prevDist < minDist:
                        minDist = prevDist
                        minMatchData = termData
                        minUUID = termUUID

            if minDist < 1.0:
                # minDist drops below its start value only where minMatchData is set
                assert minMatchData is not None
                try:
                    # check for prior matches
                    bestDist = mapState.pathTermsData[minUUID]["minDist"]
                    if minDist < bestDist:
                        # overwrite previous match
                        dataVal = {}
                        dataVal["frameID"] = pathID
                        dataVal["term_L"] = tuple(term_L)
                        dataVal["isVisited"] = minMatchData["isVisited"]
                        dataVal["term_G"] = tuple(term1_G)
                        dataVal["minDist"] = minDist
                        mapState.pathTermsData[minUUID] = dataVal

                    else:
                        dataVal = {}
                        dataVal["frameID"] = pathID
                        dataVal["term_L"] = tuple(term_L)
                        dataVal["isVisited"] = False
                        dataVal["term_G"] = tuple(term1_G)
                        dataVal["minDist"] = None
                        mapState.pathTermsData[next(_TERM_IDS)] = dataVal

                except Exception:
                    # no other matches, create new one
                    dataVal = {}
                    dataVal["frameID"] = pathID
                    dataVal["term_L"] = tuple(term_L)
                    dataVal["isVisited"] = minMatchData["isVisited"]
                    dataVal["term_G"] = tuple(term1_G)
                    dataVal["minDist"] = minDist
                    mapState.pathTermsData[minUUID] = dataVal
                    # (pathID, tuple(term_L), minMatchTuple[2], term1_G, minDist)

            else:
                dataVal = {}
                dataVal["frameID"] = pathID
                dataVal["term_L"] = tuple(term_L)
                dataVal["isVisited"] = False
                dataVal["term_G"] = tuple(term1_G)
                dataVal["minDist"] = None
                mapState.pathTermsData[next(_TERM_IDS)] = dataVal
                # (pathID, tuple(term_L), False, term1_G, None)
                # mapState.pathTermsVisited[(pathID, tuple(term_L))] = False

    # data structures for navigation
    mapState.pathTermsVisited = {}
    mapState.pathTerms = {}
    for uuidVal, termData in mapState.pathTermsData.items():
        mapState.pathTermsVisited[uuidVal] = termData["isVisited"]
        mapState.pathTerms[uuidVal] = termData["term_G"]

    logger.debug("%s %s", "mapState.pathTermsVisited:", mapState.pathTermsVisited)
    logger.debug("%s %s", "mapState.pathTerms:", mapState.pathTerms)
    logger.debug("%s %s", "mapState.pathTermsData:", mapState.pathTermsData)

    mapState.getPathTermsVisited()
    logger.debug("%s %s", "mapState.getPathTerms():", mapState.getPathTerms())
    logger.debug("%s %s", "mapState.getPathTermsVisited:", mapState.getPathTermsVisited())

    termList = []
    pathIDs = list(allTerms_G.keys())

    for pathID in pathIDs:
        for term_G in allTerms_G[pathID]:
            termList.append(term_G)

    termCombos = []
    for j in range(len(termList)):
        for k in range(j + 1, len(termList)):
            termCombos.append((termList[j], termList[k]))

    finalResults = []

    logger.debug("%s %s", "termCombos:", termCombos)

    for termPath in termCombos:
        memberShootIDs = {}

        startPose = termPath[0]
        endPose = termPath[1]

        logger.debug("%s %s %s", "startPose, endPose:", startPose, endPose)

        minStartDist = 1e100
        minStartNode = None
        minEndDist = 1e100
        minEndNode = None

        for edge in mapState.spliceSkeleton.edges():
            globalNodePoint1 = edge[0]
            globalNodePoint2 = edge[1]

            dist1 = sqrt(
                (globalNodePoint1[0] - startPose[0]) ** 2
                + (globalNodePoint1[1] - startPose[1]) ** 2
            )
            dist2 = sqrt(
                (globalNodePoint2[0] - startPose[0]) ** 2
                + (globalNodePoint2[1] - startPose[1]) ** 2
            )

            if dist1 < minStartDist:
                minStartDist = dist1
                minStartNode = globalNodePoint1

            if dist2 < minStartDist:
                minStartDist = dist2
                minStartNode = globalNodePoint2

            dist1 = sqrt(
                (globalNodePoint1[0] - endPose[0]) ** 2 + (globalNodePoint1[1] - endPose[1]) ** 2
            )
            dist2 = sqrt(
                (globalNodePoint2[0] - endPose[0]) ** 2 + (globalNodePoint2[1] - endPose[1]) ** 2
            )

            if dist1 < minEndDist:
                minEndDist = dist1
                minEndNode = globalNodePoint1

            if dist2 < minEndDist:
                minEndDist = dist2
                minEndNode = globalNodePoint2

        startNode = minStartNode
        endNode = minEndNode

        logger.debug("%s %s %s %s", "nodes path from", startNode, "to", endNode)
        shortestSpliceTree, shortestSpliceDist = mapState.spliceSkeleton.shortest_path(endNode)
        currNode = shortestSpliceTree[startNode]

        nodeAttrs = mapState.spliceSkeleton.get_node_attributes(startNode)
        memberPathID = None
        for attr in nodeAttrs:
            if attr[0] == "pathID":
                memberPathID = attr[1]

        memberShootIDs[memberPathID] = None

        splicedSkel = [startNode]
        while currNode != endNode:
            # print "currNode:", currNode
            splicedSkel.append(currNode)

            nodeAttrs = mapState.spliceSkeleton.get_node_attributes(currNode)
            memberPathID = None
            for attr in nodeAttrs:
                if attr[0] == "pathID":
                    memberPathID = attr[1]

            memberShootIDs[memberPathID] = None

            nextNode = shortestSpliceTree[currNode]
            currNode = nextNode
        splicedSkel.append(currNode)

        splicedSkel = ensureEnoughPoints(splicedSkel, max_spacing=0.08, minPoints=5)
        spliceSpline1 = SplineFit(splicedSkel, smooth=0.1)
        splicePoints1 = spliceSpline1.getUniformSamples()

        sPath = {}
        sPath["termPath"] = termPath
        sPath["skelPath"] = splicePoints1
        sPath["memberShootIDs"] = list(memberShootIDs.keys())

        finalResults.append(sPath)

    if plotIter:
        logger.debug("plotting splicedPath2")
        pylab.clf()

        xP = []
        yP = []
        for term in termList:
            xP.append(term[0])
            yP.append(term[1])

        pylab.scatter(xP, yP, color="g", linewidth=1, zorder=11, alpha=0.9)

        for sPath in finalResults:
            path = sPath["skelPath"]

            xP = []
            yP = []
            for p in path:
                xP.append(p[0])
                yP.append(p[1])
            pylab.plot(xP, yP, color="b", zorder=2)

        # mapState.drawWalls()

        logger.debug(
            "%s",
            "saving splicedPath_%04u_%04u_%04u.png"
            % (mapState.hypothesisID, mapState.poseData.numNodes, mapState.spliceCount),
        )
        if run_output.plots:
            pylab.title(f"Spliced Paths, pathIDs = {mapState.getPathIDs()}")
            pylab.savefig(
                "newSplicedPath_%04u_%04u_%04u.png"
                % (mapState.hypothesisID, mapState.poseData.numNodes, mapState.spliceCount)
            )
        mapState.spliceCount += 1

    mapState.allSplices2 = finalResults


def updateLandmarks(mapState):

    ARCH_THRESH = 0.05
    BLOOM_THRESH = 0.05

    pathIDs = mapState.getPathIDs()
    controlPoses = {}
    for pathID in pathIDs:
        controlPoses[pathID] = mapState.pathClasses[pathID]["controlPose"]

    # store landmark points into their proper shoots
    mapState.localLandmarks = {}
    mapState.nodeLandmarks = {}
    for pathID in pathIDs:
        mapState.localLandmarks[pathID] = []
        mapState.nodeLandmarks[pathID] = {}

        nodeSet = mapState.getNodes(pathID)
        for nodeID in nodeSet:
            Pose(controlPoses[pathID])
            nodePose_L = mapState.pathClasses[pathID]["localNodePoses"][nodeID]
            poseFrame_L = Pose(nodePose_L)

            spatialFeature = mapState.poseData.spatialFeatures[nodeID][0]

            landmarkPoint_N = None
            landmarkPoint_L = None

            mapState.nodeLandmarks[pathID][nodeID] = None

            if spatialFeature["bloomPoint"] is not None:
                logger.debug(
                    "%s %s %s %s %s",
                    mapState.hypothesisID,
                    "adding bloomPoint for node",
                    nodeID,
                    "in path",
                    pathID,
                )
                landmarkPoint_N = spatialFeature["bloomPoint"]
                landmarkPoint_L = poseFrame_L.convertLocalToGlobal(landmarkPoint_N)
                mapState.localLandmarks[pathID].append(
                    (landmarkPoint_L, BLOOM_THRESH, "bloomPoint")
                )
                mapState.nodeLandmarks[pathID][nodeID] = (
                    landmarkPoint_N,
                    BLOOM_THRESH,
                    "bloomPoint",
                )

            elif spatialFeature["archPoint"] is not None:
                logger.debug(
                    "%s %s %s %s %s",
                    mapState.hypothesisID,
                    "adding archPoint for node",
                    nodeID,
                    "in path",
                    pathID,
                )
                landmarkPoint_N = spatialFeature["archPoint"]
                landmarkPoint_L = poseFrame_L.convertLocalToGlobal(landmarkPoint_N)
                mapState.localLandmarks[pathID].append((landmarkPoint_L, ARCH_THRESH, "archPoint"))
                mapState.nodeLandmarks[pathID][nodeID] = (landmarkPoint_N, ARCH_THRESH, "archPoint")

            elif spatialFeature["inflectionPoint"] is not None:
                logger.debug(
                    "%s %s %s %s %s",
                    mapState.hypothesisID,
                    "adding inflectionPoint for node",
                    nodeID,
                    "in path",
                    pathID,
                )
                landmarkPoint_N = spatialFeature["inflectionPoint"]
                landmarkPoint_L = poseFrame_L.convertLocalToGlobal(landmarkPoint_N)
                mapState.localLandmarks[pathID].append((landmarkPoint_L, BEND_THRESH, "bendPoint"))
                mapState.nodeLandmarks[pathID][nodeID] = (landmarkPoint_N, BEND_THRESH, "bendPoint")

            # if landmarkPoint_L != None:
            # 	#mapState.localLandmarks[pathID].append(landmarkPoint_L)
            # 	mapState.localLandmarks[pathID].append((landmarkPoint_L, 0.3, "bloomPoint"))

            # mapState.nodeLandmarks[pathID][nodeID] = landmarkPoint_N

    logger.debug("%s %s %s", mapState.hypothesisID, "landmarks:", mapState.localLandmarks)


@logFunction
def addNode(mapState, nodeID, pathID):

    logger.debug("%s %s %s %s", "adding node", nodeID, "to path", pathID)
    if nodeID not in mapState.pathClasses[pathID]["nodeSet"]:
        mapState.pathClasses[pathID]["nodeSet"].append(nodeID)

        # convert the controlPose to coordinates local to the parent frame
        parentPathIDs = mapState.getParentHash()
        controlPoses = mapState.getControlPoses()
        globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)
        shootControlPose_G = globalControlPoses_G[pathID]
        currFrame = Pose(shootControlPose_G)

        nodePose_G = mapState.getNodePose(nodeID)

        nodePose_C = currFrame.convertGlobalPoseToLocal(nodePose_G)

        mapState.pathClasses[pathID]["localNodePoses"][nodeID] = nodePose_C

    else:
        logger.debug("%s %s %s %s", "node", nodeID, "already present in path", pathID)

    mapState.poseParticles["updateCount"]
    particleDist = mapState.poseParticles["snapshots2"][0]

    for p in particleDist:
        nodePose_C = mapState.pathClasses[pathID]["localNodePoses"][nodeID]
        p.addNode(nodeID, pathID, nodePose_C)

    logger.debug("%s %s %s", pathID, "has nodes", mapState.pathClasses[pathID]["nodeSet"])

    updateLandmarks(mapState)
    mapState.isChanged = True


@logFunction
def delNode(mapState, nodeID, pathID):
    logger.debug("%s %s %s %s", "deleting node", nodeID, "from path", pathID)
    mapState.pathClasses[pathID]["nodeSet"].remove(nodeID)
    del mapState.pathClasses[pathID]["localNodePoses"][nodeID]

    mapState.isChanged = True


@logFunction
# def moveNode(mapState, nodeID, splicePathIDs):
def moveNode(mapState, nodeID, targetPathID):
    # change the shoot membership based on fitted splice

    particleDist = mapState.poseParticles["snapshots2"][0]

    # determine which paths are leaves
    pathIDs = mapState.getPathIDs()

    # remove node from other shoots first
    for pathID in pathIDs:
        if nodeID in mapState.pathClasses[pathID]["nodeSet"]:
            logger.debug("%s %s %s %s", "removing node", nodeID, "from path", pathID)
            mapState.pathClasses[pathID]["nodeSet"].remove(nodeID)
            del mapState.pathClasses[pathID]["localNodePoses"][nodeID]

            for p in particleDist:
                p.delNode(nodeID, pathID)

    logger.debug("%s %s %s %s", "adding node", nodeID, "to path", targetPathID)
    mapState.pathClasses[targetPathID]["nodeSet"].append(nodeID)
    # addNode(mapState, nodeID,pathID)

    # convert the controlPose to coordinates local to the parent frame
    parentPathIDs = mapState.getParentHash()

    # control state of maximum likelihood particle determine's location of shoot frame
    controlPoses = mapState.getControlPoses()
    globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)
    shootControlPose_G = globalControlPoses_G[targetPathID]
    currFrame = Pose(shootControlPose_G)

    # convert from global to local
    nodePose_G = mapState.getNodePose(nodeID)
    nodePose_C = currFrame.convertGlobalPoseToLocal(nodePose_G)
    mapState.pathClasses[targetPathID]["localNodePoses"][nodeID] = nodePose_C

    for p in particleDist:
        p.addNode(nodeID, targetPathID, nodePose_C)

    logger.debug(
        "%s %s %s %s",
        "shoot",
        targetPathID,
        "has nodes",
        mapState.pathClasses[targetPathID]["nodeSet"],
    )

    updateLandmarks(mapState)
    mapState.isChanged = True


@logFunction
def mergePath(mapState, pathID):

    parentPathIDs = mapState.getParentHash()

    # target shoot we want to merge to
    mergeTargetPathID = parentPathIDs[pathID]

    logger.debug("%s %s %s %s", "merging", pathID, "to", mergeTargetPathID)

    # if the root shoot, return after doing nothing
    if mergeTargetPathID is None:
        return

    # reparent the direct children of the merged shoot
    childPathIDs = mapState.getChildHash()
    childPathIDs[pathID]

    nodeSet = deepcopy(mapState.pathClasses[pathID]["nodeSet"])

    for nodeID in nodeSet:
        moveNode(mapState, nodeID, mergeTargetPathID)

    delPath(mapState, pathID, mergeTargetPathID)


@logFunction
def delPath(mapState, pathID, mergeTargetID):

    parentPathIDs = mapState.getParentHash()
    controlPoses = mapState.getControlPoses()
    globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

    particleDist2 = mapState.poseParticles["snapshots2"][0]

    # book-keeping for branch tuple indexing
    branchPathIDs = deepcopy(mapState.getPathIDs())
    branchPathIDs.remove(0)
    branchPathIDs.sort()

    partSetControlPoses_G = []

    logger.debug("%s %s %s %s", "deleting path", pathID, "merging to path", mergeTargetID)
    try:
        del mapState.pathClasses[pathID]
        # del mapState.pathTermsVisited[pathID]
        del mapState.localLeaf2LeafPathJunctions[pathID]

        for part in particleDist2:
            partControlPoses = part.getControlPoses()
            partControlPoses_G = computeGlobalControlPoses(partControlPoses, parentPathIDs)

            partSetControlPoses_G.append(partControlPoses_G)

            del part.junctionData[pathID]

            branchTupleIndex = part.maxLikelihoodBranch

            newTupleIndex = []
            for k in range(len(branchPathIDs)):
                indexID = branchPathIDs[k]
                if indexID != pathID:
                    newTupleIndex.append(branchTupleIndex[k])

            newTupleIndex = tuple(newTupleIndex)

            if len(newTupleIndex) > 0:
                part.maxLikelihoodBranch = newTupleIndex
            else:
                part.maxLikelihoodBranch = None

            logger.debug("%s %s %s", "oldTuple, newTuple:", branchTupleIndex, newTupleIndex)

        for childPathID, pathClass in mapState.pathClasses.items():
            if pathClass["parentID"] == pathID:
                # mapState.pathClasses[newPathID] = {"parentID" : controlParentID,
                # 				"branchNodeID" : branchNodeID,
                # 				"localDivergencePose" : localDivergencePose_R,
                # 				"localJunctionPose" : junctionPose_C,
                # 				"tipPoint_L" : tipPoint_C,
                # 				"sameProb" : {},
                # 				"nodeSet" : [branchNodeID,],
                # 				"localNodePoses" : {branchNodeID : nodePose_C},
                # 				"globalJunctionPose" : newGlobJuncPose_G,
                # 				"controlPose" : controlPose_P }

                # parentPathIDs = mapState.getParentHash()
                # controlPoses = mapState.getControlPoses()
                # globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

                # localPathSegsByID = {}
                # for pathID in allPathIDs:
                # 	localPathSegs = mapState.localLeaf2LeafPathJunctions[pathID]["localSegments"]
                # 	localPathSegsByID[pathID] = localPathSegs

                # branchNodeID = pathClass["branchNodeID"]
                # globalJunctionPose_G = pathClass["globalJunctionPose"]
                # globalLongPath_G = mapState.paths[pathID]

                # controlPose_G, controlParentID, tipPoint_G, branchPose_G
                # = getInitSkeletonBranchPoint(globalJunctionPose_G,
                # pathID, globalLongPath_G, parentPathIDs,
                # localPathSegsByID, mapState.localPaths,
                # globalControlPoses_G, plotIter = False, hypothesisID =
                # mapState.hypothesisID, nodeID = branchNodeID)

                # newGlobJuncPose_G = branchPose_G
                # pathClass["globalJunctionPose"] = branchPose_G

                pathClass["parentID"] = mergeTargetID

                oldControlPose_G = globalControlPoses_G[childPathID]

                # compute the control pose relative to the parent
                parentControlPose_G = globalControlPoses_G[mergeTargetID]
                parentFrame = Pose(parentControlPose_G)

                controlPose_P = parentFrame.convertGlobalPoseToLocal(oldControlPose_G)
                pathClass["controlPose"] = controlPose_P

                Pose(oldControlPose_G)

                # junctionPose_C = currFrame.convertGlobalPoseToLocal(globalJunctionPose_G)
                # pathClass["localJunctionPose"] = junctionPose_C

                # tipPoint_C = currFrame.convertGlobalToLocal(tipPoint_G)
                # pathClass["tipPoint_L"] = tipPoint_C

                for nodeID in pathClass["nodeSet"]:
                    nodePose_G = mapState.getNodePose(nodeID)
                    # nodePose_C = currFrame.convertGlobalPoseToLocal(nodePose_G)
                    # pathClass["localNodePoses"][nodeID] = nodePose_C

                    mapState.setNodePose(nodeID, nodePose_G)

                logger.debug("%s %s %s", "reparented pathClass:", childPathID, pathClass)

                for k in range(len(particleDist2)):
                    part = particleDist2[k]

                    # partJunctionPose_G = part.junctionData[childPathID]["globalJunctionPose"]

                    # partControlPoses = part.getControlPoses()
                    # print parentPathIDs, partControlPoses
                    # partControlPoses_G =
                    # computeGlobalControlPoses(partControlPoses,
                    # parentPathIDs)

                    partControlPoses_G = partSetControlPoses_G[k]

                    partParentControlPose_G = partControlPoses_G[mergeTargetID]
                    parentFrame = Pose(partParentControlPose_G)

                    controlPose_P = parentFrame.convertGlobalPoseToLocal(oldControlPose_G)
                    part.junctionData[childPathID]["controlPose"] = controlPose_P

                    part.junctionData[childPathID]["parentID"] = mergeTargetID

    except Exception:
        logger.debug("FAIL to delete path!")
        raise
        pass

    # part.addPath(newPathID, controlParentID, branchNodeID, nodePose_C,
    # localDivergencePose_R, modJunctionPose_G, localJunctionPose_C,
    # localParticleControlPose_P, mapState.NUM_BRANCHES, arcDists, controlPoses_P)

    mapState.isChanged = True


@logFunction
def addPath(mapState, branchNodeID, localDivergencePose_R):
    """

    Create a new shoot branch given the following starting information:

    1) the parent shoot ID
    2) the spatial node ID that begins the new shoot with a detected divergence
    3) the pose of the divergence point in the local coordinates of the spatial node


    From this compute the following information:

    1) the junction point, representing the center of a hypothetical junction
    2) a control point on the parent shoot that allows a distribution of possible branch locations
    3) the computed shoot branch parameters for each currently active pose particle

    """

    logger.debug("%s %s %s %s", "addPath(", mapState.shootIDs, branchNodeID, localDivergencePose_R)

    # the raw pose and posture pose
    nodePose_G = mapState.getNodePose(branchNodeID)
    rawPose_G = mapState.getNodeRawPose(branchNodeID)

    # the localDivergencePose computed from raw local coordinates to global coordinates
    rawPoseFrame = Pose(rawPose_G)
    globalJunctionPose_G = rawPoseFrame.convertLocalOffsetToGlobal(localDivergencePose_R)

    # pathIDs from mapState.localLeaf2LeafPathJunctions structure because recent shoots
    # may not be generated yet
    # allPathIDs = mapState.getPathIDs()
    allPathIDs = list(mapState.localLeaf2LeafPathJunctions.keys())

    # new shoot ID
    # newPathID = mapState.pathIDs
    newPathID = mapState.shootIDs

    # posture curve of local spatial map
    medial0_L = mapState.poseData.medialAxes[branchNodeID]

    # medial axis converted to global coordinates from local posture coordinates
    nodeFrame = Pose(nodePose_G)
    globalMedial0_G = []
    for p in medial0_L:
        globalMedial0_G.append(nodeFrame.convertLocalToGlobal(p))

    parentPathIDs = mapState.getParentHash()
    controlPoses = mapState.getControlPoses()
    globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

    localPathSegsByID = {}
    for pathID in allPathIDs:
        localPathSegs = mapState.localLeaf2LeafPathJunctions[pathID]["localSegments"]
        localPathSegsByID[pathID] = localPathSegs

    # mapState.localPaths[pathID] = localResults[1]
    # localPathSegsByID[newPathID]

    # mapState.localSkeletons = {}
    controlPose_G, controlParentID, tipPoint_G, branchPose_G, controlTerm1_P, controlTerm2_P = (
        getInitSkeletonBranchPoint(
            globalJunctionPose_G,
            newPathID,
            globalMedial0_G,
            parentPathIDs,
            localPathSegsByID,
            mapState.localPaths,
            mapState.localTerms,
            mapState.localSkeletons,
            globalControlPoses_G,
            plotIter=False,
            hypothesisID=mapState.hypothesisID,
            nodeID=branchNodeID,
        )
    )

    # try:
    # branchPose_G, isNoDiverge = getSkeletonBranchPoint(oldBranchPose_G, pathID,
    # parentPathIDs, localPathSegsByID, localPaths, controlPoses_G)
    # except:
    # branchPose_G, isNoDiverge = getSkeletonBranchPoint(oldBranchPose_G, pathID,
    # parentPathIDs, localPathSegsByID, localPaths, controlPoses_G, angThresh = pi)

    # """ compute branch point of posture curve diverging from parent shoot """
    # newGlobJuncPose1_G, controlPoint1_G, angDeriv1 =
    # getBranchPoint(globalJunctionPose_G, parentID, newPathID, trimmedParent_G,
    # globalMedial0_G, plotIter = False, hypothesisID = mapState.hypothesisID, nodeID =
    # branchNodeID)

    # """ compute branch point of parent shoot diverging from posture curve """
    # newGlobJuncPose2_G, controlPoint2_G, angDeriv2 =
    # getBranchPoint(globalJunctionPose_G, newPathID, parentID, globalMedial0_G,
    # trimmedParent_G, plotIter = False, hypothesisID = mapState.hypothesisID, nodeID =
    # branchNodeID)

    # """ the control point that is the flattest determines which curve is the diverging one """
    # """ the curve that is sharpest at the control point is the diverging curve """
    # if angDeriv1 > angDeriv2:
    # 	newGlobJuncPose_G = newGlobJuncPose1_G
    # 	angDeriv = angDeriv1
    # else:
    # 	newGlobJuncPose_G = newGlobJuncPose2_G
    # 	angDeriv = angDeriv2

    # """ regardless, take the branch angle of the child from parent shoot branch point """
    # print "branchPointProb:", angDeriv1, angDeriv2, newGlobJuncPose1_G, newGlobJuncPose2_G
    # newGlobJuncPose_G[2] = newGlobJuncPose1_G[2]
    # print "setting new", newGlobJuncPose_G

    newGlobJuncPose_G = branchPose_G

    # choose a control point that is common between parent and child shoots
    # commonU1, commonU2, cPoint1_G, cPoint2_G = selectCommonOrigin(trimmedParent_G,
    # globalMedial0_G)
    # controlPose_G = [cPoint1_G[0],cPoint1_G[1], 0.0]

    # convert the controlPose to coordinates local to the parent frame
    parentPathIDs = mapState.getParentHash()
    controlPoses = mapState.getControlPoses()
    globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

    # compute the control pose relative to the parent
    parentControlPose_G = globalControlPoses_G[controlParentID]
    parentFrame = Pose(parentControlPose_G)
    controlPose_P = parentFrame.convertGlobalPoseToLocal(controlPose_G)

    nodePose_G = mapState.getNodePose(branchNodeID)
    currFrame = Pose(controlPose_G)
    nodePose_C = currFrame.convertGlobalPoseToLocal(nodePose_G)
    junctionPose_C = currFrame.convertGlobalPoseToLocal(newGlobJuncPose_G)
    tipPoint_C = currFrame.convertGlobalToLocal(tipPoint_G)

    # basic shoot data structure
    mapState.pathClasses[newPathID] = {
        "parentID": controlParentID,
        "branchNodeID": branchNodeID,
        "localDivergencePose": localDivergencePose_R,
        "localJunctionPose": junctionPose_C,
        "tipPoint_L": tipPoint_C,
        "sameProb": {},
        "nodeSet": [
            branchNodeID,
        ],
        "localNodePoses": {branchNodeID: nodePose_C},
        "globalJunctionPose": newGlobJuncPose_G,
        "controlPose": controlPose_P,
        "controlTerm1_P": controlTerm1_P,
        "controlTerm2_P": controlTerm2_P,
    }

    logger.debug("%s %s", "new pathClass:", mapState.pathClasses[newPathID])

    # mapState.pathTermsVisited[newPathID] = False

    mapState.pathIDs += 1
    mapState.shootIDs += 1

    mapState.poseParticles["updateCount"]
    particleDist2 = mapState.poseParticles["snapshots2"][0]

    # FIXME:  Full path spline instead of just relevant section.  Does this always work?
    # parentShoot_G = mapState.paths[parentID]
    # parentShoot_L = mapState.localPaths[controlParentID]
    parentShoot_L = mapState.controlCurves[controlParentID]
    parentShoot_G = []
    for p in parentShoot_L:
        parentShoot_G.append(parentFrame.convertLocalToGlobal(p))

    pathSpline_G = SplineFit(parentShoot_G)

    # add new path to particles
    for part in particleDist2:
        nodePose_G = mapState.getNodePose(branchNodeID)
        rawPose_G = mapState.getNodeRawPose(branchNodeID)

        # get local transform of GPAC to raw pose
        nodeFrame = Pose(nodePose_G)
        transform_N_to_R = nodeFrame.convertGlobalPoseToLocal(rawPose_G)

        # go back and convert this from GPAC pose to raw pose
        particlePose_G = deepcopy(part.pose0)
        particlePose_G[2] = nodePose_G[2]
        particlePoseFrame = Pose(particlePose_G)
        particleRawFrame_G = particlePoseFrame.convertLocalOffsetToGlobal(transform_N_to_R)

        # location of junction point from raw to global in the particle pose
        rawParticlePoseFrame = Pose(particleRawFrame_G)
        particleJunctionPose_G = rawParticlePoseFrame.convertLocalOffsetToGlobal(
            localDivergencePose_R
        )

        # compute the particle control pose based on the global location of the particle pose
        controlPose_L = nodeFrame.convertGlobalPoseToLocal(controlPose_G)
        particleControlPose_G = particlePoseFrame.convertLocalOffsetToGlobal(controlPose_L)

        # print "control poses:", nodePose_G, particlePose_G, controlPose_G,
        # particleControlPose_G

        # location on the parent shoot closest to the locally computed branch point
        minDist, uVal, newJunctionPose_G = pathSpline_G.findClosestPoint(particleJunctionPose_G)

        # angle of junction corrected to the original orientation
        modJunctionPose_G = copy(newJunctionPose_G)
        modJunctionPose_G[2] = globalJunctionPose_G[2]

        # get the arc distance of the control point
        minDist, controlUVal, newControlPose_G = pathSpline_G.findClosestPoint(
            particleControlPose_G
        )
        arcDist = pathSpline_G.dist_u(controlUVal)

        # compute the rails of the branch point distribution
        arcDist + mapState.DIV_LEN * floor(mapState.NUM_BRANCHES / 2.0)
        arcLow = arcDist - mapState.DIV_LEN * floor(mapState.NUM_BRANCHES / 2.0)

        # compute the sample points for the branch point distribution
        arcDists = []
        for k in range(mapState.NUM_BRANCHES):
            newArcDist = arcLow + k * mapState.DIV_LEN
            arcDists.append((newPathID, newArcDist))

        # convert the controlPose to coordinates local to the parent frame
        # compute the control pose relative to the parent
        parentPathIDs = mapState.getParentHash()
        controlPoses = mapState.getControlPoses()
        globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)
        parentControlPose_G = globalControlPoses_G[controlParentID]
        parentFrame = Pose(parentControlPose_G)

        currFrame = Pose(newControlPose_G)
        localJunctionPose_C = currFrame.convertGlobalPoseToLocal(modJunctionPose_G)

        controlPoses_P = []
        for k in range(mapState.NUM_BRANCHES):
            globalControlPose_G = pathSpline_G.getPointOfDist(arcDists[k][1])
            localControlPose_P = parentFrame.convertGlobalPoseToLocal(globalControlPose_G)
            controlPoses_P.append(localControlPose_P)

        localParticleControlPose_P = parentFrame.convertGlobalPoseToLocal(particleControlPose_G)

        # add the details of this junction given particle pose is true
        part.addPath(
            newPathID,
            controlParentID,
            branchNodeID,
            nodePose_C,
            localDivergencePose_R,
            modJunctionPose_G,
            localJunctionPose_C,
            localParticleControlPose_P,
            mapState.NUM_BRANCHES,
            arcDists,
            controlPoses_P,
        )

    logger.debug("%s %s %s %s", "newPath", newPathID, "=", mapState.pathClasses[newPathID])

    updateLandmarks(mapState)

    mapState.isChanged = True

    return newPathID
