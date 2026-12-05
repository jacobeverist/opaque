"""Branch point search, joint branch computation, branch trimming and common origins (from shoots.py)."""

import logging
import math
import sys
from copy import deepcopy
from math import sqrt

import pylab

from darkmapper import output as run_output

from . import gen_icp, icp_geometry
from .branch_points import trimBranch
from .constants import LANDMARK_THRESH
from .functions import (
    logFunction,
)
from .icp_compat import matchErrors
from .legacy_pose import Pose
from .pool import map_jobs
from .skeleton_paths import (
    computeGlobalControlPoses,
    ensureEnoughPoints,
    spliceSkeletons,
)
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)

globalPlotCount = 0


def _joint_branch_job(job):
    return computeJointBranch(*job[:12])


def batchJointBranch(branchJobs):
    return map_jobs(_joint_branch_job, branchJobs)


@logFunction
def computeJointBranch(
    localPathSegsByID,
    localTerms,
    localPaths,
    localSkeletons,
    controlPoses,
    tipPoints,
    junctionPoses,
    landmarks,
    parentPathIDs,
    arcDists,
    numNodes=0,
    hypothesisID=0,
):

    logger.debug("%s %s", "computeJointBranch()", numNodes)
    sys.stdout.flush()

    newBranchPoses_L = {0: None}
    newBranchPoses_G = {0: None}
    trimmedPaths = {}
    longestPaths = {0: localPaths[0]}
    arcDist = 0.0

    # operate only the non-root skeletons
    allPathIDs = deepcopy(list(parentPathIDs.keys()))
    branchPathIDs = deepcopy(list(parentPathIDs.keys()))
    branchPathIDs.remove(0)
    branchPathIDs.sort()

    # result object
    branchResult = {}
    branchResult["branchPathIDs"] = branchPathIDs
    branchResult["arcDists"] = arcDists
    branchResult["controlSet"] = controlPoses
    branchResult["matchCounts"] = {}
    branchResult["costSum"] = {}
    branchResult["branchPoses_L"] = {}
    branchResult["tipPoints_L"] = {}
    # branchResult["splices_G"] = {}

    controlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)
    branchPoses_G = {}
    for pathID in branchPathIDs:
        branchPose_L = junctionPoses[pathID]
        thisFrame = Pose(controlPoses_G[pathID])
        branchPoses_G[pathID] = thisFrame.convertLocalOffsetToGlobal(branchPose_L)

    for pathID in branchPathIDs:
        parentID = parentPathIDs[pathID]

        controlPose_P = controlPoses[pathID]

        # place the segments back into parent frame with control point from arc distance
        localPathSegs = localPathSegsByID[pathID]
        childFrame = Pose(controlPose_P)
        childPathSegs_P = []
        for k in range(len(localPathSegs)):
            localSeg = localPathSegs[k]
            placedSeg = []
            for p in localSeg:
                p1 = childFrame.convertLocalOffsetToGlobal(p)
                placedSeg.append(p1)
            childPathSegs_P.append(placedSeg)

        # FIXME:  add in parent skeleton, all other non-descendant skeletons
        parentPathSegs = localPathSegsByID[parentID]

        # evaluate overlap of parent and child skeleton
        lastCost1, matchCount1 = skeletonOverlapCost(
            childPathSegs_P, parentPathSegs, plotIter=False, n1=0, n2=0, arcDist=0.0
        )

        # get the trimmed child shoot at the new designated branch point from parent
        trimPath_L, tipPoint_L, branchPose_L, longPath_L, isNoDiverge = trimBranch(
            pathID,
            parentID,
            controlPose_P,
            tipPoints[pathID],
            junctionPoses[pathID],
            localPathSegsByID,
            localPaths,
            parentPathIDs,
            controlPoses_G,
            plotIter=False,
            arcDist=arcDist,
            nodeID=numNodes,
            hypothesisID=hypothesisID,
        )

        childFrame = Pose(controlPoses_G[pathID])
        branchPose_G = childFrame.convertLocalOffsetToGlobal(branchPose_L)

        newBranchPoses_G[pathID] = branchPose_G
        newBranchPoses_L[pathID] = branchPose_L

        # newTipPoints_L = {0:None}
        # newTipPoints_G = {0:None}
        # branchResult["tipPoints_L"] = {}

        trimmedPaths[pathID] = trimPath_L
        longestPaths[pathID] = longPath_L

        # store the computed branch point and evaluation results
        # if isNoDiverge:
        # 	branchResult["matchCounts"][pathID] = 0
        # else:
        # 	branchResult["matchCounts"][pathID] = matchCount1
        branchResult["matchCounts"][pathID] = matchCount1
        branchResult["costSum"][pathID] = lastCost1
        branchResult["branchPoses_L"][pathID] = branchPose_L
        branchResult["tipPoints_L"][pathID] = tipPoint_L

    # find the splice through skeleton
    spliceSkeleton_G = spliceSkeletons(
        localSkeletons, controlPoses_G, newBranchPoses_L, parentPathIDs
    )

    splicedPaths_G = computeAllSplices2(
        controlPoses_G, localTerms, localPathSegsByID, spliceSkeleton_G
    )

    # store the splices
    branchResult["splices_G"] = deepcopy(splicedPaths_G)

    # sum the match counts and cost across branches
    totalMatchCount = 0
    totalCost = 0.0
    for pathID in branchPathIDs:
        totalMatchCount += branchResult["matchCounts"][pathID]
        totalCost += branchResult["costSum"][pathID]

    branchResult["totalMatchCount"] = totalMatchCount
    branchResult["totalCost"] = totalCost

    branchResult["trimmedPaths"] = trimmedPaths
    branchResult["longestPaths"] = longestPaths

    landmarks_G = []
    for pathID in allPathIDs:
        currFrame = Pose(controlPoses_G[pathID])
        for point_L, pointThresh, pointName in landmarks[pathID]:
            point_G = currFrame.convertLocalToGlobal(point_L)
            landmarks_G.append((point_G, pointThresh, pointName))

    oldTipPoints_G = []
    for pathID in branchPathIDs:
        currFrame = Pose(controlPoses_G[pathID])
        tipPoint_L = tipPoints[pathID]
        tipPoint_G = currFrame.convertLocalToGlobal(tipPoint_L)
        oldTipPoints_G.append(tipPoint_G)

    tipPoints_G = []
    for pathID in branchPathIDs:
        currFrame = Pose(controlPoses_G[pathID])
        tipPoint_L = branchResult["tipPoints_L"][pathID]
        tipPoint_G = currFrame.convertLocalToGlobal(tipPoint_L)
        tipPoints_G.append(tipPoint_G)

    # LANDMARK_THRESH = 1e100
    # LANDMARK_THRESH = 3.0
    # LANDMARK_THRESH = 4.5

    distSum = 0.0
    for i in range(len(landmarks_G)):
        p1 = landmarks_G[i][0]
        thresh1 = landmarks_G[i][1]
        for j in range(i + 1, len(landmarks_G)):
            p2 = landmarks_G[j][0]
            thresh2 = landmarks_G[j][1]
            dist = sqrt((p1[0] - p2[0]) ** 2 + (p1[1] - p2[1]) ** 2)

            if thresh2 > thresh1:
                pass

            if dist < LANDMARK_THRESH:
                # distSum += sqrt(dist*dist/(maxThresh*maxThresh))

                distSum += sqrt(dist * dist / (thresh1 * thresh1 + thresh2 * thresh2))

                # if dist > maxThresh:
                # 	distSum += 10.0*dist*dist
                # else:
                # 	distSum += dist*dist

    # add the distance from branch points if they exist
    """
	for pathID in branchPathIDs:
		p1 = newBranchPoses_G[pathID]
		for j in range(0, len(landmarks_G)):
			p2 = landmarks_G[j][0]
			thresh2 = landmarks_G[j][1]
			dist = sqrt((p1[0]-p2[0])**2 + (p1[1]-p2[1])**2)

			maxThresh = thresh2

			if dist < LANDMARK_THRESH:

				distSum += sqrt(dist*dist/(maxThresh*maxThresh))
	"""

    # branchResult["landmarkCost"] = distSum / totalMatchCount
    branchResult["landmarkCost"] = distSum
    branchResult["landmarks_G"] = landmarks_G

    # if plotIter:
    if True:
        pylab.clf()

        for pathID in branchPathIDs:
            childFrame = Pose(controlPoses_G[pathID])
            # branchPose_G = childFrame.convertLocalOffsetToGlobal(branchPose_L)

            trimPath_L = trimmedPaths[pathID]

            for splicePath in splicedPaths_G:
                xP = []
                yP = []
                for p in splicePath:
                    xP.append(p[0])
                    yP.append(p[1])
                pylab.plot(xP, yP, color="r", zorder=10, alpha=0.3)

            xP = []
            yP = []
            for p in trimPath_L:
                p1 = childFrame.convertLocalToGlobal(p)
                xP.append(p1[0])
                yP.append(p1[1])
                pylab.plot(xP, yP, color="k", alpha=0.8, zorder=8)

            # xP = []
            # yP = []
            # for p in longPath_L:
            # 	p1 = childFrame.convertLocalToGlobal(p)
            # 	xP.append(p1[0])
            # 	yP.append(p1[1])
            # 	pylab.plot(xP,yP, color='m', alpha=0.5)

            for edge in spliceSkeleton_G.edges():
                globalNodePoint1 = edge[0]
                globalNodePoint2 = edge[1]

                xP = [globalNodePoint1[0], globalNodePoint2[0]]
                yP = [globalNodePoint1[1], globalNodePoint2[1]]

                pylab.plot(xP, yP, color="k", alpha=0.2)

            for tipPoint_G in tipPoints_G:
                xP = [
                    tipPoint_G[0],
                ]
                yP = [
                    tipPoint_G[1],
                ]

                pylab.scatter(xP, yP, color="b", zorder=9)

            for tipPoint_G in oldTipPoints_G:
                xP = [
                    tipPoint_G[0],
                ]
                yP = [
                    tipPoint_G[1],
                ]

                pylab.scatter(xP, yP, color="y", zorder=9)

            pylab.scatter(
                [
                    newBranchPoses_G[pathID][0],
                ],
                [
                    newBranchPoses_G[pathID][1],
                ],
                color="m",
                zorder=9,
            )
            # pylab.scatter([controlPoses_G[pathID][0],], [controlPoses_G[pathID][1],], color='b')

        xP = []
        yP = []
        for pathID in allPathIDs:
            currFrame = Pose(controlPoses_G[pathID])
            for point_L, pointThresh, pointName in landmarks[pathID]:
                point_G = currFrame.convertLocalToGlobal(point_L)
                xP.append(point_G[0])
                yP.append(point_G[1])

        pylab.scatter(xP, yP, color="k", zorder=9)

        pylab.axis("equal")
        pylab.title(
            "hyp %d nodeID %d %d %1.2f" % (hypothesisID, numNodes, totalMatchCount, distSum)
        )

        nameStr = "computeJointBranch_%04u_%04u_%04u"
        arcDistList = []
        for pathID in branchPathIDs:
            nameStr += "_%1.1f"
            arcDistList.append(arcDists[pathID])
        nameStr += ".png"

        arcDistTuple = tuple(arcDistList)
        arcTuple = (hypothesisID, numNodes, pathID) + arcDistTuple
        nameStr = nameStr % arcTuple

        if run_output.plots:
            pylab.savefig(nameStr)
            logger.debug("%s %s", "saving", nameStr)

    return branchResult


def computeAllSplices2(controlPoses_G, localTerms, localSegments, spliceSkeleton):
    """
    1) get all terminals of each skeleton
    2) eliminate terminals that are "subsumed" by other shoots
    3) find splices between the remaining terminals


    FIXME: how to eliminate so many possibilities when junctions are not aligned?
    FIXME: what if two terminals are very close to one another, how to select only one? not both or zero

    """
    DIST_THRESH = 0.2

    globalTerms = {}

    for pathID, terms in localTerms.items():
        globalTerms[pathID] = []
        shootFrame = Pose(controlPoses_G[pathID])
        for term in terms:
            globalP = shootFrame.convertLocalToGlobal(term)
            globalTerms[pathID].append(globalP)

    globalSegments = {}

    for pathID, segs in localSegments.items():
        globalSegments[pathID] = []
        shootFrame = Pose(controlPoses_G[pathID])
        for seg in segs:
            globalSeg = []
            for p in seg:
                globalP = shootFrame.convertLocalOffsetToGlobal(p)
                globalSeg.append(globalP)

            globalSegments[pathID].append(globalSeg)

    # of all the terms, find the ones that are not subsumed by other shoots

    branchDivergeCount = {}

    allTerms_L = {}
    allTerms_G = {}
    currKeys = list(globalSegments.keys())

    for currK1 in range(len(currKeys)):
        pathID1 = currKeys[currK1]
        branchDivergeCount[pathID1] = 0
        globalSegments[pathID1]

        terms_L = localTerms[pathID1]

        shootFrame = Pose(controlPoses_G[pathID1])

        allTerms_L[pathID1] = []
        allTerms_G[pathID1] = []

        for term1 in terms_L:
            term1_G = shootFrame.convertLocalToGlobal(term1)

            minDist2 = 1e100

            for currK2 in range(len(currKeys)):
                if currK2 != currK1:
                    pathID2 = currKeys[currK2]
                    segs2 = globalSegments[pathID2]

                    for seg2 in segs2:
                        for p in seg2:
                            dist2 = sqrt((p[0] - term1_G[0]) ** 2 + (p[1] - term1_G[1]) ** 2)

                            if dist2 < minDist2:
                                minDist2 = dist2

            logger.debug("%s %s %s %s", pathID1, minDist2, "terms:", term1_G)
            if minDist2 > DIST_THRESH:
                allTerms_L[pathID1].append(term1)
                allTerms_G[pathID1].append(term1_G)
            else:
                branchDivergeCount[pathID1] += 1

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

        for edge in spliceSkeleton.edges():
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
        shortestSpliceTree, shortestSpliceDist = spliceSkeleton.shortest_path(endNode)
        currNode = shortestSpliceTree[startNode]

        nodeAttrs = spliceSkeleton.get_node_attributes(startNode)
        memberPathID = None
        for attr in nodeAttrs:
            if attr[0] == "pathID":
                memberPathID = attr[1]

        memberShootIDs[memberPathID] = None

        splicedSkel = [startNode]
        while currNode != endNode:
            # print "currNode:", currNode
            splicedSkel.append(currNode)

            nodeAttrs = spliceSkeleton.get_node_attributes(currNode)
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

        finalResults.append(splicePoints1)

    return finalResults


@logFunction
def skeletonOverlapCost(childPathSegs, parentPathSegs, plotIter=False, n1=0, n2=0, arcDist=0.0):

    global globalPlotCount

    def computeMatchError(a, b, Ca, Cb):

        ax = a[0]
        ay = a[1]

        bx = b[0]
        by = b[1]

        dx = bx - ax
        dy = by - ay

        c11 = Ca[0][0]
        c12 = Ca[0][1]
        c21 = Ca[1][0]
        c22 = Ca[1][1]

        b11 = Cb[0][0]
        b12 = Cb[0][1]
        b21 = Cb[1][0]
        b22 = Cb[1][1]

        res11 = b11 + c11
        res12 = b12 + c12
        res21 = b21 + c21
        res22 = b22 + c22

        resDet = res22 * res11 - res12 * res21

        q11 = res22 / resDet
        q12 = -res12 / resDet
        q21 = -res21 / resDet
        q22 = res11 / resDet

        errVal = dx * (dx * q11 + dy * q12) + dy * (dx * q21 + dy * q22)

        return errVal

    minMatchDist = 0.1
    minMatchDist2 = 0.1
    matchAngTol = math.pi / 4.0

    # sample a series of points from the medial curves
    # augment points with point-to-line covariances
    # treat the points with the point-to-line constraint

    parentVecSoup = []
    parentCovSoup = []
    for skelSeg in parentPathSegs:
        covPoints = icp_geometry.addGPACVectorCovariance(skelSeg, high_var=1.00, low_var=1.00)
        parentCovSoup += deepcopy(covPoints)
        parentVecSoup += deepcopy(skelSeg)

    childCovSoup = []
    childVecSoup = []
    for skelSeg in childPathSegs:
        covPoints = icp_geometry.addGPACVectorCovariance(skelSeg, high_var=1.00, low_var=1.00)
        childCovSoup += deepcopy(covPoints)
        childVecSoup += deepcopy(skelSeg)

    # find the matching pairs
    match_pairs = []
    for i in range(len(parentVecSoup)):
        p_1 = parentVecSoup[i]

        try:
            p_2, i_2, minDist = icp_geometry.findClosestPointWithAngle(
                childVecSoup, p_1, matchAngTol
            )

            if minDist <= minMatchDist:
                # add to the list of match pairs less than 1.0 distance apart
                # keep A points and covariances untransformed
                C1 = parentCovSoup[i][2]
                C2 = childCovSoup[i_2][2]

                # we store the untransformed point, but the transformed covariance of the A point
                match_pairs.append([parentVecSoup[i], childVecSoup[i_2], C1, C2])

        except Exception:
            pass

    for i in range(len(childVecSoup)):
        p_1 = childVecSoup[i]

        try:
            p_2, i_2, minDist = icp_geometry.findClosestPointWithAngle(
                parentVecSoup, p_1, matchAngTol
            )

            if minDist <= minMatchDist2:
                # add to the list of match pairs less than 1.0 distance apart
                # keep A points and covariances untransformed
                C1 = parentCovSoup[i_2][2]
                C2 = childCovSoup[i][2]

                # we store the untransformed point, but the transformed covariance of the A point
                match_pairs.append([parentVecSoup[i_2], childVecSoup[i], C1, C2])
        except Exception:
            pass

    # match error of every pair in one call (was computeMatchErrorP per pair)
    vals = matchErrors([0.0, 0.0, 0.0], match_pairs)
    sum1 = sum(vals, 0.0)

    newCost = sum1

    # draw final position
    if plotIter:
        pylab.clf()
        pylab.axes()
        match_global = []

        for pair in match_pairs:
            p1 = pair[0]
            p2 = pair[1]

            match_global.append([p1, p2])

        gen_icp.draw_matches(match_global, [0.0, 0.0, 0.0])

        for path in childPathSegs:
            xP = []
            yP = []
            for p in path:
                xP.append(p[0])
                yP.append(p[1])

            pylab.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

        xP = []
        yP = []
        for path in parentPathSegs:
            xP = []
            yP = []
            for p in path:
                xP.append(p[0])
                yP.append(p[1])

        pylab.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

        gen_icp.plotEnv()
        if run_output.plots:
            pylab.title("%u -- %s , %.1f, %d" % (n1, repr(n2), newCost, len(match_pairs)))

            pylab.xlim(-6, 10)
            pylab.ylim(-8, 8)
            pylab.savefig("cost_plot_%1.2f_%04u.png" % (arcDist, globalPlotCount))
        pylab.clf()

        # save inputs
        globalPlotCount += 1

    return newCost, len(match_pairs)
