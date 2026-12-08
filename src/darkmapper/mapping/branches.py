"""Branch point search, joint branch computation, branch trimming and common origins (from shoots.py)."""

import logging
import math
from copy import deepcopy
from math import sqrt
from typing import Any

from darkmapper import output as run_output
from darkmapper.viz import debug_plots

from . import icp_geometry
from .branch_points import trimBranch
from .constants import LANDMARK_THRESH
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


def _joint_branch_job(job):
    """``job`` is the keyword arguments of ``computeJointBranch``."""
    return computeJointBranch(**job)


def batchJointBranch(branchJobs):
    """Results in job order; a ``JobFailed`` for a branch candidate that found no answer."""
    return map_jobs(_joint_branch_job, branchJobs, failed_kind="branch_candidate")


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

    newBranchPoses_L: dict[Any, Any] = {0: None}
    newBranchPoses_G: dict[Any, Any] = {0: None}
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
        lastCost1, matchCount1 = skeletonOverlapCost(childPathSegs_P, parentPathSegs)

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
            arcDist=arcDist,
            nodeID=numNodes,
            hypothesisID=hypothesisID,
        )

        childFrame = Pose(controlPoses_G[pathID])
        branchPose_G = childFrame.convertLocalOffsetToGlobal(branchPose_L)

        newBranchPoses_G[pathID] = branchPose_G
        newBranchPoses_L[pathID] = branchPose_L

        trimmedPaths[pathID] = trimPath_L
        longestPaths[pathID] = longPath_L

        # store the computed branch point and evaluation results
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

    distSum = 0.0
    for i in range(len(landmarks_G)):
        p1 = landmarks_G[i][0]
        thresh1 = landmarks_G[i][1]
        for j in range(i + 1, len(landmarks_G)):
            p2 = landmarks_G[j][0]
            thresh2 = landmarks_G[j][1]
            dist = sqrt((p1[0] - p2[0]) ** 2 + (p1[1] - p2[1]) ** 2)

            if dist < LANDMARK_THRESH:
                distSum += sqrt(dist * dist / (thresh1 * thresh1 + thresh2 * thresh2))

    # add the distance from branch points if they exist

    branchResult["landmarkCost"] = distSum
    branchResult["landmarks_G"] = landmarks_G

    if run_output.plots:
        debug_plots.joint_branch(
            hypothesisID,
            numNodes,
            branchPathIDs,
            allPathIDs,
            arcDists,
            controlPoses_G,
            trimmedPaths,
            splicedPaths_G,
            spliceSkeleton_G,
            tipPoints_G,
            oldTipPoints_G,
            newBranchPoses_G,
            landmarks,
            totalMatchCount,
            distSum,
        )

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
        spliceSpline1 = SplineFit(splicedSkel)
        splicePoints1 = spliceSpline1.getUniformSamples()

        finalResults.append(splicePoints1)

    return finalResults


def skeletonOverlapCost(childPathSegs, parentPathSegs):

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
    nearest, nearestDist = icp_geometry.closestPointsWithAngle(
        childVecSoup, parentVecSoup, matchAngTol
    )
    for i in range(len(parentVecSoup)):
        i_2 = nearest[i]
        minDist = nearestDist[i]

        if minDist <= minMatchDist:
            # add to the list of match pairs less than 1.0 distance apart
            # keep A points and covariances untransformed
            C1 = parentCovSoup[i][2]
            C2 = childCovSoup[i_2][2]

            # we store the untransformed point, but the transformed covariance of the A point
            match_pairs.append([parentVecSoup[i], childVecSoup[i_2], C1, C2])

    nearest, nearestDist = icp_geometry.closestPointsWithAngle(
        parentVecSoup, childVecSoup, matchAngTol
    )
    for i in range(len(childVecSoup)):
        i_2 = nearest[i]
        minDist = nearestDist[i]

        if minDist <= minMatchDist2:
            # add to the list of match pairs less than 1.0 distance apart
            # keep A points and covariances untransformed
            C1 = parentCovSoup[i_2][2]
            C2 = childCovSoup[i][2]

            # we store the untransformed point, but the transformed covariance of the A point
            match_pairs.append([parentVecSoup[i_2], childVecSoup[i], C1, C2])

    # match error of every pair in one call (was computeMatchErrorP per pair)
    vals = matchErrors([0.0, 0.0, 0.0], match_pairs)
    sum1 = sum(vals, 0.0)

    newCost = sum1

    return newCost, len(match_pairs)
