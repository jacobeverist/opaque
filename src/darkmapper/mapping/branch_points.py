"""Branch point search on path skeletons: where a child path departs from its parent, and trimming of the branch at that point (moved from branches)."""

import logging
import math
from copy import copy, deepcopy
from math import acos, pi, sqrt

import pylab
from numpy import array
from scipy.spatial import cKDTree

from darkmapper import output as run_output
from darkmapper.geometry import graph

from . import icp_geometry
from .constants import CONTIG_DIST
from .departures import (
    computeDivergencePoint,
    getAngleDerivatives,
    getClosestPairs,
    getPointDistances,
    getSimpleSoupDeparture,
    getSoupDivergence,
    getTangentIntersections,
)
from .functions import (
    Intersect,
    logFunction,
    printStack,
)
from .legacy_pose import Pose
from .origins import selectCommonOrigin
from .skeleton_paths import (
    ensureEnoughPoints,
    getSkeletonPath,
)
from .splices import orientPath
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)

pathPlotCount = 0


@logFunction
def getInitSkeletonBranchPoint(
    globalJunctionPose,
    currShootID,
    globalMedial_G,
    parentShootIDs,
    localPathSegsByID,
    localPaths,
    localTerms,
    localSkeletons,
    globalControlPoses,
    plotIter=False,
    hypothesisID=0,
    nodeID=0,
    arcDist=0.0,
):
    """
    1)  get the control point, common length between current and most senior parent
    2)  branch point is the part of current skeleton that diverges from all non-descendent skeletons

    """

    allPointSoup_G = []

    allPathIDs = list(localPathSegsByID.keys())

    # isAncestor = {}
    # parentID = parentShootIDs[currShootID]
    # while parentID != None:
    # 	isAncestor[parentID] = True
    # 	parentID = parentShootIDs[parentID]

    # ancestorIDs = []
    # for shootID, isAncestor in isAncestor.iteritems():
    # 	if isAncestor:
    # 		ancestorIDs.append(shootID)

    # print currShootID, "ancestorIDs:", ancestorIDs

    pathSegsByID_G = {}
    terms_G = {}
    # for shootID in ancestorIDs:
    for shootID in allPathIDs:
        shootTerms_L = localTerms[shootID]
        localSegs_L = localPathSegsByID[shootID]
        SplineFit(localPaths[shootID]).getUniformSamples()
        controlPose_G = globalControlPoses[shootID]

        localSegs_G = []
        descenFrame = Pose(controlPose_G)
        for seg in localSegs_L:
            newSeg = []
            for p in seg:
                newPose = descenFrame.convertLocalOffsetToGlobal(p)
                allPointSoup_G.append(newPose[0:2])
                newSeg.append(newPose)
            localSegs_G.append(newSeg)

        pathSegsByID_G[shootID] = localSegs_G

        # localPath_G = []
        # for p in localPath_L:
        # newPose = descenFrame.convertLocalOffsetToGlobal(p)
        # allPointSoup_G.append(newPose[0:2])
        # localPath_G.append(newPose)

        shootTerms_G = []
        for p in shootTerms_L:
            term_G = descenFrame.convertLocalToGlobal(p)
            shootTerms_G.append(term_G)
        terms_G[shootID] = shootTerms_G

    globalSkeletons = {}
    pathIDs = list(localSkeletons.keys())

    for pathID in pathIDs:
        skel = localSkeletons[pathID]
        controlPose = globalControlPoses[pathID]
        parentShootIDs[pathID]

        origControlOrigin = Pose(controlPose)

        globalSkeletonGraph = graph.graph()

        for edge in skel.edges():
            nodePoint1 = edge[0]
            nodePoint2 = edge[1]

            globalNodePoint1 = tuple(origControlOrigin.convertLocalToGlobal(nodePoint1))
            globalNodePoint2 = tuple(origControlOrigin.convertLocalToGlobal(nodePoint2))

            dist = sqrt(
                (globalNodePoint1[0] - globalNodePoint2[0]) ** 2
                + (globalNodePoint1[1] - globalNodePoint2[1]) ** 2
            )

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

        globalSkeletons[pathID] = globalSkeletonGraph

    globalSplices = {}
    for shootID in allPathIDs:
        globalSplices[shootID] = []

        globalSkeleton = globalSkeletons[shootID]

        shootTerms_G = terms_G[shootID]

        for j in range(len(shootTerms_G)):
            term1 = shootTerms_G[j]
            for k in range(j + 1, len(shootTerms_G)):
                term2 = shootTerms_G[k]

                splicePoints1 = getSkeletonPath(globalSkeleton, term1, term2)

                globalSplices[shootID].append((term1, term2, splicePoints1))

    maxSkeletonID = 0
    maxSkeletonContigFrac = 0.0
    maxSpliceID = 0

    for shootID in allPathIDs:
        shootSplices_G = globalSplices[shootID]

        maxContigFrac = 0.0
        maxContigIndex = 0

        for spliceIndex in range(len(shootSplices_G)):
            term1, term2, splicePoints = shootSplices_G[spliceIndex]

            # make sure the overlap of both shoots are oriented the same way
            orientedMedial_G = orientPath(globalMedial_G, splicePoints)

            kdInput = []
            for j in range(0, len(splicePoints)):
                p_1 = splicePoints[j]
                kdInput.append(p_1[0:2])

            kdTree = cKDTree(array(kdInput))

            contigCount = 0
            maxContig = 0
            for i in range(0, len(orientedMedial_G)):
                p_2 = orientedMedial_G[i]

                queryPoint = p_2[0:2]
                minDist, i_1 = kdTree.query(array(queryPoint))
                p_1 = splicePoints[i_1]

                if minDist < CONTIG_DIST:
                    contigCount += 1
                    if contigCount > maxContig:
                        maxContig = contigCount
                else:
                    contigCount = 0

            contigFrac = float(maxContig) / float(len(orientedMedial_G))

            logger.debug(
                "%s %s %s %s %s %s",
                "contigFrac:",
                maxContig,
                shootID,
                spliceIndex,
                len(orientedMedial_G),
                contigFrac,
            )

            if contigFrac > maxContigFrac:
                maxContigFrac = contigFrac
                maxContigIndex = spliceIndex

        if maxContigFrac > maxSkeletonContigFrac:
            maxSkeletonID = shootID
            maxSpliceID = maxContigIndex
            maxSkeletonContigFrac = maxContigFrac

    # print "initSkeletonBranchPoint:", maxSkeletonID, maxSpliceSegID, maxSkeletonContigFrac

    # controlSplice = shootSplicesByID_G[maxSkeletonID][maxSpliceID]
    # controlTerm1_G, controlTerm2_G, controlSplice = shootSplices_G[maxSpliceID]
    controlTerm1_G, controlTerm2_G, controlSplice = globalSplices[maxSkeletonID][maxSpliceID]

    parentControlPose = globalControlPoses[maxSkeletonID]
    parentFrame = Pose(parentControlPose)

    controlTerm1_P = parentFrame.convertGlobalToLocal(controlTerm1_G)
    controlTerm2_P = parentFrame.convertGlobalToLocal(controlTerm2_G)

    orientedMedial_G = orientPath(globalMedial_G, controlSplice)

    """
	maxSkeletonID = 0
	maxSkeletonContigFrac = 0.0
	maxSkeletonSegID = 0

	for shootID in allPathIDs:
		shootSegs_G = pathSegsByID_G[shootID]

		maxContigFrac = 0.0
		maxContigIndex = 0

		for segIndex in range(len(shootSegs_G)):

			seg = shootSegs_G[segIndex]

			orientedMedial_G = orientPath(globalMedial_G, seg)

			kdInput = []
			for j in range(0,len(seg)):
				p_1 = seg[j]
				kdInput.append(p_1[0:2])

			kdTree = cKDTree(array(kdInput))

			contigCount = 0
			maxContig = 0
			for i in range(0,len(orientedMedial_G)):

				p_2 = orientedMedial_G[i]

				queryPoint = p_2[0:2]
				minDist, i_1 = kdTree.query(array(queryPoint))
				p_1 = seg[i_1]

				if minDist < CONTIG_DIST:
					contigCount += 1
					if contigCount > maxContig:
						maxContig = contigCount
				else:
					contigCount = 0

			contigFrac = float(maxContig)/float(len(orientedMedial_G))

			print "contigFrac:", maxContig, shootID, segIndex, len(orientedMedial_G), contigFrac

			if contigFrac > maxContigFrac:
				maxContigFrac = contigFrac
				maxContigIndex = segIndex

		if maxContigFrac > maxSkeletonContigFrac:
			maxSkeletonID = shootID
			maxSkeletonSegID = maxContigIndex
			maxSkeletonContigFrac = maxContigFrac

	controlSeg = pathSegsByID_G[maxSkeletonID][maxSkeletonSegID]
	orientedMedial_G = orientPath(globalMedial_G, controlSeg)

	"""

    # compute the control point
    # commonU1, commonU2, commonP1, commonP2 = selectCommonOrigin(controlSeg, orientedMedial_G)
    commonU1, commonU2, commonP1, commonP2 = selectCommonOrigin(controlSplice, orientedMedial_G)

    # get branch point from all skeletons
    branchPose_G, isDiverge, noTipDist, tipPoint_G = getSimpleSoupDeparture(
        None, globalJunctionPose, allPointSoup_G, globalMedial_G, angThresh=2 * pi
    )

    # convert control pose from global to parent frame
    controlPose_G = commonP1
    controlPose_G[2] = 0.0
    controlParentID = maxSkeletonID
    # parentControlPose_G = globalControlPoses[controlParentID]
    # shootFrame = Pose(parentControlPose_G)
    # controlPose_P = shootFrame.convertGlobalPoseToLocal(controlPose_G)

    # currFrame = Pose(controlPose_G)
    # branchPose_C = currFrame.convertGlobalPoseToLocal(branchPose_G)

    # placeholder values, not true branch point
    # branchParentID = controlParentID

    logger.debug(
        "%s %s %s %s %s %s %s %s %s",
        "initSkeletonBranchPoint:",
        maxSkeletonID,
        maxSpliceID,
        maxSkeletonContigFrac,
        controlPose_G,
        branchPose_G,
        tipPoint_G,
        controlTerm1_G,
        controlTerm2_G,
    )

    # return controlPose_G, controlParentID, tipPoint_G, branchPose_G

    return controlPose_G, controlParentID, tipPoint_G, branchPose_G, controlTerm1_P, controlTerm2_P


@logFunction
def getSkeletonBranchPoint(
    tipPoint_G,
    globalJunctionPose,
    currShootID,
    parentShootIDs,
    localPathSegsByID,
    localPaths,
    globalControlPoses,
    angThresh=0.8,
    plotIter=False,
    hypothesisID=0,
    nodeID=0,
    arcDist=0.0,
):
    """
    2)  branch point is the part of current skeleton that diverges from all non-descendent skeletons
    """

    # bookkeeping, find all descendants of current shoot
    isDescendant = {}
    isAncestor = {}

    for key in list(parentShootIDs.keys()):
        isDescendant[key] = False
        isAncestor[key] = False

    parentID = parentShootIDs[currShootID]
    while parentID is not None:
        isAncestor[parentID] = True
        parentID = parentShootIDs[parentID]

    currDescen = [currShootID]
    while True:
        for val in currDescen:
            isDescendant[val] = True

        newDescen = [currShootID]

        for key, val in parentShootIDs.items():
            if val in currDescen:
                newDescen.append(key)

        if len(currDescen) == len(newDescen):
            break

        currDescen = list(set(currDescen + newDescen))

    # we are potentially branching or controlling from any of the non-descendant skeletons
    nonDescentIDs = []
    for shootID, isDescen in isDescendant.items():
        if not isDescen:
            nonDescentIDs.append(shootID)

    ancestorIDs = []
    for shootID, ancestor in isAncestor.items():
        if ancestor:
            ancestorIDs.append(shootID)

    currSegs_L = localPathSegsByID[currShootID]
    currControlPose_G = globalControlPoses[currShootID]

    # convert to global frame
    currSegs_G = []
    currFrame = Pose(currControlPose_G)
    for seg in currSegs_L:
        newSeg = []
        for p in seg:
            newSeg.append(currFrame.convertLocalOffsetToGlobal(p))
        currSegs_G.append(newSeg)

    logger.debug("%s %s %s", currShootID, "ancestorIDs:", ancestorIDs)

    ancestorPointSoup_G = []
    allPointSoup_G = []

    pathSegsByID_G = {}
    # for shootID in nonDescentIDs:
    for shootID in ancestorIDs:
        localSegs_L = localPathSegsByID[shootID]
        controlPose_G = globalControlPoses[shootID]
        localPath_L = SplineFit(localPaths[shootID]).getUniformSamples()

        localSegs_G = []
        descenFrame = Pose(controlPose_G)
        for seg in localSegs_L:
            newSeg = []
            for p in seg:
                newPose = descenFrame.convertLocalOffsetToGlobal(p)
                # allPointSoup_G.append(newPose[0:2])
                newSeg.append(newPose)
            localSegs_G.append(newSeg)

        pathSegsByID_G[shootID] = localSegs_G

        localPath_G = []
        for p in localPath_L:
            newPose = descenFrame.convertLocalOffsetToGlobal(p)
            ancestorPointSoup_G.append(newPose[0:2])
            localPath_G.append(newPose)

    pathSegsByID_G = {}
    for shootID in nonDescentIDs:
        controlPose_G = globalControlPoses[shootID]
        localPath_L = SplineFit(localPaths[shootID]).getUniformSamples()

        descenFrame = Pose(controlPose_G)

        for p in localPath_L:
            newPose = descenFrame.convertLocalOffsetToGlobal(p)
            allPointSoup_G.append(newPose[0:2])

    """
	2)  branch point is the part of current skeleton that diverges from all non-descendent skeletons
	"""

    minDist = 1e100
    minBranchPose = None
    minIsNoDiverge = False
    minTipPoint_G = None
    for k in range(len(currSegs_G)):
        seg_G = currSegs_G[k]

        try:
            # get branch point from all skeletons
            branchPose_G, isNoDiverge, tipDist, newTipPoint_G = getSimpleSoupDeparture(
                tipPoint_G,
                globalJunctionPose,
                ancestorPointSoup_G,
                seg_G,
                angThresh=angThresh,
                plotIter=plotIter,
                hypothesisID=hypothesisID,
                numNodes=nodeID,
                pathID=arcDist,
            )
            logger.debug(
                "%s %s %s %s %s %s %s",
                "simpleSoup returned",
                k,
                branchPose_G,
                isNoDiverge,
                tipDist,
                tipPoint_G,
                newTipPoint_G,
            )

            # dist = sqrt((branchPose_G[0]-globalJunctionPose[0])**2 +
            # (branchPose_G[1]-globalJunctionPose[1])**2)
            dist = tipDist

            if dist < minDist:
                minDist = dist
                minBranchPose = branchPose_G
                minIsNoDiverge = isNoDiverge
                minTipPoint_G = newTipPoint_G

                # clarify that we are diverging from non-descendants
                try:
                    frontNoDiverge, backNoDiverge = getSoupDivergence(
                        branchPose_G,
                        allPointSoup_G,
                        seg_G,
                        angThresh=angThresh,
                        plotIter=plotIter,
                        hypothesisID=hypothesisID,
                        numNodes=nodeID,
                        pathID=arcDist,
                    )
                    logger.debug("%s %s %s %s", "returned", k, frontNoDiverge, backNoDiverge)
                    minIsNoDiverge = frontNoDiverge and backNoDiverge
                except Exception:
                    minIsNoDiverge = True

        except Exception:
            branchPose_G = None

    logger.debug(
        "%s %s %s %s %s %s %s",
        "skeletonBranchPoint:",
        minBranchPose,
        minIsNoDiverge,
        "minDist =",
        minDist,
        "tipPoint =",
        minTipPoint_G,
    )

    if minBranchPose is None:
        raise

    return minBranchPose, minIsNoDiverge, minDist, minTipPoint_G


@logFunction
def getBranchPoint(
    globalJunctionPose,
    parentPathID,
    childPathID,
    path1,
    path2,
    plotIter=False,
    hypothesisID=0,
    nodeID=0,
    arcDist=0.0,
):
    # get the trimmed version of child and parent paths that are overlapping in some fashion

    # Assumption:  one section of the child shoot is overlapped and closely aligned with the
    # parent shoot

    global pathPlotCount

    logger.debug("getBranchPoint():")

    logger.debug("%s %s %s", "lengths of parent and child paths:", len(path1), len(path2))

    # return exception if we receive an invalid path
    if len(path1) == 0:
        logger.debug("path1 has zero length")
        raise

    if len(path2) == 0:
        logger.debug("path2 has zero length")
        raise

    # make sure the overlap of both shoots are oriented the same way
    orientedPath2 = orientPath(path2, path1)

    # compute the control point
    commonU1, commonU2, commonP1, commonP2 = selectCommonOrigin(path1, orientedPath2)

    # compute spline for each set of points
    path1Spline = SplineFit(path1, smooth=0.1)
    path2Spline = SplineFit(orientedPath2, smooth=0.1)

    # get uniform selection of points along curve segments with the tangent angle interpolated
    pathPoints1 = path1Spline.getUniformSamples(interpAngle=True)
    pathPoints2 = path2Spline.getUniformSamples(interpAngle=True)

    # compute the angle derivative at each point of the curves
    angDerivs1 = getAngleDerivatives(pathPoints1)
    getAngleDerivatives(pathPoints2)

    # for each point on the child path, find its closest pair on the parent path
    distances, indices = getClosestPairs(pathPoints2, pathPoints1)

    pathPoints2_rvrs = deepcopy(pathPoints2)
    pathPoints2_rvrs.reverse()

    # get the closest point to the current junction pose and each points' distance to it
    juncDists, minDist2, juncI = getPointDistances(pathPoints2, globalJunctionPose)
    logger.debug("%s %s %s", "minDist2, juncI:", minDist2, juncI)
    juncI_rvrs = len(pathPoints2) - juncI - 1
    # juncDists_rvrs, minDist2, juncI_rvrs = getPointDistances(pathPoints2_rvrs, globalJunctionPose)

    # find the first point on the child shoot that is within radius 1.0 of junction point
    frontInd = 0
    backInd = len(pathPoints2) - 1

    path2Indices = list(range(0, len(pathPoints2)))

    frontFound = False
    backFound = False
    for k in path2Indices:
        if not frontFound and juncDists[k] <= 1.0:
            frontInd = k
            frontFound = True

    path2Indices.reverse()
    for k in path2Indices:
        if not backFound and juncDists[k] <= 1.0:
            backInd = k
            backFound = True

    logger.debug("%s %s %s", "frontFound, backFound:", frontFound, backFound)
    logger.debug("%s %s %s", "frontInd, backInd:", frontInd, backInd)

    # compute the divergence point of the child shoot from the parent in the front
    frontDepI, newFrontDepI, forePathIndex, maxFront, frontDiffAngles = computeDivergencePoint(
        juncI, frontInd, distances, indices, pathPoints1, pathPoints2
    )

    # reverse the direction of all of the input datas and compute the divergence point from the rear
    distances_rvrs = copy(distances)
    distances_rvrs.reverse()
    indices_rvrs = copy(indices)
    indices_rvrs.reverse()

    backDepI, newBackDepI, backPathIndex, maxBack, backDiffAngles = computeDivergencePoint(
        juncI_rvrs, backInd, distances_rvrs, indices_rvrs, pathPoints1, pathPoints2_rvrs
    )

    # unreverse output data
    backDepI = len(pathPoints2) - backDepI - 1
    newBackDepI = len(pathPoints2) - newBackDepI - 1
    backDiffAngles.reverse()

    # reset to the tip match distance
    distances[frontInd]
    distances[backInd]

    # sum of closest points on front and back
    # select the one with minimal cost

    # path section for our front departure hypothesis
    pathSec1 = pathPoints2[: frontDepI + 1]
    pathSec1.reverse()

    # path section for our back departure hypothesis
    pathSec2 = pathPoints2[backDepI:]

    # distance of departure point from known junction point
    p0 = pathSec1[0]
    juncDist1 = sqrt((globalJunctionPose[0] - p0[0]) ** 2 + (globalJunctionPose[1] - p0[1]) ** 2)

    p0 = pathSec2[0]
    juncDist2 = sqrt((globalJunctionPose[0] - p0[0]) ** 2 + (globalJunctionPose[1] - p0[1]) ** 2)

    logger.debug("%s %s", "pathSec1 hypothesis discrepancy distance:", juncDist1)
    logger.debug("%s %s", "pathSec2 hypothesis discrepancy distance:", juncDist2)

    """
	cases
	1) near-zero length of path section, never departs, not the path, high juncDist
	2) near-zero length, no match count, low juncDist, correct path
	3) high path length, high match count, low juncDist, incorrect path
	4) no match count, high junc dist, incorrect
	5) no match count, low junc dist, correct
	"""

    # FIXME:  Assumes that we are only diverging in one direction, selects only one point
    # retrieve terminator points of the diverging section of the child shoot
    if juncDist1 <= juncDist2:
        # FIXME: if [0,frontDepI] has high overlap compared to total length, then we reject it
        pathPoints2[0]
        pathPoints2[frontDepI]

        newPath2 = pathPoints2[:newFrontDepI]
        newPath2.reverse()

    else:
        # FIXME: if [backDepI,len(distances)-1] has high overlap compared to total length,
        # then we reject it
        pathPoints2[backDepI]
        pathPoints2[len(distances) - 1]

        newPath2 = pathPoints2[newBackDepI:]

    # convert path so that the points are uniformly distributed
    # make sure path is greater than 5 points
    newPath3 = ensureEnoughPoints(newPath2, max_spacing=0.08, minPoints=5)

    leafPath = deepcopy(newPath3)

    # compute direction from which the curve diverges from parent shoot
    frontVec = [0.0, 0.0]
    indic = list(range(3))
    indic.reverse()

    for i in indic:
        if i + 2 < len(leafPath):
            p1 = leafPath[i + 2]
            p2 = leafPath[i]
            vec = [p2[0] - p1[0], p2[1] - p1[1]]
            frontVec[0] += vec[0]
            frontVec[1] += vec[1]

    frontMag = math.sqrt(frontVec[0] * frontVec[0] + frontVec[1] * frontVec[1])
    frontVec[0] /= frontMag
    frontVec[1] /= frontMag

    # extend edge back towards the parent shoot such that it most likely overlaps
    newP1 = (leafPath[0][0] + frontVec[0] * 2, leafPath[0][1] + frontVec[1] * 2)

    leafPath.insert(0, newP1)

    medial2 = deepcopy(leafPath)

    # take the short length segment that we hope overlaps the parent shoot
    edge1 = medial2[0:2]

    """ make a smaller version of these edges, supposedly so that we are not
		intersecting the parent in more than one place
	"""
    # newP1 = (edge1[1][0] + frontVec[0]*2, edge1[1][1] + frontVec[1]*2)

    # edge1 = [newP1, edge1[1]]

    # find the intersection points with the parent shoot
    interPoints = []
    for k in range(len(path1) - 1):
        shootEdge = [path1[k], path1[k + 1]]
        isIntersect1, point1 = Intersect(edge1, shootEdge)
        if isIntersect1:
            interPoints.append(point1)
            break

    # replace the extended edges with a termination point on the parent shoot
    medial2 = medial2[1:]

    # take the closest intersection point
    if isIntersect1:
        termPoint = newPath3[0]
        minDist = 1e100
        minIndex = 0

        for k in range(len(interPoints)):
            intPoint = interPoints[k]
            dist = sqrt((intPoint[0] - termPoint[0]) ** 2 + (intPoint[1] - termPoint[1]) ** 2)

            if dist < minDist:
                minDist = dist
                minIndex = k

        intPoint = interPoints[minIndex]
        medial2.insert(0, intPoint)

    # angle inverted, starting from parent shoot, out in direction of divergence
    juncAng = acos(-frontVec[0])
    if -frontVec[1] < 0.0:
        juncAng = -juncAng

    # get divergence point by using tangent intersection method
    # This method instead of angle/dist threshold approaches

    try:
        foreIntI, backIntI, juncForeAng, juncBackAng = getTangentIntersections(
            pathPoints1,
            pathPoints2,
            frontDepI,
            backDepI,
            indices[frontDepI],
            indices[backDepI],
            juncI,
            indices[juncI],
            pathPlotCount,
            hypothesisID=hypothesisID,
            nodeID=nodeID,
            plotIter=True,
        )
        logger.debug("%s %s %s", "foreIntI, backIntI:", foreIntI, backIntI)

        """ junction distances are equal if both of the indices selected juncI as the departure point on path2'
			occurs if path2 does not come close enough to path1 to get under distance 0.1
		"""
        [
            pathPoints1[foreIntI][0],
            pathPoints1[foreIntI][1],
            globalJunctionPose[2],
        ]
        pathPoints1[forePathIndex][0], pathPoints1[forePathIndex][1]
        angDerivs1[forePathIndex]

        [
            pathPoints1[backIntI][0],
            pathPoints1[backIntI][1],
            globalJunctionPose[2],
        ]
        pathPoints1[backPathIndex][0], pathPoints1[backPathIndex][1]
        angDerivs1[backPathIndex]

        logger.debug("%s %s %s", "juncDist1, juncDist2 =", juncDist1, juncDist2)
        if juncDist1 == juncDist2:
            juncDist2 = sqrt(
                (globalJunctionPose[0] - p0[0]) ** 2 + (globalJunctionPose[1] - p0[1]) ** 2
            )

            foreDist = sqrt(
                (pathPoints1[foreIntI][0] - globalJunctionPose[0]) ** 2
                + (pathPoints1[foreIntI][1] - globalJunctionPose[1]) ** 2
            )
            backDist = sqrt(
                (pathPoints1[backIntI][0] - globalJunctionPose[0]) ** 2
                + (pathPoints1[backIntI][1] - globalJunctionPose[1]) ** 2
            )

            logger.debug("%s %s %s", "foreDist, backDist =", foreDist, backDist)

            if foreDist < backDist:
                globJuncPose = [pathPoints1[foreIntI][0], pathPoints1[foreIntI][1], juncForeAng]
                controlPoint = pathPoints1[forePathIndex][0], pathPoints1[forePathIndex][1]
                angDeriv = angDerivs1[forePathIndex]

            else:
                globJuncPose = [pathPoints1[backIntI][0], pathPoints1[backIntI][1], juncBackAng]
                controlPoint = pathPoints1[backPathIndex][0], pathPoints1[backPathIndex][1]
                angDeriv = angDerivs1[backPathIndex]

        elif juncDist1 < juncDist2:
            globJuncPose = [pathPoints1[foreIntI][0], pathPoints1[foreIntI][1], juncForeAng]
            controlPoint = pathPoints1[forePathIndex][0], pathPoints1[forePathIndex][1]
            angDeriv = angDerivs1[forePathIndex]
        else:
            globJuncPose = [pathPoints1[backIntI][0], pathPoints1[backIntI][1], juncBackAng]
            controlPoint = pathPoints1[backPathIndex][0], pathPoints1[backPathIndex][1]
            angDeriv = angDerivs1[backPathIndex]

        logger.debug("%s %s", "globJuncPose =", globJuncPose)

    except Exception:
        logger.debug("getTangentIntersections() failed!")
        foreDist = sqrt(
            (pathPoints1[forePathIndex][0] - globalJunctionPose[0]) ** 2
            + (pathPoints1[forePathIndex][1] - globalJunctionPose[1]) ** 2
        )
        backDist = sqrt(
            (pathPoints1[backPathIndex][0] - globalJunctionPose[0]) ** 2
            + (pathPoints1[backPathIndex][1] - globalJunctionPose[1]) ** 2
        )

        [
            pathPoints1[forePathIndex][0],
            pathPoints1[forePathIndex][1],
            globalJunctionPose[2],
        ]
        pathPoints1[forePathIndex][0], pathPoints1[forePathIndex][1]
        angDerivs1[forePathIndex]

        [
            pathPoints1[backPathIndex][0],
            pathPoints1[backPathIndex][1],
            globalJunctionPose[2],
        ]
        pathPoints1[backPathIndex][0], pathPoints1[backPathIndex][1]
        angDerivs1[backPathIndex]

        if foreDist < backDist:
            globJuncPose = [
                pathPoints1[forePathIndex][0],
                pathPoints1[forePathIndex][1],
                globalJunctionPose[2],
            ]
            controlPoint = pathPoints1[forePathIndex][0], pathPoints1[forePathIndex][1]
            angDeriv = angDerivs1[forePathIndex]
        else:
            globJuncPose = [
                pathPoints1[backPathIndex][0],
                pathPoints1[backPathIndex][1],
                globalJunctionPose[2],
            ]
            controlPoint = pathPoints1[backPathIndex][0], pathPoints1[backPathIndex][1]
            angDeriv = angDerivs1[backPathIndex]

        # globJuncPose = [medial2[0][0], medial2[0][1], juncAng]
        # controlPoint = pathPoints1[backPathIndex][0], pathPoints1[backPathIndex][1]

    # last junction point is the intersection point

    if plotIter:
        pylab.clf()
        xP = []
        yP = []
        for p in path2:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color=(0.5, 0.5, 1.0))

        if False:
            P1 = pathPoints2[frontInd]
            P2 = pathPoints2[frontDepI]

            P3 = pathPoints2[backDepI]
            P4 = pathPoints2[backInd]

            # 0, frontDepI
            xP = [P1[0], P2[0]]
            yP = [P1[1], P2[1]]
            pylab.scatter(xP, yP, color="b")

            # backDepI, -1
            xP = [P3[0], P4[0]]
            yP = [P3[1], P4[1]]
            pylab.scatter(xP, yP, color="g")

            # angle references
            PF = pathPoints1[forePathIndex]
            xP = [
                PF[0],
            ]
            yP = [
                PF[1],
            ]
            pylab.scatter(xP, yP, color="b", alpha=0.5, zorder=100)

            PB = pathPoints1[backPathIndex]
            xP = [
                PB[0],
            ]
            yP = [
                PB[1],
            ]
            pylab.scatter(xP, yP, color="g", alpha=0.5, zorder=100)

        pylab.scatter([globalJunctionPose[0]], [globalJunctionPose[1]], color="r")
        pylab.scatter([globJuncPose[0]], [globJuncPose[1]], color="k")
        pylab.scatter([controlPoint[0]], [controlPoint[1]], color="k", alpha=0.5)

        pylab.scatter([commonP1[0], commonP2[0]], [commonP1[1], commonP2[1]], color="b")

        xP = []
        yP = []
        for p in path1:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color=(1.0, 0.5, 0.5))

        xP = []
        yP = []
        cutMedial = medial2[1:]
        for p in cutMedial:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color="k")

        logger.debug("%s %s", "trimDeparture:", pathPlotCount)
        printStack()

        if run_output.plots:
            pylab.title(f"{juncDist1:1.2f} {juncDist2:1.2f} {juncAng:1.2f} {angDeriv:1.2f}")
            # pylab.savefig("trimDeparture2_%04u_%04u_%04u.png" % (hypothesisID, nodeID, pathPlotCount))
            pylab.savefig(
                "trimDeparture2_%04u_%04u_%1.1f_%04u.png"
                % (hypothesisID, nodeID, arcDist, pathPlotCount)
            )

        pathPlotCount += 1

    return globJuncPose, controlPoint, angDeriv


@logFunction
def trimBranch(
    pathID,
    parentPathID,
    controlPose_P,
    oldTipPoint_L,
    oldBranchPose_L,
    localPathSegsByID,
    localPaths,
    parentPathIDs,
    controlPoses_G,
    plotIter=False,
    hypothesisID=0,
    nodeID=0,
    arcDist=0.0,
):

    global pathPlotCount

    localFrame = Pose(controlPose_P)
    # localFrame = Pose(controlPoses_G[pathID])

    # get branch point landmark
    currFrame = Pose(controlPoses_G[pathID])
    oldBranchPose_G = currFrame.convertLocalOffsetToGlobal(oldBranchPose_L)
    oldTipPoint_G = currFrame.convertLocalToGlobal(oldTipPoint_L)

    logger.debug("%s %s %s", "oldBranchPose_L, oldTipPoint_L =", oldBranchPose_L, oldTipPoint_L)
    logger.debug("%s %s %s", "oldBranchPose_G, oldTipPoint_G =", oldBranchPose_G, oldTipPoint_G)

    try:
        branchPose_G, isNoDiverge, tipDist, branchTipPoint_G = getSkeletonBranchPoint(
            oldTipPoint_G,
            oldBranchPose_G,
            pathID,
            parentPathIDs,
            localPathSegsByID,
            localPaths,
            controlPoses_G,
            plotIter=plotIter,
            hypothesisID=hypothesisID,
            nodeID=nodeID,
            arcDist=arcDist,
        )
    except Exception:
        branchPose_G, isNoDiverge, tipDist, branchTipPoint_G = getSkeletonBranchPoint(
            oldTipPoint_G,
            oldBranchPose_G,
            pathID,
            parentPathIDs,
            localPathSegsByID,
            localPaths,
            controlPoses_G,
            angThresh=pi,
            plotIter=plotIter,
            hypothesisID=hypothesisID,
            nodeID=nodeID,
            arcDist=arcDist,
        )

    branchPose_L = currFrame.convertGlobalPoseToLocal(branchPose_G)
    branchPose_P = localFrame.convertLocalOffsetToGlobal(branchPose_L)

    branchTipPoint_L = currFrame.convertGlobalToLocal(branchTipPoint_G)
    branchTipPoint_P = localFrame.convertLocalToGlobal(branchTipPoint_L)

    # get trimmed path

    # path1 = parentPath
    # path2 = childPath

    path1 = localPaths[parentPathID]
    path2 = localPaths[pathID]

    particlePath2 = []
    for p in path2:
        p1 = localFrame.convertLocalToGlobal(p)
        particlePath2.append(p1)

    p_1, branchIndex, minDist = icp_geometry.findClosestPointInA(particlePath2, branchPose_P)
    p_2, tipIndex, minDist = icp_geometry.findClosestPointInA(particlePath2, branchTipPoint_P)

    if branchIndex == len(particlePath2) - 1:
        branchIndex = len(particlePath2) - 2
        tipIndex = len(particlePath2) - 1

    elif branchIndex == 0:
        branchIndex = 1
        tipIndex = 0

    if tipIndex < branchIndex:
        newPath2 = particlePath2[: branchIndex + 1]
        newPath2.reverse()
    else:
        newPath2 = particlePath2[branchIndex:]

    newTipPoint_P = newPath2[-1]
    newTipPoint_L = localFrame.convertGlobalToLocal(newTipPoint_P)
    newTipPoint_G = currFrame.convertLocalToGlobal(newTipPoint_L)

    logger.debug(
        "%s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s",
        "trimBranch:",
        hypothesisID,
        nodeID,
        pathID,
        arcDist,
        tipDist,
        oldTipPoint_G,
        branchTipPoint_G,
        newTipPoint_G,
        branchTipPoint_P,
        newTipPoint_P,
        branchPose_G,
        branchIndex,
        tipIndex,
        len(particlePath2),
        p_1,
        p_2,
    )

    # convert path so that the points are uniformly distributed
    newPath3 = ensureEnoughPoints(newPath2, max_spacing=0.08, minPoints=5)

    if plotIter:
        # pathPlotCount = 0

        pylab.clf()
        xP = []
        yP = []
        for p in newPath3:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color=(0.0, 0.0, 1.0), zorder=9)

        xP = []
        yP = []
        for p in path1:
            xP.append(p[0])
            yP.append(p[1])
        pylab.plot(xP, yP, color=(1.0, 0.5, 0.5))

        xP = []
        yP = []
        for p in particlePath2:
            xP.append(p[0])
            yP.append(p[1])
            pylab.plot(xP, yP, color="m", alpha=0.5, zorder=8)

        pylab.scatter(
            [
                branchPose_P[0],
            ],
            [
                branchPose_P[1],
            ],
            color="r",
        )
        pylab.scatter(
            [
                controlPose_P[0],
            ],
            [
                controlPose_P[1],
            ],
            color="b",
        )
        # pylab.scatter([origControlPose[0],], [origControlPose[1],], color='g')
        # pylab.scatter([branchPose_G[0],], [branchPose_G[1],], color='m')

        pylab.axis("equal")
        pylab.title("hyp %d nodeID %d %1.2f" % (hypothesisID, nodeID, branchPose_G[2]))
        pylab.savefig(
            "trimDeparture_%04u_%04u_%1.1f_%d.png" % (hypothesisID, nodeID, arcDist, pathPlotCount)
        )

        logger.debug(
            "%s",
            "saving trimDeparture_%04u_%04u_%1.1f_%d.png"
            % (hypothesisID, nodeID, arcDist, pathPlotCount),
        )

        pathPlotCount += 1

    # convert back to local coordinate system for each shoot

    # branchTipPoint_L = currFrame.convertGlobalToLocal(branchTipPoint_G)
    # branchTipPoint_P = localFrame.convertLocalToGlobal(branchTipPoint_L)
    oldBranchPose_G = currFrame.convertLocalOffsetToGlobal(oldBranchPose_L)

    # print "trimBranch:", hypothesisID, nodeID, pathID, arcDist, tipDist, oldTipPoint_G,
    # branchTipPoint_G, newTipPoint_G, branchTipPoint_P, newTipPoint_P, branchIndex, tipIndex,
    # len(particlePath2), p_1, p_2

    # print "oldTipPoint, newTipPoint:", oldTipPoint_G, newTipPoint_G, hypothesisID, nodeID, arcDist

    localNewPath3 = []
    for p in newPath3:
        p1 = localFrame.convertGlobalToLocal(p)
        localNewPath3.append(p1)

    localParticlePath2 = []
    for p in particlePath2:
        p1 = localFrame.convertGlobalToLocal(p)
        localParticlePath2.append(p1)

    localJuncPose = localFrame.convertGlobalPoseToLocal(branchPose_P)

    logger.debug("%s %s %s", "localJuncPose = branchPose_L", localJuncPose, branchPose_L)

    # return localNewPath3, localJuncPose, localParticlePath2
    return localNewPath3, newTipPoint_L, branchPose_L, localParticlePath2, isNoDiverge
