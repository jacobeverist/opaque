"""Branch point search on path skeletons: where a child path departs from its parent, and trimming of the branch at that point (moved from branches)."""

import logging
from math import pi, sqrt

import pylab
from numpy import array
from scipy.spatial import KDTree

from darkmapper import fallbacks
from darkmapper.errors import DegenerateInputError, InvariantError, NoSolutionError
from darkmapper.geometry import graph

from . import icp_geometry
from .constants import CONTIG_DIST
from .departures import (
    getSimpleSoupDeparture,
    getSoupDivergence,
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

    pathSegsByID_G = {}
    terms_G = {}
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

            kdTree = KDTree(array(kdInput))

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

			kdTree = KDTree(array(kdInput))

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

    return controlPose_G, controlParentID, tipPoint_G, branchPose_G, controlTerm1_P, controlTerm2_P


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
                pathID=int(arcDist),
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
            if tipDist is None:
                raise InvariantError("trimBranch: departure without a tip distance")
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
                        pathID=int(arcDist),
                    )
                    logger.debug("%s %s %s %s", "returned", k, frontNoDiverge, backNoDiverge)
                    minIsNoDiverge = frontNoDiverge and backNoDiverge
                except (DegenerateInputError, NoSolutionError) as err:
                    fallbacks.fallback(
                        "branch_divergence", err, nodeID, "taking the branch as not diverging"
                    )
                    minIsNoDiverge = True

        except (DegenerateInputError, NoSolutionError) as err:
            # this segment has no departure point; the others may
            logger.debug("segment %s: no departure (%s)", k, err)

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
        raise NoSolutionError("getSkeletonBranchPoint: minBranchPose is None")

    return minBranchPose, minIsNoDiverge, minDist, minTipPoint_G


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
    except (DegenerateInputError, NoSolutionError) as err:
        fallbacks.fallback("branch_point", err, nodeID, "retrying with any departure angle")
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

    oldBranchPose_G = currFrame.convertLocalOffsetToGlobal(oldBranchPose_L)

    # print "trimBranch:", hypothesisID, nodeID, pathID, arcDist, tipDist, oldTipPoint_G,
    # branchTipPoint_G, newTipPoint_G, branchTipPoint_P, newTipPoint_P, branchIndex, tipIndex,
    # len(particlePath2), p_1, p_2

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

    return localNewPath3, newTipPoint_L, branchPose_L, localParticlePath2, isNoDiverge
