"""Branch and junction computation for a map hypothesis (moved from MapState; each function takes the MapState as ``mapState``)."""

import logging
from copy import deepcopy
from math import fabs, pi, sqrt

import pylab

from darkmapper import output as run_output

# from MapProcess import selectLocalCommonOrigin, selectCommonOrigin
from darkmapper.mapping.branches import batchJointBranch
from darkmapper.mapping.constants import JOINT_DIST
from darkmapper.mapping.functions import diffAngle, logFunction
from darkmapper.mapping.legacy_pose import Pose
from darkmapper.mapping.paths import addPath
from darkmapper.mapping.skeleton_paths import computeGlobalControlPoses, getSkeletonPath
from darkmapper.mapping.spline_fit import SplineFit

logger = logging.getLogger(__name__)


@logFunction
def resetBranches(mapState):

    mapState.branchArcBins = {}
    mapState.jointBranchEvaluations = {}

    parentPathIDs = mapState.getParentHash()

    # mapState.DIV_LEN = 0.2

    allPathIDs = mapState.getPathIDs()

    mapState.controlCurves = {}
    for pathID in allPathIDs:
        if mapState.pathClasses[pathID]["parentID"] is not None:
            parentPathID = parentPathIDs[pathID]
            parentSkeleton = mapState.localSkeletons[parentPathID]
            parentTerm1 = mapState.pathClasses[pathID]["controlTerm1_P"]
            parentTerm2 = mapState.pathClasses[pathID]["controlTerm2_P"]

            mapState.controlCurves[pathID] = getSkeletonPath(
                parentSkeleton, parentTerm1, parentTerm2
            )
        else:
            mapState.controlCurves[pathID] = mapState.localPaths[pathID]

    for pathID in allPathIDs:
        if mapState.pathClasses[pathID]["parentID"] is not None:
            parentPathID = parentPathIDs[pathID]
            # pathSpline = SplineFit(mapState.localPaths[parentPathID])
            pathSpline = SplineFit(mapState.controlCurves[parentPathID])

            totalDist = pathSpline.dist_u(1.0)

            branchSpace = {}

            currDist = 0.0
            branchSpace[currDist] = None
            while currDist <= totalDist:
                currDist += mapState.DIV_LEN
                branchSpace[currDist] = None

            mapState.branchArcBins[pathID] = branchSpace

    mapState.branchControlPoses = {}
    mapState.branchArcDists = {}
    for pathID in allPathIDs:
        if pathID != 0:
            mapState.branchControlPoses[pathID] = {}
            mapState.branchArcDists[pathID] = []

            parentPathID = parentPathIDs[pathID]
            # pathSpline = SplineFit(mapState.localPaths[parentPathID])
            pathSpline = SplineFit(mapState.controlCurves[parentPathID])

            totalDist = pathSpline.dist_u(1.0)

            # arc distances
            currDist = 0.0
            mapState.branchArcDists[pathID].append(currDist)

            # control poses
            controlPose_P = pathSpline.getPointOfDist(currDist)
            controlPose_P[2] = 0.0
            mapState.branchControlPoses[pathID][currDist] = controlPose_P

            while currDist <= totalDist:
                # arc distances
                currDist += mapState.DIV_LEN
                mapState.branchArcDists[pathID].append(currDist)

                # control poses
                controlPose_P = pathSpline.getPointOfDist(currDist)
                controlPose_P[2] = 0.0
                mapState.branchControlPoses[pathID][currDist] = controlPose_P

    mapState.jointBranchEvaluations = {}


@logFunction
def batchPrecomputeBranches(mapState, jointComboControlSets):
    # precompute the evaluation for branches and cache result
    # each branch point is the max likelihood of each pose particle
    # computes discretized samples around each maximum likelihood branch point

    # probSets:  [ (pathID, globJuncPose), ]
    # possible locations of branch point shoot pathID

    jointComboControlSets = sorted(jointComboControlSets, reverse=True)

    # sorted list of pathIDs for indexing arc distances in order to make indexable tuples
    allPathIDs = mapState.getPathIDs()
    branchPathIDs = deepcopy(allPathIDs)
    branchPathIDs.remove(0)
    branchPathIDs.sort()

    # data needed for branch computation processes
    localSkeletons = {}
    controlPoses = {}
    junctionPoses = {}
    tipPoints = {}
    localPathSegsByID = {}
    localTermsByID = {}
    pathIDs = mapState.getPathIDs()
    for pathID in pathIDs:
        localSkeletons[pathID] = mapState.localLeaf2LeafPathJunctions[pathID]["skeletonGraph"]
        controlPoses[pathID] = mapState.pathClasses[pathID]["controlPose"]
        junctionPoses[pathID] = mapState.pathClasses[pathID]["localJunctionPose"]
        tipPoints[pathID] = mapState.pathClasses[pathID]["tipPoint_L"]
        localPathSegsByID[pathID] = mapState.localLeaf2LeafPathJunctions[pathID]["localSegments"]
        localTermsByID[pathID] = mapState.localLeaf2LeafPathJunctions[pathID]["leafTerms"]
        # mapState.localTerms[pathID] = mapState.localLeaf2LeafPathJunctions[pathID]["leafTerms"]
        # mapState.localSegments[pathID] = mapState.localLeaf2LeafPathJunctions[pathID]["localSegments"]

    parentPathIDs = mapState.getParentHash()

    # construct the joint control pose problem sets
    jointBranchJobs = []
    for controlSet in jointComboControlSets:
        # values are overwritten by controlSet
        thisControlPoses = deepcopy(controlPoses)
        thisArcDists = {}

        for k in range(len(controlSet)):
            arcDist = controlSet[k][0]
            cPose = controlSet[k][1]

            pathID = branchPathIDs[k]
            thisControlPoses[pathID] = cPose
            thisArcDists[pathID] = arcDist

        # mapState.localLandmarks
        jointBranchJobs.append(
            (
                localPathSegsByID,
                localTermsByID,
                mapState.localPaths,
                localSkeletons,
                thisControlPoses,
                tipPoints,
                junctionPoses,
                mapState.localLandmarks,
                parentPathIDs,
                thisArcDists,
                len(mapState.nodePoses) - 1,
                mapState.hypothesisID,
            )
        )
        # jointBranchJobs.append((localPathSegsByID, localTermsByID,
        # mapState.controlCurves, localSkeletons, thisControlPoses, tipPoints,
        # junctionPoses, mapState.localLandmarks, parentPathIDs, thisArcDists,
        # len(mapState.nodePoses)-1, mapState.hypothesisID ))

    logger.debug("%s %s", len(jointBranchJobs), "total branch jobs")
    jointResults = batchJointBranch(jointBranchJobs)

    """
		results indexed by shoot ID

		branchResult["branchPathIDs"]
		branchResult["arcDists"]
		branchResult["controlSet"]
		branchResult["matchCounts"]
		branchResult["costSum"]
		branchResult["branchPoses_L"]
		branchResult["splices_G"]
		branchResult["trimmedPaths"]
		branchResult["longestPaths"]


		#mapState.branchControlPoses
		#mapState.branchArcDists
		#mapState.jointBranchEvaluations
		#mapState.branchArcDists[pathID].append(currDist)
		#mapState.branchControlPoses[pathID][currDist] = controlPose_P

		"""

    # get the maximum value for each of our features
    mapState.maxCost = -1e100
    mapState.maxMatchCount = -1000
    mapState.maxLandmarkCost = -1e100
    for k in range(len(jointResults)):
        branchResult = jointResults[k]

        totalMatchCount = branchResult["totalMatchCount"]
        totalCost = branchResult["totalCost"]
        landmarkCost = branchResult["landmarkCost"]

        if landmarkCost > mapState.maxLandmarkCost:
            mapState.maxLandmarkCost = landmarkCost

        if totalCost > mapState.maxCost:
            mapState.maxCost = totalCost

        if totalMatchCount > mapState.maxMatchCount:
            mapState.maxMatchCount = totalMatchCount

    # add slight value so that maximum normalized landmark cost is greater than zero
    mapState.maxLandmarkCost += 0.1

    for k in range(len(jointResults)):
        branchResult = jointResults[k]

        totalMatchCount = branchResult["totalMatchCount"]
        totalCost = branchResult["totalCost"]
        landmarkCost = branchResult["landmarkCost"]

        # compute normalized cost and match count
        if mapState.maxMatchCount > 0:
            normMatchCount = float(totalMatchCount) / float(mapState.maxMatchCount)
        else:
            normMatchCount = 1.0

        if mapState.maxMatchCount > 0:
            normCost = totalCost / mapState.maxCost
        else:
            normCost = 1.0

        if mapState.maxLandmarkCost > 0:
            normLandmark = (mapState.maxLandmarkCost - landmarkCost) / mapState.maxLandmarkCost
        else:
            normLandmark = 1.0

        # multiply the overlap with the landmark utility
        normLandmark *= normMatchCount

        # if branch is not diverging, then zero the landmark utility since we use
        # this for evaluation
        if mapState.maxMatchCount <= 0:
            normLandmark = 0.0

        branchResult["normMatchCount"] = normMatchCount
        branchResult["normCost"] = normCost
        branchResult["normLandmark"] = normLandmark

        # build indexing tuple
        arcDists = branchResult["arcDists"]
        arcList = []
        for pathID in branchPathIDs:
            arcList.append(arcDists[pathID])

        arcTuple = tuple(arcList)

        mapState.jointBranchEvaluations[arcTuple] = branchResult

    if True:
        parentPathIDs = mapState.getParentHash()

        if run_output.plots:
            pylab.clf()

            for arcTuple, branchResult in mapState.jointBranchEvaluations.items():
                # modJuncPose = result["modJuncPose"]
                # modControlPose = result["modControlPose"]

                controlPoses_L = branchResult["controlSet"]
                controlPoses_G = computeGlobalControlPoses(controlPoses_L, parentPathIDs)

                branchPoses_L = branchResult["branchPoses_L"]

                allSplices = []
                splices_G = branchResult["splices_G"]
                allSplices = splices_G
                # for pathID in branchPathIDs:
                # 	allSplices += splices_G[pathID]

                for path in allSplices:
                    xP = []
                    yP = []
                    for p in path:
                        xP.append(p[0])
                        yP.append(p[1])

                    pylab.plot(xP, yP, color="k", zorder=9, alpha=0.10)

                # for k,path in mapState.trimmedPaths.iteritems():
                # 	xP = []
                # 	yP = []
                # 	for p in path:
                # 		xP.append(p[0])
                # 		yP.append(p[1])

                # 	pylab.plot(xP,yP, color = mapState.colors[k], linewidth=4)

                xC = []
                yC = []
                xB = []
                yB = []
                for pathID in branchPathIDs:
                    controlPose_G = controlPoses_G[pathID]
                    currFrame = Pose(controlPose_G)

                    xC.append(controlPose_G[0])
                    yC.append(controlPose_G[1])

                    branchPose_L = branchPoses_L[pathID]
                    branchPose_G = currFrame.convertLocalOffsetToGlobal(branchPose_L)

                    xB.append(branchPose_G[0])
                    yB.append(branchPose_G[1])

                pylab.scatter(xB, yB, color="y", zorder=8)
                pylab.scatter(xC, yC, color="k", zorder=8)

                """

				pathID = result["pathID"]
				matchCount = result["matchCount"]
				lastCost = result["lastCost"]
				probVal = result["initProb"]
				junctionDetails = mapState.localLeaf2LeafPathJunctions[pathID]
				localPathSegs = junctionDetails["localSegments"]

				xP = []
				yP = []
				termPaths = result["termPaths"]
				for p1, p2 in termPaths:
					xP.append(p1[0])
					yP.append(p1[1])
					xP.append(p2[0])
					yP.append(p2[1])
				pylab.scatter(xP, yP, color='r', zorder=8)


				offsetOrigin1 = Pose(modControlPose)

				for k in range(len(localPathSegs)):
					localSeg = localPathSegs[k]
					xP1 = []
					yP1 = []
					for p in localSeg:
						p1 = offsetOrigin1.convertLocalOffsetToGlobal(p)
						xP1.append(p1[0])
						yP1.append(p1[1])

					#pylab.plot(xP1,yP1,color='k', zorder=9, alpha=0.5)
					#if maxCost > 0:
					if maxMatchCount > 0:
						#pylab.plot(xP1,yP1,color='k', zorder=9, alpha=probVal/maxProb)
						#pylab.plot(xP1,yP1,color='k', zorder=9, alpha=lastCost/maxCost)
						pylab.plot(xP1,yP1,color='k', zorder=9, alpha=float(matchCount)/float(maxMatchCount))
					else:
						pylab.plot(xP1,yP1,color='k', zorder=9, alpha=0.10)
				"""

            pylab.title("nodeID: %d hyp: %d" % (len(mapState.nodePoses), mapState.hypothesisID))
            pylab.savefig(
                "all_branch_plot_%04u_%02u_%04u.png"
                % (len(mapState.nodePoses), mapState.hypothesisID, mapState.tempCount)
            )
        mapState.tempCount += 1


@logFunction
def checkUniqueBranch2(mapState, parentPathID, nodeID1, depAngle, depPoint):

    logger.debug(
        "%s %s %s %s %s %s %s %s %s",
        "checkUniqueBranch(",
        parentPathID,
        ",",
        nodeID1,
        ",",
        depAngle,
        ",",
        depPoint,
        ")",
    )

    # foreTerm1 = frontInterior1 and frontExist1
    # foreTerm2 = frontInterior2 and frontExist2

    if depPoint == 0:
        logger.debug("%s %s %s", "REJECT, no departure point!", nodeID1, depPoint)
        return False, -1

    # check cartesian distance to similar junction points from parent path

    # BEING MORE PERMISSIVE IN CREATING NEW BRANCHES BECAUSE WE CAN MERGE LATER

    # cartesian distance

    # 60 degree threshold
    # ANG_THRESH = 0.523 # pi/6
    pi / 8

    # maximum distance to the parent terminal point before creating a junction point
    # TERM_THRESH = 0.8

    pathIDs = mapState.getPathIDs()

    # enforce too many neighbors constraint
    neighborCount = 0

    for pathID in pathIDs:
        if pathID != 0:
            junctionPoint = mapState.getGlobalJunctionPose(pathID)
            neighDist = sqrt(
                (depPoint[0] - junctionPoint[0]) ** 2 + (depPoint[1] - junctionPoint[1]) ** 2
            )

            if neighDist < JOINT_DIST:
                neighborCount += 1

    if neighborCount >= 2:
        logger.debug("%s %s %s %s", "REJECT, too many neighbors", nodeID1, neighborCount, depPoint)
        return False, parentPathID

    # check over all spatial landmarks to determine if we are close to a junction

    controlPoses_L = {}
    for pathID in pathIDs:
        controlPoses_L[pathID] = mapState.pathClasses[pathID]["controlPose"]

    parentPathIDs = mapState.getParentHash()
    controlPoses_G = computeGlobalControlPoses(controlPoses_L, parentPathIDs)

    minLandmark = None
    minLandDist = 1e100

    for pathID in pathIDs:
        currFrame = Pose(controlPoses_G[pathID])
        for point_L, _pointThresh, _pointName in mapState.localLandmarks[pathID]:
            point_G = currFrame.convertLocalToGlobal(point_L)
            landmarkDist = sqrt((depPoint[0] - point_G[0]) ** 2 + (depPoint[1] - point_G[1]) ** 2)

            if landmarkDist < minLandDist:
                minLandDist = landmarkDist
                minLandmark = point_G

    # if minLandDist >= 0.5:
    if minLandDist >= 1.0:
        logger.debug(
            "%s %s %s %s %s %s",
            "REJECT, proposed branch point is not close enough to a spatial landmark",
            nodeID1,
            minLandDist,
            minLandmark,
            neighborCount,
            depPoint,
        )
        return False, parentPathID

    # sF0 = mapState.poseData.spatialFeatures[nodeID1][0]
    # if sF0["bloomPoint"] == None and sF0["archPoint"] == None and
    # sF0["inflectionPoint"] == None:
    # print "REJECT, diverging pose has no spatial landmark feature", nodeID1, pathID,
    # neighborCount, depPoint
    # 	return False, parentPathID

    return True, -1


@logFunction
def determineBranchPair2(
    mapState,
    nodeID1,
    nodeID2,
    frontExist1,
    frontExist2,
    frontInterior1,
    frontInterior2,
    depAngle1,
    depAngle2,
    depPoint1,
    depPoint2,
    dirFlag,
    isUnique1,
    isUnique2,
    shootIDs,
):
    """
    1)	both nodes departing
            - are same departure  ( equal departing angle and are on top of each other)  1 new path
            - are different departures ( different departing angle and are not necessarily on top of each other) 2 new paths

    2) neither node is departing
            - are on same path

    3) one node is departing only
            - is only one departure ( other node has no departure, or has external departure but not same angle )
            - is a false departure	( falseness happens if bad map data, ignore )
            - are both departing ( should have at least external departure on both, compare departure angle )

    Now, we have the departing angles, but we need to compare them with each other.

    dirFlag specifies which node we want to check branches on.	We do not want to branch with the anchored end of a probe sweep
    """

    logger.debug(
        "%s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s",
        mapState.hypothesisID,
        "determineBranchPair(",
        nodeID1,
        ",",
        nodeID2,
        ",",
        frontExist1,
        ",",
        frontExist2,
        ",",
        frontInterior1,
        ",",
        frontInterior2,
        ",",
        depAngle1,
        ",",
        depAngle2,
        ",",
        depPoint1,
        ",",
        depPoint2,
        ",",
        dirFlag,
        ",",
        isUnique1,
        ",",
        isUnique2,
        ",",
        ",",
        shootIDs,
        ")",
    )

    mapState.shootIDs = shootIDs

    # depAngle1, depAngle2, frontInterior1, frontExist1, frontInterior2, frontExist2,
    # depPoint1, depPoint2 , isUnique1, isUnique2

    foreTerm1 = frontInterior1 and frontExist1
    foreTerm2 = frontInterior2 and frontExist2

    frontAngDiff = diffAngle(depAngle1, depAngle2)

    # 60 degree threshold
    ANG_THRESH = 1.047

    pathBranchIDs = [None, None]

    if foreTerm1 and foreTerm2:
        # both departing case: check if same or different
        if fabs(frontAngDiff) < ANG_THRESH:
            # are on top of each other and are branching to the same path
            if isUnique1 and isUnique2:
                branchNodeID = nodeID1
                globalJunctionPoint = depPoint1
                depAng = depAngle1
                junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])

                newPathID = addPath(
                    mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                )

                pathBranchIDs[0] = newPathID
                pathBranchIDs[1] = newPathID

                logger.debug("foreA")

            if isUnique1 and not isUnique2:
                if dirFlag == 0:
                    # foreTerm1 has unique departure
                    branchNodeID = nodeID1
                    globalJunctionPoint = depPoint1
                    depAng = depAngle1
                    junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                    poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                    newPathID = addPath(
                        mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                    )

                    pathBranchIDs[0] = newPathID

            if not isUnique1 and isUnique2:
                if dirFlag == 1:
                    # foreTerm2 has unique departure
                    branchNodeID = nodeID2
                    globalJunctionPoint = depPoint2
                    depAng = depAngle2
                    junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                    poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                    newPathID = addPath(
                        mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                    )

                    pathBranchIDs[1] = newPathID

        else:
            # these are branching to separate new paths

            if isUnique1 and isUnique2:
                if dirFlag == 0:
                    branchNodeID = nodeID1
                    globalJunctionPoint = depPoint1
                    depAng = depAngle1
                    junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                    poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                    newPathID1 = addPath(
                        mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                    )

                    pathBranchIDs[0] = newPathID1

                if dirFlag == 1:
                    branchNodeID = nodeID2
                    globalJunctionPoint = depPoint2
                    depAng = depAngle2
                    junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                    poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                    newPathID2 = addPath(
                        mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                    )

                    pathBranchIDs[1] = newPathID2

                logger.debug("foreB")

            if isUnique1 and not isUnique2:
                if dirFlag == 0:
                    # foreTerm1 has unique departure
                    branchNodeID = nodeID1
                    globalJunctionPoint = depPoint1
                    depAng = depAngle1
                    junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                    poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                    newPathID = addPath(
                        mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                    )

                    pathBranchIDs[0] = newPathID

            if not isUnique1 and isUnique2:
                if dirFlag == 1:
                    # foreTerm2 has unique departure
                    branchNodeID = nodeID2
                    globalJunctionPoint = depPoint2
                    depAng = depAngle2
                    junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                    poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                    newPathID = addPath(
                        mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                    )

                    pathBranchIDs[1] = newPathID

    elif foreTerm1 and not foreTerm2:
        if isUnique1:
            if frontExist2 and fabs(frontAngDiff) < ANG_THRESH:
                # both have same departure
                branchNodeID = nodeID1
                globalJunctionPoint = depPoint1
                depAng = depAngle1
                junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                newPathID = addPath(
                    mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                )

                pathBranchIDs[0] = newPathID
                pathBranchIDs[1] = newPathID

                logger.debug("foreC")

            else:
                if dirFlag == 0:
                    # foreTerm1 has unique departure
                    branchNodeID = nodeID1
                    globalJunctionPoint = depPoint1
                    depAng = depAngle1
                    junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                    poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                    newPathID = addPath(
                        mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                    )

                    pathBranchIDs[0] = newPathID

                logger.debug("foreD")

    elif foreTerm2 and not foreTerm1:
        if isUnique2:
            if frontExist1 and fabs(frontAngDiff) < ANG_THRESH:
                # both have same departure
                branchNodeID = nodeID2
                globalJunctionPoint = depPoint2
                depAng = depAngle2
                junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                newPathID = addPath(
                    mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                )
                logger.debug("foreE")

                pathBranchIDs[0] = newPathID
                pathBranchIDs[1] = newPathID

            else:
                if dirFlag == 1:
                    # foreTerm2 has unique departure
                    branchNodeID = nodeID2
                    globalJunctionPoint = depPoint2
                    depAng = depAngle2
                    junctionAug = [globalJunctionPoint[0], globalJunctionPoint[1], depAng]

                    poseOrigin = Pose(mapState.nodeRawPoses[branchNodeID])
                    newPathID = addPath(
                        mapState, branchNodeID, poseOrigin.convertGlobalPoseToLocal(junctionAug)
                    )

                    pathBranchIDs[1] = newPathID

                logger.debug("foreF")

    # return isBranch, pathBranchIDs, isNew, mapState.shootIDs

    return mapState.shootIDs, pathBranchIDs
