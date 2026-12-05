"""Pose particle filter over a map hypothesis: initialization, displacement, localization,
the maximum-likelihood particle and its plot (moved from MapState methods; each takes the
MapState as ``mapState``)."""

import logging
import random
import time
from copy import copy, deepcopy
from itertools import product
from math import fabs, floor, pi, sqrt
from operator import itemgetter

import pylab

from darkmapper import output as run_output
from darkmapper.estimation.particle_filter import Particle, batchLocalizeParticle

# from MapProcess import selectLocalCommonOrigin, selectCommonOrigin
from darkmapper.estimation.particle_filter import batchDisplaceParticles as batchDisplaceJobs
from darkmapper.mapping.constants import JOINT_DIST
from darkmapper.mapping.functions import diffAngle, logFunction
from darkmapper.mapping.landmarks import computeConsistency, getNodeLandmark, nodeToGlobalLandmarks
from darkmapper.mapping.legacy_pose import Pose
from darkmapper.mapping.skeleton_paths import computeGlobalControlPoses
from darkmapper.mapping.splices import orientPathLean
from darkmapper.mapping.spline_fit import SplineFit

logger = logging.getLogger(__name__)


@logFunction
def initializePoseParticles(mapState):

    pose0 = mapState.getNodePose(0)
    pose1 = mapState.getNodePose(1)

    path0 = deepcopy(mapState.paths[0])

    termPoint = mapState.rootPoint

    termDist0 = sqrt((path0[0][0] - termPoint[0]) ** 2 + (path0[0][1] - termPoint[1]) ** 2)
    termDistN = sqrt((path0[-1][0] - termPoint[0]) ** 2 + (path0[-1][1] - termPoint[1]) ** 2)

    if termDist0 > termDistN:
        path0.reverse()

    pathSpline = SplineFit(path0, smooth=0.1)

    minDist0, newU0, newP0 = pathSpline.findClosestPoint(pose0)
    minDist1, newU1, newP1 = pathSpline.findClosestPoint(pose1)

    dist0 = pathSpline.dist_u(newU0)
    dist1 = pathSpline.dist_u(newU1)

    # newAng0 = pathSpline.angle_u(newU0)
    # newAng1 = pathSpline.angle_u(newU1)
    newAng0 = pose0[2]
    newAng1 = pose1[2]

    totalLen = pathSpline.length()

    pathID = 0
    avgDist = (dist0 + dist1) / 2.0

    numParticles = mapState.poseParticles["numParticles"]
    initDist2 = []

    # create the initial particle distibution
    while len(initDist2) < numParticles:
        hypDist = random.gauss(avgDist, 0.5)

        if hypDist > 0.0 and hypDist <= totalLen:
            hypPoint = pathSpline.getPointOfDist(hypDist)
            hypPose0 = copy(hypPoint)
            hypPose0[2] = newAng0
            hypPose1 = copy(hypPoint)
            hypPose1[2] = newAng1

            particleObj = Particle(hypPose0, hypPose1, pathID, hypDist, 0.0, mapState.hypothesisID)
            particleObj.spliceCurve = deepcopy(mapState.paths[0])
            particleObj.addNode(0, 0, hypPose0)
            particleObj.addNode(1, 0, hypPose1)
            initDist2.append(particleObj)

    mapState.poseParticles["snapshots2"][0] = initDist2


@logFunction
def updateMaxParticle(mapState, maxIndex):

    logger.debug("%s %s %s", "updateMaxParticle(", maxIndex, ")")

    particleDist2 = mapState.poseParticles["snapshots2"][0]
    maxParticle = particleDist2[maxIndex]
    allPathIDs = mapState.getPathIDs()
    parentPathIDs = mapState.getParentHash()

    for pathID in allPathIDs:
        allNodes = mapState.pathClasses[pathID]["nodeSet"]
        for nodeID in allNodes:
            newPose = maxParticle.junctionData[pathID]["localNodePoses"][nodeID]
            mapState.pathClasses[pathID]["localNodePoses"][nodeID] = newPose

    # change to the maximum likelihood branch position as well

    # maximum likelihood pose particle
    maxParticle = particleDist2[maxIndex]
    partBranchTupleIndex = maxParticle.maxLikelihoodBranch

    branchPathIDs = deepcopy(allPathIDs)
    branchPathIDs.remove(0)
    branchPathIDs.sort()

    if partBranchTupleIndex is not None:
        branchResult = mapState.jointBranchEvaluations[partBranchTupleIndex]
    else:
        branchResult = None

    for k in range(len(branchPathIDs)):
        pathID = branchPathIDs[k]

        if partBranchTupleIndex is not None:
            # maximum likelihood branch point within maximum likelihood pose particle
            # update of canonical branch point from maximum likelihood branch point
            arcDist = partBranchTupleIndex[k]
            controlPose_P = mapState.branchControlPoses[pathID][arcDist]

            origControlPose = copy(mapState.pathClasses[pathID]["controlPose"])
            logger.debug(
                "%s %s %s %s %s %s",
                "changing path",
                pathID,
                "control position from",
                origControlPose,
                "to",
                controlPose_P,
            )

            mapState.pathClasses[pathID]["controlPose"] = controlPose_P

            branchPose_L = branchResult["branchPoses_L"][pathID]
            tipPoint_L = branchResult["tipPoints_L"][pathID]

            logger.debug(
                "%s %s %s %s", "updating local tip point", mapState.hypothesisID, pathID, tipPoint_L
            )

            # FIXME:  was recycling the angle, but now we are regenerating it
            mapState.setLocalJunctionPose(pathID, branchPose_L)
            mapState.setLocalTipPoint(pathID, tipPoint_L)

    # update the recent nodes if we are displaced

    # update the visible nodes, mapState.nodePoses
    controlPoses = deepcopy(mapState.getControlPoses())
    globalControlPoses = computeGlobalControlPoses(controlPoses, parentPathIDs)

    for pathID in allPathIDs:
        allNodes = mapState.pathClasses[pathID]["nodeSet"]

        logger.debug(
            "%s %s %s",
            "local to global controlPose:",
            controlPoses[pathID],
            globalControlPoses[pathID],
        )

        for nodeID in allNodes:
            shootControlPose_G = globalControlPoses[pathID]
            currFrame_G = Pose(shootControlPose_G)

            newPose_C = mapState.pathClasses[pathID]["localNodePoses"][nodeID]

            nodePose_G = currFrame_G.convertLocalOffsetToGlobal(newPose_C)

            # get the relationship between current gpac and raw poses
            oldGPACPose = mapState.getNodePose(nodeID)
            gpacProfile = Pose(oldGPACPose)
            localOffset = gpacProfile.convertGlobalPoseToLocal(mapState.nodeRawPoses[nodeID])

            # go back and convert this from GPAC pose to estPose
            newProfile = Pose(nodePose_G)
            newEstPose = newProfile.convertLocalOffsetToGlobal(localOffset)
            mapState.nodeRawPoses[nodeID] = newEstPose

            mapState.nodePoses[nodeID] = nodePose_G


@logFunction
def batchDisplaceParticles(mapState, nodeID0, nodeID1):

    batchJobs = []
    mapState.getPathIDs()
    parentPathIDs = mapState.getParentHash()

    controlPoses = deepcopy(mapState.getControlPoses())
    computeGlobalControlPoses(controlPoses, parentPathIDs)

    # collect landmarks that we can localize against
    candLandmarks_G = nodeToGlobalLandmarks(
        mapState.getControlPoses(),
        mapState.getPathIDs(),
        mapState.getParentHash(),
        mapState.nodeLandmarks,
        mapState.pathClasses,
        exemptNodes=[nodeID0, nodeID1],
    )

    targetNodeLandmarks_N = {nodeID0: None, nodeID1: None}
    targetNodeLandmarks_N[nodeID0] = getNodeLandmark(nodeID0, mapState.poseData)
    targetNodeLandmarks_N[nodeID1] = getNodeLandmark(nodeID1, mapState.poseData)

    particleDist2 = mapState.poseParticles["snapshots2"][0]
    for particleIndex in range(len(particleDist2)):
        part = particleDist2[particleIndex]

        hypPose0 = part.pose0
        hypPose1 = part.pose1
        prevPose0 = part.prevPose0
        prevPose1 = part.prevPose1

        # this is a candidate replacement support curve
        # currSplice0 = part.spliceCurve

        staticSplicedPaths0 = []
        staticSplicedPaths1 = []
        sPaths0 = mapState.getAllSplices2()
        sPaths1 = mapState.getAllSplices2()
        for sPath in sPaths0:
            staticSplicedPaths0.append(sPath["skelPath"])
        for sPath in sPaths1:
            staticSplicedPaths1.append(sPath["skelPath"])
        # staticSplicedPaths0, spliceTerms0, staticSplicePathIDs0 =
        # mapState.getSplicesByNearJunction2(hypPose0)
        # staticSplicedPaths1, spliceTerms1, staticSplicePathIDs1 =
        # mapState.getSplicesByNearJunction2(hypPose1)

        # batchJobs.append([mapState.poseData, part, particleIndex, nodeID1,
        # prevPose0, prevPose1, hypPose0, hypPose1, [], staticSplicedPaths0,
        # staticSplicedPaths1, candLandmarks_G, targetNodeLandmarks_N])
        batchJobs.append(
            [
                mapState.poseData,
                part,
                particleIndex,
                nodeID1,
                prevPose0,
                prevPose1,
                hypPose0,
                hypPose1,
                [],
                staticSplicedPaths0,
                [],
                candLandmarks_G,
                targetNodeLandmarks_N,
            ]
        )

    logger.debug("%s %s", len(batchJobs), "total displacement jobs")
    results = batchDisplaceJobs(batchJobs)

    for result in results:
        particleIndex = result[0]
        part = particleDist2[particleIndex]
        part.pose0 = result[1]
        part.pose1 = result[2]

        part.displacePose(result[1], result[2])

        part.displaceProb0 = result[3]
        part.displaceProb1 = result[4]

    # targetNodeLandmarks_N[nodeID0] = getNodeLandmark(nodeID0, mapState.poseData)
    # targetNodeLandmarks_N[nodeID1] = getNodeLandmark(nodeID1, mapState.poseData)

    # evaluate the landmark consistency to select the max hypothesis
    landmarkPoint0_N = targetNodeLandmarks_N[nodeID0]
    landmarkPoint1_N = targetNodeLandmarks_N[nodeID1]

    minSum = 1e100
    maxLandmarkSum = 0.0

    if landmarkPoint0_N is not None or landmarkPoint1_N is not None:
        for partIndex in range(len(particleDist2)):
            part = particleDist2[partIndex]

            currLandmarks = deepcopy(candLandmarks_G)

            currPose0 = part.pose0
            currPose1 = part.pose1

            poseFrame0_G = Pose(currPose0)
            poseFrame1_G = Pose(currPose1)

            if landmarkPoint0_N is not None:
                landmarkPoint0_G = (
                    poseFrame0_G.convertLocalToGlobal(landmarkPoint0_N[0]),
                    landmarkPoint0_N[1],
                    landmarkPoint0_N[2],
                )
                currLandmarks.append(landmarkPoint0_G)

                logger.debug("%s %s", "landmark0:", landmarkPoint0_G)

            if landmarkPoint1_N is not None:
                landmarkPoint1_G = (
                    poseFrame1_G.convertLocalToGlobal(landmarkPoint1_N[0]),
                    landmarkPoint1_N[1],
                    landmarkPoint1_N[2],
                )
                currLandmarks.append(landmarkPoint1_G)

                logger.debug("%s %s", "landmark1:", landmarkPoint1_G)

            currSum = computeConsistency(currLandmarks)

            part.landmarkSum = currSum

            logger.debug("%s %s %s", "poseSum:", partIndex, currSum)

            if currSum < minSum:
                minSum = currSum

            if currSum > maxLandmarkSum:
                maxLandmarkSum = currSum

    maxProb = 0.0
    maxPart = 0

    for partIndex in range(len(particleDist2)):
        part = particleDist2[partIndex]
        currProb0 = part.displaceProb0

        poseLandmarkSum = part.landmarkSum

        # check to avoid divide by zero
        if maxLandmarkSum > 0.0:
            if maxLandmarkSum > poseLandmarkSum:
                newProb0 = currProb0 * ((maxLandmarkSum - poseLandmarkSum) / maxLandmarkSum)
                # newProb0 = (maxLandmarkSum-poseLandmarkSum)/maxLandmarkSum
            else:
                # maximum landmark cost, means utility is zeroed
                newProb0 = 0.0
        else:
            newProb0 = currProb0

        if newProb0 > maxProb:
            maxProb = newProb0
            maxPart = partIndex

    # print "setting max particle:", minPartIndex
    logger.debug("%s %s %s", "setting max particle:", maxPart, maxProb)

    # mapState.currMaxIndex = minPartIndex
    mapState.currMaxIndex = maxPart

    # change to the maximum likelihood branch position as well
    # updateMaxParticle(mapState, mapState.currMaxIndex)
    mapState.setNodePose(nodeID0, deepcopy(particleDist2[mapState.currMaxIndex].pose0))
    mapState.setNodePose(nodeID1, deepcopy(particleDist2[mapState.currMaxIndex].pose1))


def localizePoseParticles(mapState, nodeID0, nodeID1):

    # cProfile.run('runTest(probe)', 'test_prof')

    poseData = mapState.poseData

    # smoothed and vectored root path

    staticSplicedPaths = []
    sPaths0 = mapState.getAllSplices2()
    for sPath in sPaths0:
        staticSplicedPaths.append(sPath["skelPath"])

    mapState.isNoLocalize = False
    mapState.resetBranches()

    updateCount = mapState.poseParticles["updateCount"]
    particleDist2 = mapState.poseParticles["snapshots2"][0]

    mapState.getNodePose(nodeID0)

    pathIDs = mapState.getPathIDs()

    medial0 = poseData.medialAxes[nodeID0]
    medial1 = poseData.medialAxes[nodeID1]

    if nodeID0 - 2 >= 0:
        prevMedial0 = poseData.medialAxes[nodeID0 - 2]
        prevMedial1 = poseData.medialAxes[nodeID1 - 2]
        prevMedialSpline0 = SplineFit(prevMedial0, smooth=0.1)
        prevMedialSpline1 = SplineFit(prevMedial1, smooth=0.1)
        prevMedial0_vec = prevMedialSpline0.getUniformSamples()
        prevMedial1_vec = prevMedialSpline1.getUniformSamples()
    else:
        prevMedial0 = None
        prevMedial1 = None
        prevMedial0_vec = None
        prevMedial1_vec = None

    medialSpline0 = SplineFit(medial0, smooth=0.1)
    medialSpline1 = SplineFit(medial1, smooth=0.1)
    minMedialDist0, oldMedialU0, oldMedialP0 = medialSpline0.findClosestPoint([0.0, 0.0, 0.0])
    minMedialDist1, oldMedialU1, oldMedialP1 = medialSpline1.findClosestPoint([0.0, 0.0, 0.0])

    medial0_vec = medialSpline0.getUniformSamples()
    medial1_vec = medialSpline1.getUniformSamples()

    # FIXME:  convert particle to control matrix and switch to local controls

    """
		1.  First, for given pose, compute distance to each junction point for each branch point distribution
		2.  if branch point of shoot is beyond threshold distance, only include the most likely shoot point, all others same
		3.  For each branch point for each shoot, compute all possible combinations
		4.  Each combination is a problem set



		"""

    """
		probSets = []
		for particleIndex in range(len(particleDist2)):
			part = particleDist2[particleIndex]
			hypPose0 = part.pose0
			pathIDs = mapState.getPathIDs()

			branchDists = {}

			for pathID in pathIDs:
				if pathID != 0:

					globJuncPose = part.junctionData[pathID]["globalJunctionPose"]
					controlPose_L = part.junctionData[pathID]["controlPose"]

					branchPose_L = part.junctionData[pathID]["localJunctionPose"]

					dist1 = sqrt((globJuncPose[0]-hypPose0[0])**2 + (globJuncPose[1]-hypPose0[1])**2)

					branchDists[pathID] = dist1

					if dist1 < 3.0:
						probSets.append((pathID, branchPose_L, controlPose_L))
		"""

    if True:
        jointComboControlSets = []
        pathSplines = {}
        allPathIDs = mapState.getPathIDs()
        parentPathIDs = mapState.getParentHash()

        for pathID in allPathIDs:
            # pathSpline = SplineFit(mapState.localPaths[pathID])
            pathSpline = SplineFit(mapState.controlCurves[pathID])
            pathSplines[pathID] = pathSpline

        branchPathIDs = deepcopy(allPathIDs)
        branchPathIDs.remove(0)
        branchPathIDs.sort()

        for particleIndex in range(len(particleDist2)):
            part = particleDist2[particleIndex]
            # part.maxLikelihoodBranch = None
            hypPose0 = part.pose0

            origBranchDists = {}
            origBranchControls = {}
            origBranchArcDists = {}

            for pathID in branchPathIDs:
                parentID = parentPathIDs[pathID]
                pathSpline = pathSplines[parentID]

                # this is the point where the control pose gets
                # erroneously moved back onto the longest path
                controlPose = part.junctionData[pathID]["controlPose"]
                minDist, controlUVal, newControlPose = pathSpline.findClosestPoint(controlPose)
                arcDist = pathSpline.dist_u(controlUVal)

                globJuncPose = part.junctionData[pathID]["globalJunctionPose"]
                dist1 = sqrt(
                    (globJuncPose[0] - hypPose0[0]) ** 2 + (globJuncPose[1] - hypPose0[1]) ** 2
                )

                origBranchDists[pathID] = dist1
                origBranchControls[pathID] = controlPose
                origBranchArcDists[pathID] = arcDist

            newBranchArcDists = {}
            newBranchControls = {}
            newBranchComboControls = {}

            if len(branchPathIDs) > 0:
                # mapState.branchControlPoses = {}
                # mapState.branchArcDists = {}

                # bin the arc distances, and then compute discrete problem set
                for pathID in branchPathIDs:
                    minArcDiff = 1e100
                    minIndex = 0

                    origArcDist = origBranchArcDists[pathID]

                    for k in range(len(mapState.branchArcDists[pathID])):
                        currArcDist = mapState.branchArcDists[pathID][k]

                        diff = abs(currArcDist - origArcDist)

                        if diff < minArcDiff:
                            minArcDiff = diff
                            minIndex = k

                    # determine the range of values for this particular branch
                    newArcDist = mapState.branchArcDists[pathID][minIndex]
                    if origBranchDists[pathID] < JOINT_DIST:
                        if minIndex < 2:
                            minIndex = 2

                        if minIndex > len(mapState.branchArcDists[pathID]) - 3:
                            minIndex = len(mapState.branchArcDists[pathID]) - 3

                        arcList = []
                        controlList = []
                        comboList = []
                        for k in range(minIndex - 2, minIndex + 3):
                            newArcDist = mapState.branchArcDists[pathID][k]
                            arcList.append(newArcDist)
                            controlList.append(mapState.branchControlPoses[pathID][newArcDist])
                            comboList.append(
                                (newArcDist, tuple(mapState.branchControlPoses[pathID][newArcDist]))
                            )

                        newBranchArcDists[pathID] = arcList
                        newBranchControls[pathID] = controlList
                        newBranchComboControls[pathID] = comboList

                    else:
                        newBranchArcDists[pathID] = [
                            newArcDist,
                        ]
                        newBranchControls[pathID] = [
                            mapState.branchControlPoses[pathID][newArcDist],
                        ]
                        newBranchComboControls[pathID] = [
                            (newArcDist, tuple(mapState.branchControlPoses[pathID][newArcDist])),
                        ]

                argSet2 = []
                for pathID in branchPathIDs:
                    argSet2.append(newBranchComboControls[pathID])

                combIterator = product(*argSet2)
                for comb in combIterator:
                    jointComboControlSets.append(comb)

            # set the range of branches for this particular particle so we can
            # reference them later
            part.branchArcDists = newBranchArcDists
            part.branchControls = newBranchControls

    logger.debug("%s %s", "jointComboControl:", len(jointComboControlSets))
    jointComboControlSets = list(set(jointComboControlSets))
    logger.debug("%s %s", "jointComboControl:", len(jointComboControlSets))

    time1 = time.time()

    # precompute the evaluation for branches and cache result
    # each branch point is the max likelihood of each pose particle
    mapState.batchPrecomputeBranches(jointComboControlSets)

    time2 = time.time()
    logger.debug(
        "%s %s %s %s", "TIME computeJointBranch", mapState.hypothesisID, "=", time2 - time1
    )

    parentPathIDs = mapState.getParentHash()
    localizeJobs = []
    allSplicedPaths = []
    spliceCount = 0

    # collect landmarks that we can localize against for current nodes
    landmark0_N = None
    landmark1_N = None
    # landmark0_L = None
    # landmark1_L = None

    logger.debug("%s %s", "mapState.nodeLandmarks =", mapState.nodeLandmarks)

    for pathID in pathIDs:
        nodeSet = mapState.getNodes(pathID)
        for nodeID in nodeSet:
            logger.debug("%s %s %s", "pathID,nodeID", pathID, nodeID)

            mapState.nodeLandmarks[pathID][nodeID]

            nodePose_L = mapState.pathClasses[pathID]["localNodePoses"][nodeID]
            Pose(nodePose_L)

            if nodeID == nodeID0:
                landmark0_N = mapState.nodeLandmarks[pathID][nodeID]
                # if landmark0_N != None:
                # 	landmark0_L = poseFrame_L.convertLocalToGlobal(landmark0_N)

            if nodeID == nodeID1:
                landmark1_N = mapState.nodeLandmarks[pathID][nodeID]
                # if landmark1_N != None:
                # 	landmark1_L = poseFrame_L.convertLocalToGlobal(landmark1_N)

    maxTuple = None
    maxNormCost = -1e10
    for arcTuple, branchResult in mapState.jointBranchEvaluations.items():
        normLandmark = branchResult["normLandmark"]

        if normLandmark > maxNormCost:
            maxNormCost = normLandmark
            maxTuple = arcTuple

    maxSplicedPaths = []
    if maxTuple is not None:
        branchResult = mapState.jointBranchEvaluations[maxTuple]

        # branchResult = mapState.jointBranchEvaluations[arcTuple]
        totalMatchCount = branchResult["totalMatchCount"]
        normMatchCount = branchResult["normMatchCount"]
        normLandmark = branchResult["normLandmark"]

        logger.debug(
            "%s %s %s %s %s %s",
            "maxTuple:",
            maxTuple,
            normLandmark,
            maxNormCost,
            totalMatchCount,
            branchResult["landmarkCost"],
        )

        # if normLandmark > maxNormCost:
        # 	maxNormCost = normLandmark
        # 	maxTuple = arcTuple

        landmarks_G = branchResult["landmarks_G"]

        controlPoses = branchResult["controlSet"]
        controlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

        # collect landmarks that we can localize against
        candLandmarks_G = nodeToGlobalLandmarks(
            controlPoses,
            mapState.getPathIDs(),
            mapState.getParentHash(),
            mapState.nodeLandmarks,
            mapState.pathClasses,
            exemptNodes=[nodeID0, nodeID1],
        )

        splices_G = branchResult["splices_G"]
        for splice in splices_G:
            maxSplicedPaths.append((arcTuple, normLandmark, splice, None, candLandmarks_G))

    for particleIndex in range(len(particleDist2)):
        # branchArcDists = part.branchArcDists
        # branchControls = part.branchControls

        # probDist = []
        # branchPoseDist = []
        # controlPoseDist = []
        # branchSplices = []
        # for branchSamp in samples:
        # 	"""
        # 8 = initial probability value of this branch position, initialized to
        # 0.0 in this function
        # 	1 = pose of the branch point
        # 	9 = set of splices including the branch at this position
        # 	"""
        # 	probDist.append(branchSamp["initProb"])
        # 	branchPoseDist.append(branchSamp["modJuncPose"])
        # 	controlPoseDist.append(branchSamp["modControlPose"])
        # 	branchSplices.append(branchSamp["newSplices"])

        # print "initProb, modJuncPose, modControlPose:", branchSamp["initProb"],
        # branchSamp["modJuncPose"], branchSamp["modControlPose"]

        # probStr = ""
        # for probVal in probDist:
        # 	probStr += "%1.2f " % probVal

        # print mapState.hypothesisID, particleIndex, pathID, "branch probDist:", probStr

        ##mapState.poseParticles["snapshots2"][updateCount][particleIndex].junctionData[pathID] = {}
        # mapState.poseParticles["snapshots2"][0][particleIndex].junctionData[pathID]["probDist"]
        # = probDist
        # mapState.poseParticles["snapshots2"][0][particleIndex].junctionData[pathID]["branchPoseDist"]
        # = branchPoseDist
        # mapState.poseParticles["snapshots2"][0][particleIndex].junctionData[pathID]["controlPoseDist"]
        # = controlPoseDist
        # mapState.poseParticles["snapshots2"][0][particleIndex].junctionData[pathID]["branchSplices"]
        # = branchSplices

        time1 = time.time()

        part = particleDist2[particleIndex]

        hypPose0 = part.pose0
        hypPose1 = part.pose1
        prevHypPose0 = part.prevPose0
        prevHypPose1 = part.prevPose1

        thisSplicedPaths = []

        # get control set of particle's branches indexed by arc distance
        # part.branchArcDists = newBranchArcDists
        # part.branchControls = newBranchControls

        if maxTuple is not None:
            for kIndex in range(len(branchPathIDs)):
                pathID = branchPathIDs[kIndex]
                maxDist = maxTuple[kIndex]

                # compute the rails of the branch point distribution
                maxDist + mapState.DIV_LEN * floor(mapState.NUM_BRANCHES / 2.0)
                arcLow = maxDist - mapState.DIV_LEN * floor(mapState.NUM_BRANCHES / 2.0)

                # compute the sample points for the branch point distribution
                arcDists = []
                for k in range(mapState.NUM_BRANCHES):
                    newArcDist = arcLow + k * mapState.DIV_LEN
                    arcDists.append(newArcDist)

                part.branchArcDists[pathID] = arcDists

                part.junctionData[pathID]["arcDists"] = arcDists

            part.maxLikelihoodBranch = maxTuple

        # build indexing tuples for this particle
        argSet = []
        for pathID in branchPathIDs:
            argSet.append(part.branchArcDists[pathID])

        arcIndexes = []
        if len(argSet) > 0:
            combIterator = product(*argSet)
            for comb in combIterator:
                arcIndexes.append(tuple(comb))

        if maxTuple is not None:
            arcIndexes = [
                maxTuple,
            ]

        # TODO: consider single path longestPaths , including root
        # minimum 5 tuples
        for arcTuple in arcIndexes:
            logger.debug("%s %s", "arcIndex:", arcTuple)
            branchResult = mapState.jointBranchEvaluations[arcTuple]
            totalMatchCount = branchResult["totalMatchCount"]
            normMatchCount = branchResult["normMatchCount"]
            normLandmark = branchResult["normLandmark"]
            landmarks_G = branchResult["landmarks_G"]

            controlPoses = branchResult["controlSet"]
            controlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

            # collect landmarks that we can localize against
            candLandmarks_G = nodeToGlobalLandmarks(
                controlPoses,
                mapState.getPathIDs(),
                mapState.getParentHash(),
                mapState.nodeLandmarks,
                mapState.pathClasses,
                exemptNodes=[nodeID0, nodeID1],
            )

            # LANDMARK_THRESH = 1e100
            # distSum = 0.0
            # for i in range(len(landmarks_G)):
            # 	p1 = landmarks_G[i]
            # 	for j in range(i+1, len(landmarks_G)):
            # 		p2 = landmarks_G[j]
            # 		dist = sqrt((p1[0]-p2[0])**2 + (p1[1]-p2[1])**2)

            # 		if dist < LANDMARK_THRESH:
            # 			distSum += dist

            logger.debug("%s %s", len(splices_G), "splices")
            splices_G = branchResult["splices_G"]
            for splice in splices_G:
                # thisSplicedPaths.append((arcTuple,
                # normMatchCount*normLandmark, splice, None, []))
                # thisSplicedPaths.append((arcTuple,
                # normMatchCount*normLandmark, splice, None,
                # candLandmarks_G))
                thisSplicedPaths.append((arcTuple, normLandmark, splice, None, candLandmarks_G))

            # splices_G = branchResult["splices_G"]
            # for pathID in branchPathIDs:

            # 	""" 3 splices for this branch """
            # 	numSplices = len(splices_G[pathID])

            # 	for k in range(numSplices):
            # 		splice = splices_G[pathID][k]
            # 		thisSplicedPaths.append((arcTuple, normMatchCount, splice, pathID))

        # """ static splices have 1.0 probability """
        if len(thisSplicedPaths) == 0:
            controlPoses = deepcopy(mapState.getControlPoses())
            controlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

            # collect landmarks that we can localize against
            # candLandmarks_G = []
            # for pathID in pathIDs:

            # 	nodeSet = mapState.getNodes(pathID)
            # 	currFrame_L = Pose(controlPoses[pathID])

            # 	for nodeID in nodeSet:

            # 		landmarkPoint_N = mapState.nodeLandmarks[pathID][nodeID]

            # 		currFrame_G = Pose(controlPoses_G[pathID])
            # 		nodePose_L = mapState.pathClasses[pathID]["localNodePoses"][nodeID]
            # 		poseFrame_L = Pose(nodePose_L)

            # 		if landmarkPoint_N != None and nodeID != nodeID0 and nodeID != nodeID1:
            # 			landmarkPoint_L = poseFrame_L.convertLocalToGlobal(landmarkPoint_N)
            # 			landmarkPoint_G = currFrame_G.convertLocalToGlobal(landmarkPoint_L)
            # 			candLandmarks_G.append(landmarkPoint_G)

            candLandmarks_G = nodeToGlobalLandmarks(
                controlPoses,
                mapState.getPathIDs(),
                mapState.getParentHash(),
                mapState.nodeLandmarks,
                mapState.pathClasses,
                exemptNodes=[nodeID0, nodeID1],
            )

            for splice in staticSplicedPaths:
                thisSplicedPaths.append((None, 1.0, splice, None, candLandmarks_G))

        # print "particle:", particleIndex, ",",  len(thisSplicedPaths), "localize jobs"
        poseFrame = Pose(hypPose0)
        globalMedial0 = []
        medialSpline0 = SplineFit(medial0, smooth=0.1)
        medialSpline0.getUniformSamples()
        # for p in points0:
        for p in medial0_vec:
            globalMedial0.append(poseFrame.convertLocalOffsetToGlobal(p))

        poseFrame.convertLocalOffsetToGlobal(oldMedialP0)
        poseFrame.convertLocalOffsetToGlobal(oldMedialP1)

        for spliceIndex in range(len(thisSplicedPaths)):
            branchSampleIndex = thisSplicedPaths[spliceIndex][0]
            probVal = thisSplicedPaths[spliceIndex][1]
            path = thisSplicedPaths[spliceIndex][2]
            landmarks_G = thisSplicedPaths[spliceIndex][4]

            orientedPath0 = orientPathLean(path, globalMedial0)

            localizeJobs.append(
                [
                    oldMedialP0,
                    oldMedialU0,
                    0.0,
                    oldMedialP1,
                    oldMedialU1,
                    0.0,
                    branchSampleIndex,
                    spliceCount,
                    orientedPath0,
                    medial0_vec,
                    medial1_vec,
                    deepcopy(hypPose0),
                    deepcopy(hypPose1),
                    prevMedial0_vec,
                    prevMedial1_vec,
                    prevHypPose0,
                    prevHypPose1,
                    [],
                    nodeID0,
                    nodeID1,
                    particleIndex,
                    updateCount,
                    mapState.hypothesisID,
                    probVal,
                    landmarks_G,
                    landmark0_N,
                    landmark1_N,
                ]
            )

            mapState.pathPlotCount2 += 1
            spliceCount += 1

        allSplicedPaths += thisSplicedPaths

    logger.debug("%s %s", len(localizeJobs), "total localize jobs")

    time1 = time.time()

    results = batchLocalizeParticle(localizeJobs)

    time2 = time.time()

    logger.debug(
        "%s %s %s %s", "TIME batchLocalizeParticle", mapState.hypothesisID, "=", time2 - time1
    )
    logger.debug("%s %s", len(results[0]), "result arguments")

    maxLandmarkSum = 0.0
    for index in range(len(results)):
        part = results[index]
        poseLandmarkSum = part[51]
        if poseLandmarkSum > maxLandmarkSum:
            maxLandmarkSum = poseLandmarkSum

    logger.debug("%s %s", "maxLandmarkSum =", maxLandmarkSum)

    isAllReject = True
    rejectDivergence = True

    # if all rejected, try again without divergence filter
    while isAllReject:
        # set the rejection criteria
        for index in range(len(results)):
            part = results[index]

            particleID = part[0]

            utilVal = part[45]
            spliceIndex = part[47]
            branchIndex = allSplicedPaths[spliceIndex][0]
            normMatchCount = allSplicedPaths[spliceIndex][1]
            spliceCurve = allSplicedPaths[spliceIndex][2]
            # pathID = allSplicedPaths[spliceIndex][3]

            branchNormLandmarkCost = 1.0
            if branchIndex is not None:
                branchResult = mapState.jointBranchEvaluations[branchIndex]
                branchNormLandmarkCost = branchResult["normLandmark"]

            initPose0 = part[48]
            initPose1 = part[49]

            overlapSum = part[50]
            poseLandmarkSum = part[51]

            newPose0 = part[2]

            isInterior1_0 = part[9]
            isExist1_0 = part[10]
            isInterior2_0 = part[15]
            isExist2_0 = part[16]
            contigFrac_0 = part[19]
            overlapSum_0 = part[20]

            newPose1 = part[24]
            isInterior1_1 = part[31]
            isExist1_1 = part[32]
            isInterior2_1 = part[37]
            isExist2_1 = part[38]
            contigFrac_1 = part[41]
            part[42]

            isReject = False
            # divergence is prohibited
            if rejectDivergence and (
                isInterior1_0 or isInterior2_0 or isInterior1_1 or isInterior2_1
            ):
                logger.debug("reject because divergence")
                isReject = True

            # only a single extension is permitted, but not two
            if isExist1_0 and isExist2_0 or isExist1_1 and isExist2_1:
                logger.debug("reject because double extension")
                isReject = True

            # horrifically low contiguity is rejected out of hand
            if contigFrac_0 <= 0.5 or contigFrac_1 <= 0.5:
                logger.debug("reject because low contiguity")
                isReject = True

            # contiguity between current and previous pose
            if overlapSum is not None and overlapSum > 1e10:  # Py2: None > x was False
                logger.debug("reject because no overlap")
                isReject = True

            # ANG_THRESH = 2.0*pi/3.0
            ANG_THRESH = 1.0 * pi / 3.0

            # if fabs(diffAngle(initPose0[2],newPose0[2])) > 2.0*pi/3.0 or
            # fabs(diffAngle(initPose1[2],newPose1[2])) > 2.0*pi/3.0:

            if (
                fabs(diffAngle(initPose0[2], newPose0[2])) > ANG_THRESH
                or fabs(diffAngle(initPose1[2], newPose1[2])) > ANG_THRESH
            ):
                logger.debug("reject because change in pose angle is too different")
                isReject = True
            else:
                pass
                # print "localize angle diff:", particleID, initPose0[2],
                # newPose0[2], initPose1[2], newPose1[2],
                # fabs(diffAngle(initPose0[2],newPose0[2])),
                # fabs(diffAngle(initPose1[2],newPose1[2]))

            normLandmarkSum = 0.0
            normAngDiff = pi - fabs(diffAngle(initPose0[2], newPose0[2]))

            if isReject:
                # newUtilVal = -1e100
                newUtilVal = 0.0
                listCopy = list(part)
                listCopy[45] = newUtilVal
                tupleCopy = tuple(listCopy)

                preBranchProb = 0.0

                results[index] = tupleCopy
            else:
                isAllReject = False

                # check to avoid divide by zero
                if maxLandmarkSum > 0.0:
                    if maxLandmarkSum > poseLandmarkSum:
                        normLandmarkSum = (maxLandmarkSum - poseLandmarkSum) / maxLandmarkSum
                        # newProb =
                        # (pi-fabs(diffAngle(initPose0[2],newPose0[2]))
                        # ) * contigFrac_0  * normLandmarkSum
                        # newProb = contigFrac_0 * normLandmarkSum
                        newProb = normLandmarkSum
                    else:
                        # maximum landmark cost, means utility is zeroed
                        newProb = 0.0
                else:
                    # newProb =
                    # (pi-fabs(diffAngle(initPose0[2],newPose0[2])) )
                    # * contigFrac_0  * 0.0
                    newProb = contigFrac_0

                # newProb = (pi-fabs(diffAngle(initPose0[2],newPose0[2]))
                # ) * contigFrac_0 * contigFrac_0 / overlapSum_0

                # case if splice is root path
                # if normMatchCount != None:
                # 	newProb *= normMatchCount

                preBranchProb = newProb

                newProb *= branchNormLandmarkCost

                listCopy = list(part)
                listCopy[45] = newProb
                tupleCopy = tuple(listCopy)

                results[index] = tupleCopy

            logger.debug(
                "%s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s",
                "%d %d %d %d %d isReject branchProb poseProb_B poseProb %d %1.2f %1.2f %1.2f"
                % (
                    nodeID0,
                    mapState.hypothesisID,
                    particleID,
                    index,
                    spliceIndex,
                    isReject,
                    branchNormLandmarkCost,
                    results[index][45],
                    preBranchProb,
                ),
                normMatchCount,
                overlapSum,
                contigFrac_0,
                contigFrac_1,
                initPose0[2],
                newPose0[2],
                int(isExist1_0),
                int(isExist2_0),
                int(isExist1_1),
                int(isExist2_1),
                int(isInterior1_0),
                int(isInterior2_0),
                int(isInterior1_1),
                int(isInterior2_1),
                branchIndex,
                poseLandmarkSum,
                len(landmarks_G),
                normAngDiff,
            )

            # print "%d %d %d %d %d normMatchCount, newUtilVal, overlapSum:" %
            # (nodeID0, mapState.hypothesisID, particleID, index, spliceIndex),
            # normMatchCount, results[index][45], overlapSum, contigFrac_0,
            # contigFrac_1, initPose0[2], newPose0[2], int(isExist1_0),
            # int(isExist2_0), int(isExist1_1), int(isExist2_1),
            # int(isInterior1_0), int(isInterior2_0), int(isInterior1_1),
            # int(isInterior2_1), isReject, branchIndex, poseLandmarkSum,
            # len(landmarks_G), normLandmarkSum, normAngDiff,
            # branchNormLandmarkCost

        # break condition, do not accept divergence if we have already branched
        if (
            not rejectDivergence
            or mapState.isNodeBranching[nodeID0]
            or mapState.isNodeBranching[nodeID1]
        ):
            # isAllReject = False
            break

        # turn off divergence filter
        rejectDivergence = False

    # sort by pose particle index followed by utility value
    sortedResults = sorted(results, key=itemgetter(0, 45), reverse=True)

    logger.debug("particle sort")
    thisParticleID = -1
    filteredParticles = []
    probResults = {}
    for res in sortedResults:
        try:
            probResults[res[0]]
        except Exception:
            probResults[res[0]] = []

        utilVal = res[45]
        probResults[res[0]].append(utilVal)
        if res[0] != thisParticleID:
            thisParticleID = res[0]
            res[1]
            filteredParticles.append(res)

    filteredParticles.reverse()

    logger.debug("localize results:")
    for key, values in probResults.items():
        logger.debug("%s %s", key, values)

    logger.debug("%s %s", "len(filteredParticles) =", len(filteredParticles))

    newParticleDist2 = []

    logger.debug("%s %s %s %s", "particle evaluation:", nodeID0, mapState.hypothesisID, updateCount)
    for particleIndex in range(len(filteredParticles)):
        # if duplicateMatches[particleIndex] == particleIndex:

        part = filteredParticles[particleIndex]

        particleID = part[0]

        utilVal = part[45]
        spliceIndex = part[47]
        branchTupleIndex = allSplicedPaths[spliceIndex][0]
        normMatchCount = allSplicedPaths[spliceIndex][1]
        spliceCurve = allSplicedPaths[spliceIndex][2]
        # pathID = allSplicedPaths[spliceIndex][3]

        initPose0 = part[48]
        initPose1 = part[49]
        overlapSum = part[50]

        newPose0 = part[2]
        newDist0 = 0.5

        contigFrac_0 = part[19]
        overlapSum_0 = part[20]

        newPose1 = part[24]

        # probability is the contigFrac squared
        newProb = 0.0
        if utilVal > 0.0:
            newProb = utilVal
            # newProb = (pi-fabs(diffAngle(initPose0[2],newPose0[2])) ) *
            # contigFrac_0 * contigFrac_0 / overlapSum_0
            # newProb *= float(normMatchCount)/float(mapState.maxMatchCount)
            # utilVal0 = (1.0-contigFrac_0) + (isExist1_0 or isExist2_0) +
            # (1.0-contigFrac_1) + (isExist1_1 or isExist2_1)
        else:
            newProb = 0.0

        logger.debug(
            "%s %s %s %s %s %s",
            "%d %d %d %d %d normMatchCount, utilVal, newProb"
            % (nodeID0, mapState.hypothesisID, particleID, particleIndex, spliceIndex),
            normMatchCount,
            utilVal,
            newProb,
            contigFrac_0,
            overlapSum_0,
        )

        logger.debug(
            "%s %s %s %s %s %s %s %s",
            "localize angle diff:",
            particleID,
            initPose0[2],
            newPose0[2],
            initPose1[2],
            newPose1[2],
            fabs(diffAngle(initPose0[2], newPose0[2])),
            fabs(diffAngle(initPose1[2], newPose1[2])),
        )

        particleObj = particleDist2[particleIndex].copy()

        # particleObj.updatePose(pose0, pose1)
        particleObj.pose0 = newPose0
        particleObj.pose1 = newPose1
        particleObj.hypDist = newDist0
        particleObj.weightVal = newProb
        particleObj.spliceCurve = spliceCurve

        # Change branch if we are within a junction, otherwise, keep the most
        # recent branch index
        if branchTupleIndex is not None:
            # particleObj.junctionData[pathID]["maxLikelihoodBranch"] = branchIndex
            particleObj.maxLikelihoodBranch = branchTupleIndex

            # set branch points and control poses
            branchResult = mapState.jointBranchEvaluations[branchTupleIndex]
            controlSet = branchResult["controlSet"]
            branchPoses_L = branchResult["branchPoses_L"]

            controlPoses_G = computeGlobalControlPoses(controlSet, mapState.getParentHash())

            for pathID in branchPathIDs:
                branchPose_L = branchPoses_L[pathID]
                controlPose_G = controlPoses_G[pathID]
                currFrame = Pose(controlPose_G)
                branchPose_G = currFrame.convertLocalOffsetToGlobal(branchPose_L)
                particleObj.junctionData[pathID]["controlPose"] = controlSet[pathID]
                particleObj.junctionData[pathID]["localJunctionPose"] = branchPose_L
                particleObj.junctionData[pathID]["globalJunctionPose"] = branchPose_G

        # else:
        # 	particleObj.maxLikelihoodBranch = None

        newParticleDist2.append(particleObj)

    updateCount += 1
    mapState.poseParticles["updateCount"] = updateCount
    mapState.poseParticles["snapshots2"][0] = newParticleDist2
    numParticles = mapState.poseParticles["numParticles"]

    drawPoseParticles(mapState)

    # now resample the particles
    particleDist2 = mapState.poseParticles["snapshots2"][0]
    probSum = 0.0
    for part in particleDist2:
        probVal = part.weightVal
        probSum += probVal

    probParticles = []
    for k in range(len(particleDist2)):
        part = particleDist2[k]

        poseProbVal = part.weightVal

        # if all 0.0 probabilities, make uniform distribution, set no localization flag
        if probSum > 0.0:
            probParticles.append(poseProbVal / probSum)
        else:
            probParticles.append(float(1) / float(numParticles))
            mapState.isNoLocalize = True

    logger.debug("%s %s %s", "probParticles:", mapState.isNoLocalize, probParticles)

    # now resample
    resampledParticles2 = []
    numParticles = mapState.poseParticles["numParticles"]

    # find the maximum likelihood particle.  Take average if tied for max
    maxVal = 0.0
    maxIndex = 0
    numMax = 0
    for k in range(len(probParticles)):
        if probParticles[k] > maxVal:
            maxVal = probParticles[k]
            maxIndex = k
            numMax = 1
        elif probParticles[k] == maxVal:
            numMax += 1

    logger.debug("%s %s %s %s", "maxIndex, numMax, maxVal:", maxIndex, numMax, maxVal)

    # if more than one max, than we don't change the node pose, we accept the localize
    # on the canonical pose
    if numMax >= 1:
        logger.debug(
            "%s %s %s %s %s %s",
            "setting max likelihood poses",
            maxIndex,
            nodeID0,
            nodeID1,
            mapState.getNodePose(nodeID0),
            mapState.getNodePose(nodeID1),
        )

        # mapState.nodePoses[nodeID0] = deepcopy(particleDist2[maxIndex].pose0)
        # mapState.nodePoses[nodeID1] = deepcopy(particleDist2[maxIndex].pose1)

        mapState.currMaxIndex = maxIndex

        # change to the maximum likelihood branch position as well
        updateMaxParticle(mapState, maxIndex)

        # we update the canonical poses afterward because for now, we don't let
        # node poses vary between particles
        # if we let them vary, then we would need to generate unique shoot maps
        # for each particle

        # update the poses across all particles based on this max displacement result
        mapState.setNodePose(nodeID0, deepcopy(particleDist2[maxIndex].pose0))
        mapState.setNodePose(nodeID1, deepcopy(particleDist2[maxIndex].pose1))

        # using the results of localizePair() to position the nodes for generating map poses
        mapState.generatePaths()

    else:
        logger.debug("%s %s", "no maximum particle!", probParticles)
        raise

    # FIXME:  do we really do nothing here when we tie for maximum?

    logger.debug("%s %s %s %s", "particle evaluation:", nodeID0, mapState.hypothesisID, updateCount)
    for _i in range(numParticles):
        sampVal = random.random()

        k = 0
        probSum = probParticles[k]

        while sampVal > probSum:
            k += 1
            probSum += probParticles[k]

        oldPart2 = particleDist2[k]

        myKeys = list(oldPart2.junctionData.keys())
        printStr = ""
        for key in myKeys:
            printStr += repr(oldPart2.junctionData[key]["globalJunctionPose"])
            printStr += " " + repr(mapState.pathClasses[key]["globalJunctionPose"])

        # print "resampling particle", k, probParticles[k], printStr
        logger.debug("%s %s %s", "resampling particle", k, probParticles[k])
        logger.debug("%s %s", oldPart2.prevPose0, oldPart2.prevPose1)
        logger.debug("%s %s", oldPart2.dispPose0, oldPart2.dispPose1)
        logger.debug("%s %s", oldPart2.pose0, oldPart2.pose1)

        resampledParticles2.append(oldPart2.copy())

    updateCount += 1
    mapState.poseParticles["updateCount"] = updateCount
    mapState.poseParticles["snapshots2"][0] = resampledParticles2

    drawPoseParticles(mapState)

    return


@logFunction
def drawPoseParticles(mapState):

    if not run_output.plots:
        return
    mapState.poseParticles["updateCount"]
    # particleDist = mapState.poseParticles["snapshots"][updateCount]
    particleDist2 = mapState.poseParticles["snapshots2"][0]

    localPathSets = {}

    allPathIDs = mapState.getPathIDs()
    for pathID in allPathIDs:
        if pathID != 0:
            junctionDetails = mapState.localLeaf2LeafPathJunctions[pathID]

            origJuncPose = copy(mapState.pathClasses[pathID]["globalJunctionPose"])
            origJuncPose[2] = 0.0
            Pose(origJuncPose)

            localPathSegs = junctionDetails["localSegments"]

            localPathSets[pathID] = localPathSegs

    # print "particles:", particleDist2

    pylab.ioff()
    logger.debug("%s", pylab.isinteractive())
    pylab.clf()
    # pylab.axis("equal")

    nodeID0 = mapState.poseData.numNodes - 2
    nodeID1 = mapState.poseData.numNodes - 1
    medial0 = mapState.poseData.medialAxes[nodeID0]
    medial1 = mapState.poseData.medialAxes[nodeID1]

    # newPart = (newPose0, newPose1, 0, newDist0, ('t0', 't1'), newProb)
    hypPointsX_0 = []
    hypPointsY_0 = []
    hypPointsX_1 = []
    hypPointsY_1 = []
    for part in particleDist2:
        hypPose0 = part.pose0
        hypPose1 = part.pose1
        hypPointsX_0.append(hypPose0[0])
        hypPointsY_0.append(hypPose0[1])
        hypPointsX_1.append(hypPose1[0])
        hypPointsY_1.append(hypPose1[1])

        poseOrigin0 = Pose(hypPose0)

        xP = []
        yP = []
        for p in medial0:
            p1 = poseOrigin0.convertLocalToGlobal(p)
            xP.append(p1[0])
            yP.append(p1[1])

        pylab.plot(xP, yP, color="r", alpha=0.05, zorder=7)

        allPathIDs = mapState.getPathIDs()
        branchPathIDs = copy(allPathIDs)
        branchPathIDs.remove(0)
        branchPathIDs.sort()

        controlPoses_L = {}
        for pathID in allPathIDs:
            controlPoses_L[pathID] = deepcopy(part.junctionData[pathID]["controlPose"])

        # print "checkA:", controlPoses_L, mapState.getParentHash()
        controlPoses_G = computeGlobalControlPoses(controlPoses_L, mapState.getParentHash())

        junctionPoses = {}
        for pathID in allPathIDs:
            if pathID != 0:
                junctionPoses[pathID] = mapState.pathClasses[pathID]["globalJunctionPose"]

        for pathID in allPathIDs:
            xP = []
            yP = []

            if pathID != 0:
                parentPathID = mapState.pathClasses[pathID]["parentID"]
                currFrame = Pose(controlPoses_G[parentPathID])

                controlCurve = mapState.controlCurves[pathID]

                for p in controlCurve:
                    p1 = currFrame.convertLocalToGlobal(p)
                    xP.append(p1[0])
                    yP.append(p1[1])

                pylab.plot(xP, yP, color="y", alpha=0.9, zorder=13)
                # = getSkeletonPath(parentSkeleton, parentTerm1, parentTerm2)

        # xP = []
        # yP = []
        # for pathID in allPathIDs:
        # 	currFrame = Pose(controlPoses_G[pathID])
        # 	for point_L, pointThresh, pointName in mapState.localLandmarks[pathID]:
        # 		point_G = currFrame.convertLocalToGlobal(point_L)

        # 		xP.append(point_G[0])
        # 		yP.append(point_G[1])

        # if len(xP) > 0:
        # 	pylab.scatter(xP, yP, color='k', linewidth=1, zorder=9, alpha=0.4)

        # xP = []
        # yP = []
        # for pathID, branchPoint in junctionPoses.iteritems():
        # 	xP.append(branchPoint[0])
        # 	yP.append(branchPoint[1])

        # if len(xP) > 0:
        # 	pylab.scatter(xP, yP, color='r', linewidth=1, zorder=10, alpha=0.4)

        xP = []
        yP = []
        for pathID in allPathIDs:
            if pathID != 0:
                # if pathID in part.junctionData.keys():
                if False:
                    probDist = part.junctionData[pathID]["probDist"]
                    part.junctionData[pathID]["branchPoseDist"]
                    controlPoseDist = part.junctionData[pathID]["controlPoseDist"]

                    # FIXME:  convert to control matrix and local controls

                    maxProb = -1e100
                    maxIndex = 0
                    for k in range(len(probDist)):
                        modPose0 = deepcopy(controlPoseDist[k])

                        xP.append(modPose0[0])
                        yP.append(modPose0[1])

                        if probDist[k] > maxProb:
                            maxProb = probDist[k]
                            maxIndex = k

                    modPose0 = deepcopy(controlPoseDist[maxIndex])
                    modPose0 = deepcopy(part.junctionData[pathID]["controlPose"])

                    # print "probDist:", probDist
                    # print "branchPoseDist:", branchPoseDist
                    # print "controlPoseDist:", controlPoseDist

                else:
                    # modPose0 = deepcopy(part.junctionData[pathID]["globalJunctionPose"])
                    modPose0 = deepcopy(controlPoses_G[pathID])
                    xP.append(modPose0[0])
                    yP.append(modPose0[1])

                # print "modPose0:", modPose0
                # modPose0[2] = 0.0
                # modOrigin0 = Pose(modPose0)

        # if len(xP) > 0:
        # 	pylab.scatter(xP, yP, color='k', linewidth=1, zorder=10, alpha=0.4)

        poseOrigin1 = Pose(hypPose1)

        xP = []
        yP = []
        for p in medial1:
            p1 = poseOrigin1.convertLocalToGlobal(p)
            xP.append(p1[0])
            yP.append(p1[1])

        pylab.plot(xP, yP, color="b", alpha=0.05, zorder=7)

    # pylab.scatter(hypPointsX_0, hypPointsY_0, color='r', linewidth=1, zorder=10, alpha=0.2)
    # pylab.scatter(hypPointsX_1, hypPointsY_1, color='b', linewidth=1, zorder=10, alpha=0.2)

    controlPoses_G = computeGlobalControlPoses(mapState.getControlPoses(), mapState.getParentHash())
    # landmarks_G = nodeToGlobalLandmarks(mapState.getControlPoses(), mapState.getPathIDs(),
    # mapState.getParentHash(), mapState.nodeLandmarks, mapState.pathClasses)

    # xP = []
    # yP = []
    # for point_G, pointThresh, pointName in landmarks_G:
    # 	xP.append(point_G[0])
    # 	yP.append(point_G[1])

    # if len(xP) > 0:
    # 	pylab.scatter(xP, yP, color='k', linewidth=1, zorder=9, alpha=0.9)

    for k, segs in mapState.globalSegments.items():
        for seg in segs:
            xP = []
            yP = []
            for p in seg:
                xP.append(p[0])
                yP.append(p[1])
            pylab.plot(xP, yP, color=mapState.colors[k], linewidth=4)

    xP = []
    yP = []
    for pathID in allPathIDs:
        currFrame = Pose(controlPoses_G[pathID])
        for point_L, _pointThresh, _pointName in mapState.localLandmarks[pathID]:
            point_G = currFrame.convertLocalToGlobal(point_L)

            xP.append(point_G[0])
            yP.append(point_G[1])

    if len(xP) > 0:
        pylab.scatter(xP, yP, color="k", linewidth=1, zorder=9, alpha=0.9)

    xP = []
    yP = []
    for pathID in allPathIDs:
        pose_G = controlPoses_G[pathID]
        xP.append(pose_G[0])
        yP.append(pose_G[1])

    if len(xP) > 0:
        pylab.scatter(xP, yP, color="r", linewidth=1, zorder=10, alpha=0.9)

    xP = []
    yP = []
    for pathID in allPathIDs:
        terms = mapState.globalTerms[pathID]
        for term in terms:
            xP.append(term[0])
            yP.append(term[1])

    if len(xP) > 0:
        pylab.scatter(xP, yP, color="g", linewidth=1, zorder=11, alpha=0.9)

    junctionPoses = {}
    for pathID in allPathIDs:
        if pathID != 0:
            junctionPoses[pathID] = mapState.pathClasses[pathID]["globalJunctionPose"]

    # xP = []
    # yP = []
    # for pathID, branchPoint in junctionPoses.iteritems():
    # 	xP.append(branchPoint[0])
    # 	yP.append(branchPoint[1])

    # if len(xP) > 0:
    # 	pylab.scatter(xP, yP, color='r', linewidth=1, zorder=10, alpha=0.9)

    pose0 = mapState.getNodePose(nodeID0)
    pose1 = mapState.getNodePose(nodeID1)
    medial0 = mapState.poseData.medialAxes[nodeID0]
    medial1 = mapState.poseData.medialAxes[nodeID1]

    poseOrigin0 = Pose(pose0)
    poseOrigin1 = Pose(pose1)

    xP = []
    yP = []
    for p in medial0:
        p1 = poseOrigin0.convertLocalToGlobal(p)
        xP.append(p1[0])
        yP.append(p1[1])
    # pylab.plot(xP,yP,color='k', zorder=9, alpha=0.2)
    pylab.plot(xP, yP, color="k", zorder=10, linewidth=1)
    # pylab.plot(xP,yP,color='k', zorder=8, linewidth=1)

    xP = []
    yP = []
    for p in medial1:
        p1 = poseOrigin1.convertLocalToGlobal(p)
        xP.append(p1[0])
        yP.append(p1[1])
    # pylab.plot(xP,yP,color='k', zorder=9, alpha=0.2)
    if run_output.plots:
        pylab.plot(xP, yP, color="k", zorder=10, linewidth=1)
        # pylab.plot(xP,yP,color='k', zorder=8, linewidth=1)

        # pylab.xlim(-6,16.48)

        # pylab.ylim(-16,16)
        pylab.axis("equal")
        # pylab.xlim(-16,16)
        # pylab.title("%d particles" % len(particleDist))
        pylab.title("nodeIDs %d %d hypID %d" % (nodeID0, nodeID1, mapState.hypothesisID))

        # pylab.savefig("moveEstimate2_%04u_%04u.png" % (mapState.posePlotCount, mapState.hypothesisID))
        pylab.savefig(
            "moveEstimate2_%04u_%04u.png" % (mapState.hypothesisID, mapState.posePlotCount)
        )
    logger.debug(
        "%s", "moveEstimate2_%04u_%04u.png" % (mapState.hypothesisID, mapState.posePlotCount)
    )

    mapState.posePlotCount += 1
