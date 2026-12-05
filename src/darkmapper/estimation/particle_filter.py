import logging
import os
import random
import sys
from copy import deepcopy
from math import fabs, pi, sqrt
from operator import itemgetter

from darkmapper.estimation.motion import getInPlaceGuess, getStepGuess
from darkmapper.mapping import gen_icp
from darkmapper.mapping.constants import LANDMARK_THRESH
from darkmapper.mapping.functions import diffAngle
from darkmapper.mapping.legacy_pose import Pose
from darkmapper.mapping.origins import selectLocalCommonOrigin
from darkmapper.mapping.pool import map_jobs
from darkmapper.mapping.splices import getCurveOverlap, getMultiDeparturePoint, orientPath
from darkmapper.mapping.spline_fit import SplineFit

logger = logging.getLogger(__name__)


def _displace_job(job):
    (
        poseData,
        partObj,
        particleIndex,
        nodeID3,
        prevPose0,
        prevPose1,
        initPose2,
        initPose3,
        supportLine,
        pathSplices2,
        pathSplices3,
        landmarks_G,
        landmarks_N,
    ) = job[:13]
    result = displaceParticle(
        poseData,
        partObj,
        pathSplices2,
        pathSplices3,
        supportLine,
        nodeID3,
        initPose2,
        initPose3,
        prevPose0,
        prevPose1,
        particleIndex,
        landmarks_G,
        landmarks_N,
    )
    return (particleIndex,) + result


def batchDisplaceParticles(displaceJobs):
    return map_jobs(_displace_job, displaceJobs)


def displaceParticle(
    poseData,
    partObj,
    pathSplices2,
    pathSplices3,
    supportLine,
    nodeID3,
    initPose2,
    initPose3,
    prevPose0,
    prevPose1,
    particleIndex,
    landmarks_G,
    landmarks_N,
):

    # print "movePath(", nodeID, ",", direction, ",", distEst, ")"
    logger.debug("displaceParticle()")
    sys.stdout.flush()

    estPose0 = prevPose0
    estPose2 = initPose2
    estPose3 = initPose3

    nodeID2 = nodeID3 - 1
    nodeID1 = nodeID2 - 1
    nodeID0 = nodeID1 - 1

    nodeID = nodeID3

    medial0 = poseData.medialAxes[nodeID0]
    poseData.medialAxes[nodeID1]
    medial2 = poseData.medialAxes[nodeID2]
    medial3 = poseData.medialAxes[nodeID3]

    medialSpline2 = SplineFit(medial2, smooth=0.1)
    medial2_vec = medialSpline2.getUniformSamples()
    medialSpline3 = SplineFit(medial3, smooth=0.1)
    medial3_vec = medialSpline3.getUniformSamples()

    direction = poseData.travelDirs[nodeID]

    currPose2 = estPose2
    currPose3 = estPose3
    currProb2 = 0.0
    currProb3 = 0.0

    # splicePaths = list(set(pathSplices2 + pathSplices3))
    splicePaths = pathSplices2 + pathSplices3

    if nodeID > 0:
        if nodeID % 2 == 1:
            rState = random.getstate()
            # DARKMAPPER_SEED makes runs reproducible; unset, the draw is seeded from the OS
            seed = os.environ.get("DARKMAPPER_SEED")
            random.seed(None if seed is None else f"{seed}-{nodeID}-{particleIndex}")
            moveChance = random.random()
            random.random()

            if moveChance >= 0.1:
                # distEst = 0.5 + (0.5-moveDist)/2.0
                distEst = random.gauss(0.7, 0.6)
                # distEst = random.gauss(1.0,0.6)
            else:
                # distEst = -0.5 - (0.5-moveDist)/2.0
                distEst = random.gauss(-0.5, 0.6)

            random.setstate(rState)

            # distEst = moveChance * 2.0
            # distEst = 2.0*moveChance - 0.4

            logger.debug("%s %s %s", "displacing", moveChance, distEst)

            # the guess process gives a meaningful guess for these node's poses
            # before this, it is meaningless
            currPose2 = getStepGuess(
                poseData, nodeID - 3, nodeID - 1, estPose0, estPose2, direction, distEst=distEst
            )

            # supportLine = mapHyp.paths[0]

            # currPose3 = getInPlaceGuess(poseData, nodeID-1, nodeID, currPose2,
            # estPose3, supportLine, direction)
            currPose3 = getInPlaceGuess(
                poseData, nodeID - 1, nodeID, currPose2, estPose3, [], direction
            )

            logger.debug(
                "%s %s %s %s %s %s",
                "displace old to new poses:",
                estPose0,
                estPose2,
                estPose3,
                currPose2,
                currPose3,
            )

        else:
            logger.debug("movePath:  DO NOTHING")

        # return currPose2, currPose3

        # if the node has a spatial feature, localize it to the closest landmark

        # if the node has a landmark feature, then we try to localize on the junction point
        # FIXME: only use the first long path, we don't try and figure out the longest yet
        currPoses = {nodeID2: currPose2, nodeID3: currPose3}
        poseOffsets = {nodeID2: [0.0, 0.0, 0.0], nodeID3: [0.0, 0.0, 0.0]}
        isPoseChanged = {nodeID2: False, nodeID3: False}

        if False:
            for nodeID in [nodeID2, nodeID3]:
                """
				self.junctionData[pathID] = {
											"parentID" : parentID,
											"branchNodeID" : branchNodeID,
											"localJunctionPose" : localJunctionPose,
											"globalJunctionPose" : globalJunctionPose,
											"probDist" : [ 1.0 / float(numBranches) for k in range(numBranches) ],
											"branchPoseDist" : [deepcopy(globalJunctionPose) for k in range(numBranches)],
											"controlPoseDist" : [deepcopy(controlPose) for k in range(numBranches)],
											"arcDists" : [deepcopy(arcDists)],
											"maxLikelihoodBranch" : 0
											}
				"""

                poseData.spatialFeatures[nodeID][0]

                if len(partObj.junctionData) > 0 and landmarks_N[nodeID] is not None:
                    # if len(partObj.junctionData) > 0 and (sF0["bloomPoint"]
                    # != None or sF0["archPoint"] != None ):
                    # if len(partObj.junctionData) > 0 and (sF0["bloomPoint"]
                    # != None or sF0["archPoint"] != None or
                    # sF0["inflectionPoint"] != None):

                    # FIXME: assume one landmark feature

                    # if sF0["bloomPoint"] != None:
                    # 	print "DO bloom localize to landmark feature", nodeID
                    # 	localJunctionPoint = sF0["bloomPoint"]

                    # elif sF0["archPoint"] != None:
                    # 	print "DO arch localize to landmark feature", nodeID
                    # 	localJunctionPoint = sF0["archPoint"]

                    # elif sF0["inflectionPoint"] != None:
                    # 	print "DO inflection localize to landmark feature", nodeID
                    # 	localJunctionPoint = sF0["inflectionPoint"]

                    # starting pose of nodeID
                    nodePose0 = currPoses[nodeID]
                    poseOrigin0 = Pose(nodePose0)
                    # globalLandmarkPoint = poseOrigin0.convertLocalToGlobal(localJunctionPoint)

                    localJunctionPoint = landmarks_N[nodeID][0]
                    globalLandmarkPoint = poseOrigin0.convertLocalToGlobal(landmarks_N[nodeID][0])

                    # self.pathClasses[0] = {"parentID" : None, "branchNodeID"
                    # : None, "localJunctionPose" : None,
                    # "sameProb" : {}, "nodeSet" : [], "globalJunctionPose" : None}

                    # LANDMARK_THRESH = 3.0
                    # LANDMARK_THRESH = 4.5

                    """
					minPathID = None
					minJuncDist = 1e100
					junctionPose0 = None
					for pathID, values in partObj.junctionData.items():

						if pathID != 0 and values["branchNodeID"] != nodeID:

							currJuncPose = values["globalJunctionPose"]

							currDist = sqrt((currJuncPose[0]-globalLandmarkPoint[0])**2 + (currJuncPose[1]-globalLandmarkPoint[1])**2)

							if currDist < minJuncDist and currDist < LANDMARK_THRESH:
								minJuncDist = currDist
								minPathID = pathID
								junctionPose0 = currJuncPose
					"""

                    minPoseSum = 1e100
                    minLandmark = None

                    # maxThresh = thresh1
                    # if thresh2 > thresh1:
                    # 	maxThresh = thresh2

                    # if dist < LANDMARK_THRESH:
                    # 	if dist > maxThresh:
                    # 		distSum += dist
                    # 	else:
                    # 		distSum += 0.1*dist

                    for i in range(len(landmarks_G)):
                        poseSum = 0.0

                        p1 = landmarks_G[i][0]
                        thresh1 = landmarks_G[i][1]

                        dist0 = sqrt(
                            (p1[0] - globalLandmarkPoint[0]) ** 2
                            + (p1[1] - globalLandmarkPoint[1]) ** 2
                        )

                        if dist0 < LANDMARK_THRESH:
                            for j in range(len(landmarks_G)):
                                p2 = landmarks_G[j][0]
                                thresh2 = landmarks_G[j][1]

                                if thresh2 > thresh1:
                                    pass

                                dist1 = sqrt((p2[0] - p1[0]) ** 2 + (p2[1] - p1[1]) ** 2)
                                if dist1 < LANDMARK_THRESH:
                                    # poseSum += sqrt(dist1*dist1/(maxThresh*maxThresh))
                                    poseSum += sqrt(
                                        dist1 * dist1 / (thresh1 * thresh1 + thresh2 * thresh2)
                                    )

                                    # if dist1 > maxThresh:
                                    # 	poseSum += 10.0*dist1*dist1
                                    # else:
                                    # 	poseSum += dist1*dist1

                            if poseSum < minPoseSum:
                                minPoseSum = poseSum
                                minLandmark = p1

                        logger.debug(
                            "%s %s %s %s %s %s",
                            "landmarks:",
                            globalLandmarkPoint,
                            p1,
                            poseSum,
                            minPoseSum,
                            minLandmark,
                        )

                    # if minPathID != None:
                    if minLandmark is not None:
                        logger.debug("%s %s", "nodePose0 =", nodePose0)
                        logger.debug("%s %s", "global landmark =", globalLandmarkPoint)
                        logger.debug("%s %s", "localJunctionPoint =", localJunctionPoint)
                        # print "junction pose =", junctionPose0
                        logger.debug("%s %s", "minLandmark =", minLandmark)
                        # print "nodeID, pathID =", nodeID, minPathID
                        logger.debug("%s %s", "nodeI =", nodeID)

                        # modJuncPose0 = [junctionPose0[0], junctionPose0[1], nodePose0[2]]
                        modJuncPose0 = [minLandmark[0], minLandmark[1], nodePose0[2]]

                        juncOrigin0 = Pose(modJuncPose0)
                        invPoint0 = [-localJunctionPoint[0], -localJunctionPoint[1]]
                        newNodePoint0 = juncOrigin0.convertLocalToGlobal(invPoint0)

                        # set pose of node0 to compute offset, but keep same angle
                        junctionNodePose0 = [newNodePoint0[0], newNodePoint0[1], nodePose0[2]]

                        poseOffset = [
                            newNodePoint0[0] - nodePose0[0],
                            newNodePoint0[1] - nodePose0[1],
                        ]
                        logger.debug("%s %s", "poseOffset =", poseOffset)
                        # poseOffset = poseOrigin0.convertGlobalToLocal(newNodePoint0)
                        # print "poseOffset =", poseOffset

                        logger.debug("%s %s", "junctionNodePose0 =", junctionNodePose0)

                        logger.debug(
                            "%s %s %s %s %s %s %s %s",
                            "changing nodeID",
                            nodeID,
                            "from ",
                            nodePose0,
                            "to",
                            junctionNodePose0,
                            "with offset",
                            poseOffset,
                        )
                        poseOffsets[nodeID] = poseOffset
                        currPoses[nodeID] = junctionNodePose0
                        isPoseChanged[nodeID] = True

                        # self.setNodePose(nodeID, junctionNodePose0)

                    """
					global pose of node0
					local pose of landmark feature  (localOffset0)
					global pose of existing junction (junction0)
					assuming that existing junction is landmark, convert back to get global pose of node
					"""

        if isPoseChanged[nodeID2] and not isPoseChanged[nodeID3]:
            poseOffset2 = poseOffsets[nodeID2]
            tempPose3 = deepcopy(currPose3)
            tempPose3[0] = poseOffset2[0] + currPose3[0]
            tempPose3[1] = poseOffset2[1] + currPose3[1]
            logger.debug(
                "%s %s %s %s %s %s %s %s",
                "changing nodeID3",
                nodeID3,
                "from ",
                currPose3,
                "to",
                tempPose3,
                "with offset",
                poseOffset2,
            )
            currPoses[nodeID3] = tempPose3

        elif isPoseChanged[nodeID3] and not isPoseChanged[nodeID2]:
            poseOffset3 = poseOffsets[nodeID3]
            tempPose2 = deepcopy(currPose2)
            tempPose2[0] = poseOffset3[0] + currPose2[0]
            tempPose2[1] = poseOffset3[1] + currPose2[1]
            logger.debug(
                "%s %s %s %s %s %s %s %s",
                "changing nodeID2",
                nodeID2,
                "from ",
                currPose2,
                "to",
                tempPose2,
                "with offset",
                poseOffset3,
            )
            currPoses[nodeID2] = tempPose2

        # if the node has been localized to a landmark, we need the updated version
        currPose2 = currPoses[nodeID2]
        currPose3 = currPoses[nodeID3]

        logger.debug("%s %s %s", "final poses:", currPose2, currPose3)
        currProb2 = 0.0
        currProb3 = 0.0

        # now we fit the guessed pose to a splice of the paths
        # this constrains it to the previously explored environment
        # all possible splices are used, and they are filtered to determine the best result

        if poseData.numNodes >= 4 and nodeID % 2 == 1:
            # 1) get spliced path that the previous node is on
            # medial2 = medialAxis0
            # medial3 = medialAxis1

            # initPose2 = initPose0
            # initPose3 = initPose1

            # print "junctions:", junctions
            logger.debug("%s %s", "initPose2:", initPose2)
            logger.debug("%s %s", "initPose3:", initPose3)

            # splicePaths = []

            resultMoves2 = []
            resultMoves3 = []

            # for path in splicePaths:
            for spliceIndex in range(len(splicePaths)):
                path = splicePaths[spliceIndex]

                # 2) get pose of previous node, get point on path curve
                # pose0 = mapHyp.nodePoses[nodeID-3]
                # pose1 = mapHyp.nodePoses[nodeID-2]
                pose0 = prevPose0
                pose1 = prevPose1

                # FIXME:  make sure path is oriented correctly wrt node medial axis
                # medial0 = prevMedialAxis0

                poseOrigin0 = Pose(pose0)
                globalMedial0 = []
                for p in medial0:
                    globalMedial0.append(poseOrigin0.convertLocalToGlobal(p))

                orientedSplicePath = orientPath(path, globalMedial0)
                currPathSpline = SplineFit(orientedSplicePath, smooth=0.1)

                logger.debug("%s %s %s", "pose0,pose1:", pose0, pose1)

                minDist0, u0, p0 = currPathSpline.findClosestPoint(pose0[0:2])
                minDist1, u1, p1 = currPathSpline.findClosestPoint(pose1[0:2])

                logger.debug("%s %s %s", "u0,u1:", u0, u1)
                logger.debug("%s %s", "len(distPoints):", len(currPathSpline.distPoints))

                currPathSpline.distPoints[int(u0 * 1000)]
                currPathSpline.distPoints[int(u1 * 1000)]

                # 3) step distance along the path in direction of travel

                # pose2 = initPose2
                # pose3 = initPose3
                pose2 = currPose2
                pose3 = currPose3

                logger.debug("%s %s %s", "pose2,pose3:", pose2, pose3)

                # 4) set as pose of new node
                # mapHyp.nodePoses[nodeID-1] = pose2
                # mapHyp.nodePoses[nodeID] = pose3

                uPath2, uMedialOrigin2 = selectLocalCommonOrigin(orientedSplicePath, medial2, pose2)

                uPath3, uMedialOrigin3 = selectLocalCommonOrigin(orientedSplicePath, medial3, pose3)

                u2 = uPath2
                u3 = uPath3

                logger.debug(
                    "%s %s %s %s", "input: uMedialOrigin2, u2, pose2:", uMedialOrigin2, u2, pose2
                )
                logger.debug(
                    "%s %s %s %s", "input: uMedialOrigin3, u3, pose3:", uMedialOrigin3, u3, pose3
                )

                resultPose2, lastCost2, matchCount2, currAng2, currU2 = (
                    gen_icp.globalPathToNodeOverlapICP2(
                        [u2, uMedialOrigin2, 0.0],
                        orientedSplicePath,
                        medial2,
                        plotIter=False,
                        n1=nodeID - 1,
                        n2=-1,
                        arcLimit=0.01,
                    )
                )
                resultPose3, lastCost3, matchCount3, currAng3, currU3 = (
                    gen_icp.globalPathToNodeOverlapICP2(
                        [u3, uMedialOrigin3, 0.0],
                        orientedSplicePath,
                        medial3,
                        plotIter=False,
                        n1=nodeID,
                        n2=-1,
                        arcLimit=0.01,
                    )
                )

                logger.debug("%s %s %s", "resultPoses:", resultPose2, resultPose3)

                multiDepCount = 0

                # self.mapStateID = mapStateID
                result2 = getMultiDeparturePoint(
                    orientedSplicePath,
                    medial2_vec,
                    pose2,
                    resultPose2,
                    [],
                    nodeID - 1,
                    hypID=partObj.mapStateID,
                    pathPlotCount=0,
                    particleIndex=particleIndex,
                    spliceIndex=spliceIndex,
                    plotIter=False,
                )
                multiDepCount += 1
                result3 = getMultiDeparturePoint(
                    orientedSplicePath,
                    medial3_vec,
                    pose3,
                    resultPose3,
                    [],
                    nodeID,
                    hypID=partObj.mapStateID,
                    pathPlotCount=0,
                    particleIndex=particleIndex,
                    spliceIndex=spliceIndex,
                    plotIter=False,
                )
                multiDepCount += 1

                # results1.append(result+(k,))
                # (departurePoint1, angle1, isInterior1, isExist1, dist1,
                # maxFront, departurePoint2, angle2, isInterior2, isExist2, dist2,
                # maxBack, contigFrac, overlapSum, angDiff2 )

                # (resultPose2,lastCost2,matchCount2,fabs(currAng2))

                contigFrac_2 = result2[12]
                contigFrac_3 = result3[12]
                overlapSum2 = result2[13]
                overlapSum3 = result3[13]

                angDiff2 = abs(diffAngle(pose2[2], resultPose2[2]))
                angDiff3 = abs(diffAngle(pose3[2], resultPose3[2]))

                if overlapSum2 > 1e10:
                    newProb2 = 0.0
                else:
                    newProb2 = (pi - angDiff2) * contigFrac_2

                if overlapSum3 > 1e10:
                    newProb3 = 0.0
                else:
                    newProb3 = (pi - angDiff3) * contigFrac_3

                logger.debug("%s %s %s", "angDiff:", angDiff2, angDiff3)
                logger.debug("%s %s %s", "overlapSum:", overlapSum2, overlapSum3)
                logger.debug("%s %s %s", "newProb:", newProb2, newProb3)

                # NOTE:  added minimum threshold to angle difference
                # NOTE:  guess pose is now the inter-nodal estimate instead of path-based estimate
                if angDiff2 < 0.5:
                    # resultMoves2.append((resultPose2,lastCost2,matchCount2,fabs(currAng2))
                    # + result2)
                    resultMoves2.append(
                        (resultPose2, lastCost2, matchCount2, fabs(0.0))
                        + result2
                        + (orientedSplicePath, newProb2)
                    )
                if angDiff3 < 0.5:
                    # resultMoves3.append((resultPose3,lastCost3,matchCount3,fabs(currAng3))
                    # + result3)
                    resultMoves3.append(
                        (resultPose3, lastCost3, matchCount3, fabs(0.0))
                        + result3
                        + (orientedSplicePath, newProb3)
                    )

            # sort by angDiff follwed by contigFrac
            resultMoves2 = sorted(resultMoves2, key=itemgetter(18))
            resultMoves2 = sorted(resultMoves2, key=itemgetter(16), reverse=True)

            resultMoves3 = sorted(resultMoves3, key=itemgetter(18))
            resultMoves3 = sorted(resultMoves3, key=itemgetter(16), reverse=True)

            logger.debug("resultMoves2:")
            for res in resultMoves2:
                logger.debug("%s", res)
            logger.debug("resultMoves3:")
            for res in resultMoves3:
                logger.debug("%s", res)

            currSplice2 = []
            currSplice3 = []

            # select the best pose for each node
            # record the splice used for the fit
            if len(resultMoves2) > 0:
                currPose2 = resultMoves2[0][0]
                currSplice2 = resultMoves2[0][19]
                currProb2 = resultMoves2[0][20]

            else:
                logger.debug("%s %s %s", "node", nodeID - 1, "not movePathed because no valid pose")
                currProb2 = 0.0

            if len(resultMoves3) > 0:
                currPose3 = resultMoves3[0][0]
                currSplice3 = resultMoves3[0][19]
                currProb3 = resultMoves3[0][20]

            else:
                logger.debug("%s %s %s", "node", nodeID, "not movePathed because no valid pose")
                currProb3 = 0.0

            if len(currSplice2) == 0 and len(currSplice3) > 0:
                currSplice2 = currSplice3

            if len(currSplice3) == 0 and len(currSplice2) > 0:
                currSplice3 = currSplice2

            # default to the 1st splice, no particular meaning
            # FIXME: default to previous pose's splice configuration
            if len(currSplice2) == 0:
                currSplice2 = splicePaths[0]
            if len(currSplice3) == 0:
                currSplice3 = splicePaths[0]

            # move the pose particles along their paths

            logger.debug("%s %s %s", "fitted poses:", currPose2, currPose3)
            logger.debug("%s %s %s", "currProbs:", currProb2, currProb3)

        return currPose2, currPose3, currProb2, currProb3


def _localize_job(job):
    (
        oldMedialP0,
        oldMedialU0,
        angGuess0,
        oldMedialP1,
        oldMedialU1,
        angGuess1,
        branchIndex,
        spliceIndex,
        orientedPath0,
        medial0,
        medial1,
        initPose0,
        initPose1,
        prevMedial0,
        prevMedial1,
        prevPose0,
        prevPose1,
        pathIDs,
        nodeID0,
        nodeID1,
        particleIndex,
        updateCount,
        hypID,
        branchProbVal,
        landmarks_G,
        landmark0_N,
        landmark1_N,
    ) = job[:27]

    poseOrigin = Pose(initPose0)
    globalMedialP0 = poseOrigin.convertLocalOffsetToGlobal(oldMedialP0)
    globalMedialP1 = poseOrigin.convertLocalOffsetToGlobal(oldMedialP1)

    orientedPathSpline0 = SplineFit(orientedPath0, smooth=0.1)
    pathU0 = orientedPathSpline0.findU(globalMedialP0)
    pathU1 = orientedPathSpline0.findU(globalMedialP1)

    params0 = [pathU0, oldMedialU0, angGuess0]
    params1 = [pathU1, oldMedialU1, angGuess1]

    return multiParticleFitSplice(
        params0,
        params1,
        orientedPath0,
        medial0,
        medial1,
        initPose0,
        initPose1,
        prevMedial0,
        prevMedial1,
        prevPose0,
        prevPose1,
        pathIDs,
        nodeID0,
        nodeID1,
        landmarks_G,
        landmark0_N,
        landmark1_N,
        particleIndex,
        hypID=hypID,
        pathPlotCount=updateCount,
        branchIndex=branchIndex,
        spliceIndex=spliceIndex,
        branchProbVal=branchProbVal,
    )


def batchLocalizeParticle(localizeJobs):
    return map_jobs(_localize_job, localizeJobs)


def multiParticleFitSplice(
    initGuess0,
    initGuess1,
    orientedPath,
    medialAxis0,
    medialAxis1,
    initPose0,
    initPose1,
    prevMedialAxis0,
    prevMedialAxis1,
    prevPose0,
    prevPose1,
    pathIDs,
    nodeID0,
    nodeID1,
    landmarks_G,
    landmark0_N,
    landmark1_N,
    particleIndex,
    hypID=0,
    pathPlotCount=0,
    branchIndex=None,
    spliceIndex=0,
    branchProbVal=1.0,
):

    logger.debug("multiParticleFitSplice()")
    sys.stdout.flush()

    u1 = initGuess0[0]
    u2 = initGuess0[1]
    angGuess = initGuess0[2]

    resultPose0, lastCost0, matchCount0, currAng0, currU0 = gen_icp.globalPathToNodeOverlapICP2(
        [u1, u2, angGuess],
        orientedPath,
        medialAxis0,
        plotIter=False,
        n1=nodeID0,
        n2=-1,
        arcLimit=0.5,
        origPose=initPose0,
    )

    u1 = initGuess1[0]
    u2 = initGuess1[1]
    angGuess = initGuess1[2]
    resultPose1, lastCost1, matchCount1, currAng1, currU1 = gen_icp.globalPathToNodeOverlapICP2(
        [u1, u2, angGuess],
        orientedPath,
        medialAxis1,
        plotIter=False,
        n1=nodeID1,
        n2=-1,
        arcLimit=0.5,
        origPose=initPose1,
    )

    resultArgs0 = getMultiDeparturePoint(
        orientedPath,
        medialAxis0,
        initPose0,
        resultPose0,
        pathIDs,
        nodeID0,
        pathPlotCount=pathPlotCount,
        hypID=hypID,
        particleIndex=particleIndex,
        spliceIndex=spliceIndex,
        plotIter=False,
    )

    resultArgs1 = getMultiDeparturePoint(
        orientedPath,
        medialAxis1,
        initPose1,
        resultPose1,
        pathIDs,
        nodeID1,
        pathPlotCount=pathPlotCount,
        hypID=hypID,
        particleIndex=particleIndex,
        spliceIndex=spliceIndex,
        plotIter=False,
    )
    # resultArgs = ([0.0, 0.0],  0.0, False, False, 0.0, 0.0, [0.0, 0.0], 0.0, False, False,
    # 0.0, 0.0, 1.0, 0.0, 0.0)

    isExist1_0 = resultArgs0[3]
    isExist2_0 = resultArgs0[9]
    contigFrac0 = resultArgs0[12]

    isExist1_1 = resultArgs1[3]
    isExist2_1 = resultArgs1[9]
    contigFrac1 = resultArgs1[12]

    currPoseOrigin = Pose(resultPose0)
    prevPoseOrigin = Pose(prevPose0)

    logger.debug("%s %s %s", "curr/prev pose:", resultPose0, prevPose0)

    currGlobalMedial0 = []
    for p in medialAxis0:
        currGlobalMedial0.append(currPoseOrigin.convertLocalOffsetToGlobal(p))

    if prevMedialAxis0 is not None:
        prevGlobalMedial0 = []
        for p in prevMedialAxis0:
            prevGlobalMedial0.append(prevPoseOrigin.convertLocalOffsetToGlobal(p))

        # currSum = getCurveOverlap(currGlobalMedial0, prevGlobalMedial0, plotIter = True,
        # overlapPlotCount = pathPlotCount*20+particleIndex)
        currSum = getCurveOverlap(
            currGlobalMedial0, prevGlobalMedial0, plotIter=True, overlapPlotCount=nodeID0
        )
    else:
        currSum = None

    # departurePoint1, angle1, isInterior1, isExist1, dist1, maxFront, departurePoint2,
    # angle2, isInterior2, isExist2, dist2, maxBack, contigFrac, overlapSum, angDiff2
    icpDist0 = sqrt((resultPose0[0] - initPose0[0]) ** 2 + (resultPose0[1] - initPose0[1]) ** 2)
    icpDist1 = sqrt((resultPose1[0] - initPose1[0]) ** 2 + (resultPose1[1] - initPose1[1]) ** 2)

    utilVal0 = (
        (1.0 - contigFrac0)
        + (isExist1_0 or isExist2_0)
        + (1.0 - contigFrac1)
        + (isExist1_1 or isExist2_1)
    )

    frame0 = Pose(resultPose0)
    frame1 = Pose(resultPose1)

    # LANDMARK_THRESH = 1e100
    # LANDMARK_THRESH = 3.0
    # LANDMARK_THRESH = 4.5
    poseSum = 0.0
    landmark0_G = None
    landmark1_G = None
    thresh0 = None
    thresh1 = None

    if landmark0_N is not None:
        landmark0_G = (frame0.convertLocalToGlobal(landmark0_N[0]), landmark0_N[1], landmark0_N[2])
        thresh0 = landmark0_G[1]

    if landmark1_N is not None:
        landmark1_G = (frame1.convertLocalToGlobal(landmark1_N[0]), landmark1_N[1], landmark1_N[2])
        thresh1 = landmark1_G[1]

    logger.debug(
        "%s %s %s %s %s %s %s %s",
        hypID,
        nodeID0,
        particleIndex,
        spliceIndex,
        "landmarks:",
        landmark0_G,
        landmark1_G,
        landmarks_G,
    )

    for i in range(len(landmarks_G)):
        p1 = landmarks_G[i][0]
        threshG = landmarks_G[i][1]

        if landmark0_G is not None:
            if threshG > thresh0:
                pass

            dist0 = sqrt((p1[0] - landmark0_G[0][0]) ** 2 + (p1[1] - landmark0_G[0][1]) ** 2)
            if dist0 < LANDMARK_THRESH:
                # poseSum += sqrt(dist0*dist0/(maxThresh*maxThresh))
                poseSum += sqrt(dist0 * dist0 / (threshG * threshG + thresh0 * thresh0))

                # if dist0 > maxThresh:
                # 	poseSum += 10.0*dist0*dist0
                # else:
                # 	poseSum += dist0*dist0

        if landmark1_G is not None:
            if threshG > thresh1:
                pass

            dist1 = sqrt((p1[0] - landmark1_G[0][0]) ** 2 + (p1[1] - landmark1_G[0][1]) ** 2)
            if dist1 < LANDMARK_THRESH:
                # poseSum += sqrt(dist1*dist1/(maxThresh*maxThresh))

                poseSum += sqrt(dist1 * dist1 / (threshG * threshG + thresh1 * thresh1))

                # if dist1 > maxThresh:
                # 	poseSum += 10.0*dist1*dist1
                # else:
                # 	poseSum += dist1*dist1

    # utilVal0 = utilVal0 * (1.0-branchProbVal)

    # return (particleIndex, icpDist0, resultPose0, lastCost0, matchCount0, currAng0, currU0)
    # + resultArgs0 + (isExist1_0 or isExist2_0,)
    return (
        (particleIndex, icpDist0, resultPose0, lastCost0, matchCount0, currAng0, currU0)
        + resultArgs0
        + (isExist1_0 or isExist2_0,)
        + (icpDist1, resultPose1, lastCost1, matchCount1, currAng1, currU1)
        + resultArgs1
        + (isExist1_1 or isExist2_1,)
        + (utilVal0, branchIndex, spliceIndex, initPose0, initPose1, currSum, poseSum)
    )


class Particle:
    def __init__(self, pose0, pose1, pathID, hypDist, weightVal, mapStateID):
        # converted to arc distance on-the-fly as needed
        # remains invariant to regenerating paths
        # self.pose0 = (0.0,0.0,0.0)
        # self.pose1 = (0.0,0.0,0.0)
        self.pose0 = deepcopy(pose0)
        self.pose1 = deepcopy(pose1)

        self.prevPose0 = deepcopy(pose0)
        self.prevPose1 = deepcopy(pose1)

        self.dispPose0 = deepcopy(pose0)
        self.dispPose1 = deepcopy(pose1)

        # classification or correspondence as member of path
        self.memberPaths = []
        self.memberPaths.append(pathID)

        # junction description data
        self.junctionData = {}

        # a currently undiagnosed necessary evil.
        # do I make splice a correspondence problem as well?
        # pose0 and pose1 splices may be different
        self.spliceName = ("t0", "t1")
        # self.spliceName = spliceName
        self.spliceCurve = None

        self.junctionData[0] = {
            "parentID": None,
            "branchNodeID": None,
            "localJunctionPose": None,
            "globalJunctionPose": None,
            "nodeSet": [],
            "localNodePoses": {},
            "controlPose": [0.0, 0.0, 0.0],
            "probDist": [1.0],
            "branchPoseDist": None,
            "controlPoseDist": None,
            "arcDists": None,
            "maxLikelihoodBranch": 0,
        }

        self.addNode(0, 0, pose0)
        self.addNode(1, 0, pose1)

        # temporary values, computed on-the-fly for each evaluation

        self.displaceProb0 = 0.0
        self.displaceProb1 = 0.0

        self.landmarkSum = 0.0

        self.hypDist = hypDist
        self.weightVal = weightVal
        self.mapStateID = mapStateID
        self.branchArcDists = []
        self.branchControls = []

        self.maxLikelihoodBranch = None

    def displacePose(self, pose0, pose1):

        self.prevPose0 = self.pose0
        self.prevPose1 = self.pose1

        self.dispPose0 = deepcopy(pose0)
        self.dispPose1 = deepcopy(pose1)

        self.pose0 = deepcopy(pose0)
        self.pose1 = deepcopy(pose1)

    def getControlPoses(self):

        controlPoses = {}
        allPathIDs = list(self.junctionData.keys())
        for pathID in allPathIDs:
            controlPoses[pathID] = self.junctionData[pathID]["controlPose"]

        return controlPoses

    def addPath(
        self,
        pathID,
        parentID,
        branchNodeID,
        localNodePose,
        localDivergencePose,
        globalJunctionPose,
        localJunctionPose,
        controlPose,
        numBranches,
        arcDists,
        controlPoses,
    ):

        self.junctionData[pathID] = {
            "parentID": parentID,
            "branchNodeID": branchNodeID,
            "localDivergencePose": localDivergencePose,
            "localJunctionPose": localJunctionPose,
            "globalJunctionPose": globalJunctionPose,
            "nodeSet": [
                branchNodeID,
            ],
            "localNodePoses": {branchNodeID: localNodePose},
            "controlPose": controlPose,
            "probDist": [1.0 / float(numBranches) for k in range(numBranches)],
            "branchPoseDist": [deepcopy(globalJunctionPose) for k in range(numBranches)],
            "controlPoseDist": controlPoses,
            "arcDists": [deepcopy(arcDists)],
            "maxLikelihoodBranch": 0,
        }

    def delNode(self, nodeID, pathID):

        self.junctionData[pathID]["nodeSet"].remove(nodeID)
        del self.junctionData[pathID]["localNodePoses"][nodeID]

    def addNode(self, nodeID, pathID, localNodePose):

        self.junctionData[pathID]["nodeSet"].append(nodeID)
        self.junctionData[pathID]["localNodePoses"][nodeID] = localNodePose

    def copy(self):
        newParticle = Particle(
            deepcopy(self.pose0),
            deepcopy(self.pose1),
            0,
            self.hypDist,
            self.weightVal,
            self.mapStateID,
        )
        newParticle.memberPaths = deepcopy(self.memberPaths)
        newParticle.junctionData = deepcopy(self.junctionData)

        newParticle.spliceName = deepcopy(self.spliceName)
        newParticle.spliceCurve = deepcopy(self.spliceCurve)

        newParticle.prevPose0 = deepcopy(self.prevPose0)
        newParticle.prevPose1 = deepcopy(self.prevPose1)

        newParticle.dispPose0 = deepcopy(self.dispPose0)
        newParticle.dispPose1 = deepcopy(self.dispPose1)

        newParticle.branchArcDists = deepcopy(self.branchArcDists)
        newParticle.branchControls = deepcopy(self.branchControls)
        newParticle.maxLikelihoodBranch = deepcopy(self.maxLikelihoodBranch)

        return newParticle

    def __str__(self):
        return str(self.__dict__)

    def __eq__(self, other):
        resultVal = self.__dict__ == other.__dict__
        # print "compare equals", resultVal, self.__dict__, other.__dict__
        return resultVal
        # return self.__dict__ == other.__dict__
