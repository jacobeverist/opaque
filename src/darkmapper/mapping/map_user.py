import logging
import pickle as pickle
from copy import deepcopy
from math import cos, fabs, sin, sqrt
from typing import Any

import matplotlib.patches as mpatches
import numpy
import pylab

from darkmapper import output as run_output
from darkmapper.estimation.motion import getInPlaceGuess, getStepGuess
from darkmapper.geometry.pose import Pose as GeoPose

from . import bayes_mapper as BayesMapper
from .functions import normalizeAngle
from .legacy_pose import Pose
from .local_node import LocalNode, computeHullAxis
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)


# Map Space Parameters
PIXELSIZE = 0.05
MAPSIZE = 40.0


def odometryDelta(prevNode, node):
    """Odometry displacement from ``prevNode`` to ``node`` in ``prevNode``'s GPAC frame."""
    if prevNode is None:
        return None
    gpac0 = GeoPose(prevNode.odomPose).local_offset_to_global(prevNode.getLocalGPACPose())
    gpac1 = GeoPose(node.odomPose).local_offset_to_global(node.getLocalGPACPose())
    return GeoPose(gpac0).global_pose_to_local(gpac1)


class MapUser:
    def __init__(self, body, isStable=False, args: Any = None):
        """``body`` is a ``darkmapper.robot.Body``."""
        self.isStable = isStable
        self.body = body
        # the snake's probe and estimator, read only by the drawNavigation plots
        self.probe: Any = getattr(body, "probe", None)
        self.contacts: Any = getattr(body, "contacts", None)
        self.stablePose = body.stable_pose()

        self.args = args

        self.mapAlgorithm = BayesMapper.BayesMapper(body.walls(), args=self.args)
        self.mapAlgorithm.poseData.odomNoise = body.odom_noise
        self.mapAlgorithm.poseData.hasOdometry = body.has_odometry
        self.prevForeNode: Any = None  # forward node of the previous pair (odometry deltas)

        # LocalNode once the first node pair exists (0 before)
        self.currNode: Any = 0
        self.foreNode: Any = 0
        self.backNode: Any = 0
        self.localNodes = []

        self.pixelSize = PIXELSIZE

        self.navPlotCount = 0

        # whether or not the data needs to be synchronized
        self.isDirty = False

    def drawConstraints(self, id=None):

        if not run_output.plots:
            return
        pass

    def drawNavigation(self, path, goalPoint):

        if not run_output.plots:
            return
        pylab.clf()

        segWidth = self.probe.segWidth
        segLength = self.probe.segLength

        logger.debug("%s %s %s", "segWidth, segLength:", segWidth, segLength)

        walls = self.probe.getWalls()

        for wall in walls:
            xP = []
            yP = []
            for p in wall:
                xP.append(p[0])
                yP.append(p[1])

            pylab.plot(xP, yP, color="k", alpha=0.5)

        for i in range(0, 40):
            pose = self.probe.getActualSegPose(i)
            xTotal = pose[0]
            zTotal = pose[1]
            totalAngle = pose[2]

            logger.debug("%s %s %s", "pose", i, pose)

            p1 = [
                xTotal + 0.5 * segLength * cos(totalAngle) - 0.5 * segWidth * sin(totalAngle),
                zTotal + 0.5 * segLength * sin(totalAngle) + 0.5 * segWidth * cos(totalAngle),
            ]
            p2 = [
                xTotal + 0.5 * segLength * cos(totalAngle) + 0.5 * segWidth * sin(totalAngle),
                zTotal + 0.5 * segLength * sin(totalAngle) - 0.5 * segWidth * cos(totalAngle),
            ]
            p3 = [
                xTotal - 0.5 * segLength * cos(totalAngle) + 0.5 * segWidth * sin(totalAngle),
                zTotal - 0.5 * segLength * sin(totalAngle) - 0.5 * segWidth * cos(totalAngle),
            ]
            p4 = [
                xTotal - 0.5 * segLength * cos(totalAngle) - 0.5 * segWidth * sin(totalAngle),
                zTotal - 0.5 * segLength * sin(totalAngle) + 0.5 * segWidth * cos(totalAngle),
            ]
            # p1 = [xTotal - 0.5*segWidth*sin(totalAngle), zTotal + 0.5*segWidth*cos(totalAngle)]
            # p2 = [xTotal + 0.5*segWidth*sin(totalAngle), zTotal - 0.5*segWidth*cos(totalAngle)]
            # p3 = [xTotal - segLength*cos(totalAngle) + 0.5*segWidth*sin(totalAngle),
            # zTotal - segLength*sin(totalAngle) - 0.5*segWidth*cos(totalAngle)]
            # p4 = [xTotal - segLength*cos(totalAngle) - 0.5*segWidth*sin(totalAngle),
            # zTotal - segLength*sin(totalAngle) + 0.5*segWidth*cos(totalAngle)]

            xP = []
            yP = []
            xP.append(p4[0])
            xP.append(p3[0])
            xP.append(p2[0])
            xP.append(p1[0])
            xP.append(p4[0])
            yP.append(p4[1])
            yP.append(p3[1])
            yP.append(p2[1])
            yP.append(p1[1])
            yP.append(p4[1])

            xy = numpy.array([p4, p3, p2, p1])

            # add a rectangle
            polygon = mpatches.Polygon(xy, closed=True, color="k", alpha=0.2)
            pylab.gca().add_patch(polygon)

        rootPose = self.contacts.getAveragePose(19)
        mapHyps = self.mapAlgorithm.mapHyps

        for _hypID, mapHyp in mapHyps.items():
            if True:
                xTotal = rootPose[0]
                zTotal = rootPose[1]
                totalAngle = rootPose[2]

                joints = list(range(-1, 19))
                joints.reverse()

                for i in joints:
                    totalAngle = totalAngle + self.probe.getServo(i + 1)
                    totalAngle = normalizeAngle(totalAngle)

                    p1 = [
                        xTotal - 0.5 * segWidth * sin(totalAngle),
                        zTotal + 0.5 * segWidth * cos(totalAngle),
                    ]
                    p2 = [
                        xTotal + 0.5 * segWidth * sin(totalAngle),
                        zTotal - 0.5 * segWidth * cos(totalAngle),
                    ]
                    p3 = [
                        xTotal - segLength * cos(totalAngle) + 0.5 * segWidth * sin(totalAngle),
                        zTotal - segLength * sin(totalAngle) - 0.5 * segWidth * cos(totalAngle),
                    ]
                    p4 = [
                        xTotal - segLength * cos(totalAngle) - 0.5 * segWidth * sin(totalAngle),
                        zTotal - segLength * sin(totalAngle) + 0.5 * segWidth * cos(totalAngle),
                    ]

                    xTotal = xTotal - segLength * cos(totalAngle)
                    zTotal = zTotal - segLength * sin(totalAngle)

                    xP = []
                    yP = []
                    xP.append(p4[0])
                    xP.append(p3[0])
                    xP.append(p2[0])
                    xP.append(p1[0])
                    xP.append(p4[0])
                    yP.append(p4[1])
                    yP.append(p3[1])
                    yP.append(p2[1])
                    yP.append(p1[1])
                    yP.append(p4[1])

                    xy = numpy.array([p4, p3, p2, p1])

                    # add a rectangle
                    polygon = mpatches.Polygon(xy, closed=True, color="b", alpha=0.2)
                    pylab.gca().add_patch(polygon)

                joints = list(range(19, self.probe.numSegs - 1))

                xTotal = rootPose[0]
                zTotal = rootPose[1]
                totalAngle = rootPose[2]

                for i in joints:
                    xTotal = xTotal + segLength * cos(totalAngle)
                    zTotal = zTotal + segLength * sin(totalAngle)

                    p1 = [
                        xTotal - 0.5 * segWidth * sin(totalAngle),
                        zTotal + 0.5 * segWidth * cos(totalAngle),
                    ]
                    p2 = [
                        xTotal + 0.5 * segWidth * sin(totalAngle),
                        zTotal - 0.5 * segWidth * cos(totalAngle),
                    ]
                    p3 = [
                        xTotal - segLength * cos(totalAngle) + 0.5 * segWidth * sin(totalAngle),
                        zTotal - segLength * sin(totalAngle) - 0.5 * segWidth * cos(totalAngle),
                    ]
                    p4 = [
                        xTotal - segLength * cos(totalAngle) - 0.5 * segWidth * sin(totalAngle),
                        zTotal - segLength * sin(totalAngle) + 0.5 * segWidth * cos(totalAngle),
                    ]

                    xP = []
                    yP = []
                    xP.append(p4[0])
                    xP.append(p3[0])
                    xP.append(p2[0])
                    xP.append(p1[0])
                    xP.append(p4[0])
                    yP.append(p4[1])
                    yP.append(p3[1])
                    yP.append(p2[1])
                    yP.append(p1[1])
                    yP.append(p4[1])

                    xy = numpy.array([p4, p3, p2, p1])

                    # add a rectangle
                    polygon = mpatches.Polygon(xy, closed=True, color="b", alpha=0.2)
                    pylab.gca().add_patch(polygon)

                    if i < self.probe.numSegs - 2:
                        totalAngle = totalAngle - self.probe.getServo(i + 1)
                        totalAngle = normalizeAngle(totalAngle)

        """
		for i in range(0,39):

			#pose = self.probe.getActualJointPose(i)
			#pose = self.probe.getActualSegPose(i)
			#pose = self.probe.getJointPose(rootPose, 19, i)
			#pose = self.probe.getJointPose([0.0,0.0,0.0], 19, i)
			pose = self.currNode.getJointPose(i)
			#pose = self.contacts.getAverageSegPose(i)
			xTotal = pose[0]
			zTotal = pose[1]
			#totalAngle = pose[2] - pi
			totalAngle = pose[2]

			print "pose", i, pose

			p1 = [xTotal - 0.5*segWidth*sin(totalAngle), zTotal + 0.5*segWidth*cos(totalAngle)]
			p2 = [xTotal + 0.5*segWidth*sin(totalAngle), zTotal - 0.5*segWidth*cos(totalAngle)]
			p3 = [xTotal - segLength*cos(totalAngle) + 0.5*segWidth*sin(totalAngle), zTotal - segLength*sin(totalAngle) - 0.5*segWidth*cos(totalAngle)]
			p4 = [xTotal - segLength*cos(totalAngle) - 0.5*segWidth*sin(totalAngle), zTotal - segLength*sin(totalAngle) + 0.5*segWidth*cos(totalAngle)]



			xP = []
			yP = []
			xP.append(p4[0])
			xP.append(p3[0])
			xP.append(p2[0])
			xP.append(p1[0])
			xP.append(p4[0])
			yP.append(p4[1])
			yP.append(p3[1])
			yP.append(p2[1])
			yP.append(p1[1])
			yP.append(p4[1])

			xy = numpy.array([p4,p3,p2,p1])

			# add a rectangle
			polygon = mpatches.Polygon(xy, closed=True, color='b', alpha=0.2)
			pylab.gca().add_patch(polygon)
			#pylab.plot(xP,yP, color='k', alpha=0.5)
		"""

        if len(path) > 0:
            xP = []
            yP = []
            for p in path:
                xP.append(p[0])
                yP.append(p[1])

            pylab.plot(xP, yP, color="r", linewidth=2, zorder=2)

        if len(goalPoint) > 0:
            pylab.scatter(
                [
                    goalPoint[0],
                ],
                [
                    goalPoint[1],
                ],
                color="k",
                zorder=3,
            )

        activeHypID = self.mapAlgorithm.activeHypID
        mapHyps = self.mapAlgorithm.mapHyps

        for _hypID, mapHyp in mapHyps.items():
            if len(mapHyp.nodePoses) > 0:
                allSplices = mapHyp.getAllSplices2()
                for sPath in allSplices:
                    path = sPath["skelPath"]

                    xP = []
                    yP = []
                    for p in path:
                        xP.append(p[0])
                        yP.append(p[1])
                    pylab.plot(xP, yP, color="g", linewidth=2, zorder=1)

        if activeHypID is not None:
            pass

        if run_output.plots:
            pylab.gca().invert_yaxis()
            pylab.axis("equal")
            pylab.savefig("navEstimate_%04u.png" % self.navPlotCount)
        self.navPlotCount += 1

    def localizePose(self):

        self.foreNode.saveMap()
        self.backNode.saveMap()

        self.mapAlgorithm.loadNewNode(self.foreNode)
        self.mapAlgorithm.loadNewNode(self.backNode)

        self.localNodes.append(self.foreNode)
        self.localNodes.append(self.backNode)
        # pickled mapper snapshot for debugging; nothing reads it back
        if run_output.plots:
            with open("map_%04u.obj" % self.backNode.nodeID, "wb") as output:
                pickle.dump(self.mapAlgorithm, output, pickle.HIGHEST_PROTOCOL)

    @property
    def numNodes(self):
        return self.mapAlgorithm.numNodes

    def newNode(self, faceDir, travelDir):

        # if self.numNodes > 0:
        #
        # 	if self.currNode.isDirty():
        # 		self.currNode.synch()
        #
        # 	self.currNode.saveToFile()

        if faceDir:
            self.prevForeNode = self.foreNode if self.foreNode != 0 else None
            self.currNode = LocalNode(
                self.body,
                self.numNodes,
                self.pixelSize,
                stabilizePose=self.isStable,
                faceDir=faceDir,
                travelDir=travelDir,
                useBloom=self.args.bloom,
                useBend=self.args.bend,
            )
            self.foreNode = self.currNode
        else:
            self.currNode = LocalNode(
                self.body,
                self.numNodes + 1,
                self.pixelSize,
                stabilizePose=self.isStable,
                faceDir=faceDir,
                travelDir=travelDir,
                useBloom=self.args.bloom,
                useBend=self.args.bend,
            )
            self.backNode = self.currNode

        if self.stablePose is not None:
            self.stablePose.reset()
            self.stablePose.setNode(self.currNode)

    def pairDone(self):
        # pair this last node, and the node before as a paired set for a local pose
        # node1 = self.nodeHash[self.numNodes-1]
        # node2 = self.nodeHash[self.numNodes-2]

        self.foreNode.setPartnerNodeID(self.backNode.nodeID)
        self.backNode.setPartnerNodeID(self.foreNode.nodeID)

    def synch(self):

        self.currNode.synch()

        logger.debug("LocalNode Synched")

        self.isDirty = False

    def correctPosture(self):
        self.currNode.updateCorrectPosture()

    def forceUpdate(self, isForward=True):
        if self.stablePose is not None:
            self.stablePose.setDirection(isForward)
        self.currNode.update()

        nodeID = self.currNode.nodeID
        direction = self.currNode.travelDir

        mapHyp = self.getMaxHyp()

        poseData = deepcopy(mapHyp.poseData)

        if nodeID > 0:
            foreNodeID = self.foreNode.nodeID

            hull1, medial1 = computeHullAxis(foreNodeID, self.foreNode, tailCutOff=False)
            poseData.aHulls[foreNodeID] = hull1
            poseData.medialAxes[foreNodeID] = medial1
            poseData.numLeafs[foreNodeID] = self.foreNode.getNumLeafs()
            poseData.faceDirs[foreNodeID] = self.foreNode.faceDir
            poseData.isBowties[foreNodeID] = self.foreNode.isBowtie
            poseData.medialLongPaths[foreNodeID] = self.foreNode.medialLongPaths
            poseData.correctedPostures[foreNodeID] = self.foreNode.getStableGPACPosture()
            poseData.isNodeFeatureless[foreNodeID] = self.foreNode.getIsFeatureless()
            poseData.frontProbeError[foreNodeID] = self.foreNode.frontProbeError
            poseData.backProbeError[foreNodeID] = self.foreNode.backProbeError
            poseData.travelDirs[foreNodeID] = self.foreNode.travelDir
            poseData.spatialFeatures[foreNodeID] = self.foreNode.spatialFeatures

            if nodeID % 2 == 0 and self.body.has_odometry:
                # the estimate is the odometry since the last reset: no step guess
                self.foreNode.odomDelta = odometryDelta(self.prevForeNode, self.foreNode)
            elif nodeID % 2 == 0:
                estPose0 = mapHyp.getNodePose(nodeID - 2)
                estPose2 = self.foreNode.getGlobalGPACPose()

                newPose2 = getStepGuess(poseData, nodeID - 2, nodeID, estPose0, estPose2, direction)

                self.foreNode.setGPACPose(newPose2)

            if nodeID % 2 == 1 and self.body.has_odometry:
                # the base did not move between the two sweeps of a stop
                self.backNode.setEstPose(self.foreNode.getEstPose())
            elif nodeID % 2 == 1:
                foreNodeID = self.foreNode.nodeID
                backNodeID = self.backNode.nodeID

                hull1, medial1 = computeHullAxis(backNodeID, self.backNode, tailCutOff=False)
                poseData.aHulls[backNodeID] = hull1
                poseData.medialAxes[backNodeID] = medial1
                poseData.numLeafs[backNodeID] = self.backNode.getNumLeafs()
                poseData.faceDirs[backNodeID] = self.backNode.faceDir
                poseData.isBowties[backNodeID] = self.backNode.isBowtie
                poseData.medialLongPaths[backNodeID] = self.backNode.medialLongPaths
                poseData.correctedPostures[backNodeID] = self.backNode.getStableGPACPosture()
                poseData.isNodeFeatureless[backNodeID] = self.backNode.getIsFeatureless()
                poseData.frontProbeError[backNodeID] = self.backNode.frontProbeError
                poseData.backProbeError[backNodeID] = self.backNode.backProbeError
                poseData.travelDirs[backNodeID] = self.backNode.travelDir
                poseData.spatialFeatures[backNodeID] = self.backNode.spatialFeatures

                # the guess process gives a meaningful guess for these node's poses
                # before this, it is meaningless

                estPose2 = self.foreNode.getGlobalGPACPose()
                estPose3 = self.backNode.getGlobalGPACPose()

                supportLine = mapHyp.paths[0]
                newPose3 = getInPlaceGuess(
                    poseData, foreNodeID, backNodeID, estPose2, estPose3, supportLine, direction
                )

                self.backNode.setGPACPose(newPose3)

    def getDistanceToPath(self, point, wayPath):

        pathSpline = SplineFit(wayPath)
        minDist, uVal, uPoint = pathSpline.findClosestPoint(point)

        return minDist

    def update(self, isForward=True):

        self.isDirty = True

        self.stablePose.setDirection(isForward)

        # if the configuration is a stable pose, the maximum displacement is not exceeded
        if self.stablePose.isStable():
            self.currNode.update()
        else:
            pass

    def getNearestPathPoint(self, originPoint):

        newPoint = self.mapAlgorithm.getNearestPathPoint(originPoint)

        return newPoint

    def getMaxHyp(self):

        activeHypID = self.mapAlgorithm.activeHypID
        mapHyps = self.mapAlgorithm.mapHyps

        if activeHypID is not None:
            return mapHyps[activeHypID]

        else:
            for _hypID, mapHyp in mapHyps.items():
                return mapHyp

        raise RuntimeError("getMaxHyp: unexpected state")

    def getMaxPose(self):

        nodeID = self.numNodes - 1

        activeHypID = self.mapAlgorithm.activeHypID
        mapHyps = self.mapAlgorithm.mapHyps

        if activeHypID is not None:
            logger.debug("%s %s", "return active:", nodeID)
            estPose1 = mapHyps[activeHypID].getNodeRawPose(nodeID)

            return estPose1

        else:
            logger.debug("%s %s", "return first:", nodeID)
            for _hypID, mapHyp in mapHyps.items():
                if len(mapHyp.nodePoses) > self.numNodes:
                    return mapHyp.getNodeRawPose(nodeID)

        logger.debug("%s %s", "return currNode.getEstPose():", nodeID)
        return self.currNode.getEstPose()

    def isDestReached(self, dest, wayPath, foreAvg=0.0, backAvg=0.0):

        # - get splice of wayPath

        # - get GPAC of pose
        nodeID = self.numNodes - 1

        self.mapAlgorithm.poseData.aHulls[nodeID]
        medial1 = self.mapAlgorithm.poseData.medialAxes[nodeID]

        estPose1 = self.mapAlgorithm.mapHyps[self.mapAlgorithm.activeHypID].getNodePose(nodeID)

        poseOrigin = Pose(estPose1)

        medialSpline1 = SplineFit(medial1, smooth=0.1)
        points1 = medialSpline1.getUniformSamples(interpAngle=True)

        points1_offset = []
        for p in points1:
            result = poseOrigin.convertLocalOffsetToGlobal(p)
            points1_offset.append(result)

        globalMedialSpline = SplineFit(points1_offset, smooth=0.1)
        globalMedialPoints = globalMedialSpline.getUniformSamples()

        # - get position of both tips
        frontTip = globalMedialPoints[0]
        backTip = globalMedialPoints[-1]
        frontTipPathPoint = self.getNearestPathPoint(frontTip)
        backTipPathPoint = self.getNearestPathPoint(backTip)

        pathSpline = SplineFit(wayPath)
        minDist, uVal, uPoint = pathSpline.findClosestPoint(dest)

        frontMinDist, frontUVal, frontUPoint = pathSpline.findClosestPoint(frontTipPathPoint)
        backMinDist, backUVal, backUPoint = pathSpline.findClosestPoint(backTipPathPoint)

        destDist = pathSpline.dist_u(uVal)
        frontDist = pathSpline.dist_u(frontUVal)
        backDist = pathSpline.dist_u(backUVal)

        frontMag = fabs(destDist - frontDist)
        backMag = fabs(destDist - backDist)

        if frontMag < backMag:
            goalDist = frontMag
        else:
            goalDist = backMag

        if frontMag < 0.8 and foreAvg >= 1.1:
            destReached = True

        if backMag < 0.8 and backAvg >= 1.1:
            destReached = True

        destReached = False
        if frontDist >= destDist and destDist >= backDist:
            # objective achieved!
            destReached = True

        elif frontDist <= destDist and destDist <= backDist:
            # objective achieved!
            destReached = True

        elif goalDist < 0.5:
            # objective achieved!
            destReached = True

        logger.debug(
            "%s %s %s %s %s %s %s",
            "isDestReached:",
            destReached,
            frontMag,
            backMag,
            foreAvg,
            backAvg,
            goalDist,
        )

        return destReached, goalDist

    def computeGraphPath(self, startPose, endPose):

        path = self.mapAlgorithm.computeNavigationPath(startPose, endPose)

        return path

    def getPathLength(self, startPose, endPose, path):

        minI1 = 0
        minDist1 = 1e100
        minI2 = 0
        minDist2 = 1e100
        for i in range(len(path)):
            p0 = path[i]
            dist = sqrt((startPose[0] - p0[0]) ** 2 + (startPose[1] - p0[1]) ** 2)

            if dist < minDist1:
                minDist1 = dist
                minI1 = i

            dist = sqrt((endPose[0] - p0[0]) ** 2 + (endPose[1] - p0[1]) ** 2)

            if dist < minDist2:
                minDist2 = dist
                minI2 = i

        # find distance between minI1 and minI2
        if minI1 < minI2:
            lowIndex = minI1
            highIndex = minI2 + 1
        else:
            lowIndex = minI2
            highIndex = minI1 + 1

        totalDist = 0.0
        for i in range(lowIndex, highIndex - 1):
            p1 = path[i]
            p2 = path[i + 1]

            dist = sqrt((p1[0] - p2[0]) ** 2 + (p1[1] - p2[1]) ** 2)

            totalDist += dist

        return totalDist + minDist1 + minDist2

    def pathTermVisited(self, termID):
        for _hypID, mapHyp in self.mapAlgorithm.mapHyps.items():
            mapHyp.pathTermVisited(termID)

    def selectNextDestination(self):

        if self.isDirty:
            self.synch()

        allTerms = {}
        allTermsVisited = {}
        termToHypID = {}

        # get the termination point and orientation of each path
        for hypID, mapHyp in self.mapAlgorithm.mapHyps.items():
            terms = mapHyp.getPathTerms()
            termsVisited = mapHyp.getPathTermsVisited()

            logger.debug("%s %s", "selectNextDestination for hyp", hypID)
            logger.debug("%s %s", "terms:", terms)
            logger.debug("%s %s", "termsVisited:", termsVisited)

            for key, val in terms.items():
                allTerms[key] = val
                allTermsVisited[key] = termsVisited[key]
                termToHypID[key] = hypID

        logger.debug("%s %s", "allTerms:", allTerms)
        logger.debug("%s %s", "allTermsVisited:", allTermsVisited)

        for k, term in allTerms.items():
            if not allTermsVisited[k]:
                logger.debug("%s %s %s %s", "selecting term", k, "for hyp ID", termToHypID[k])

                self.mapAlgorithm.activeHypID = termToHypID[k]
                return term, k

        # if all terms visited, reset and go to root
        for hypID, mapHyp in self.mapAlgorithm.mapHyps.items():
            mapHyp.resetTerms()

        minDist = 1e100
        minPnt = None
        minTermID = None
        for hypID, mapHyp in self.mapAlgorithm.mapHyps.items():
            terms = mapHyp.getPathTerms()

            for key, val in terms.items():
                rootPoint = mapHyp.rootPoint
                dist = sqrt((rootPoint[0] - val[0]) ** 2 + (rootPoint[1] - val[1]) ** 2)
                if dist < minDist:
                    minDist = dist
                    minPnt = val
                    minTermID = key

        return minPnt, minTermID

    def getDestination(self, termID, termPoint):

        if self.isDirty:
            self.synch()

        allTerms = {}
        allTermsVisited = {}
        termToHypID = {}

        # get the termination point and orientation of each path
        for hypID, mapHyp in self.mapAlgorithm.mapHyps.items():
            terms = mapHyp.getPathTerms()
            termsVisited = mapHyp.getPathTermsVisited()

            logger.debug("%s %s", "selectNextDestination for hyp", hypID)
            logger.debug("%s %s", "terms:", terms)
            logger.debug("%s %s", "termsVisited:", termsVisited)

            for key, val in terms.items():
                allTerms[key] = val
                allTermsVisited[key] = termsVisited[key]
                termToHypID[key] = hypID

        newTermPoint = allTerms[termID]
        return newTermPoint

    def recomputePath(self, termID, termPoint):

        frontierPoint = self.getDestination(termID, termPoint)

        frontPose, backPose = self.body.tip_poses()

        frontPathPoint = self.getNearestPathPoint(frontPose)
        backPathPoint = self.getNearestPathPoint(backPose)
        frontierPathPoint = self.getNearestPathPoint(frontierPoint)

        goalPath1 = self.computeGraphPath(frontPathPoint, frontierPathPoint)
        goalPath2 = self.computeGraphPath(backPathPoint, frontierPathPoint)

        len1 = self.getPathLength(frontPathPoint, frontierPathPoint, goalPath1)
        len2 = self.getPathLength(backPathPoint, frontierPathPoint, goalPath2)

        if len1 > len2:
            wayPoints = [frontierPathPoint]
            wayPaths = [goalPath1]
        else:
            wayPoints = [frontierPathPoint]
            wayPaths = [goalPath2]

        return wayPoints, wayPaths

    def obstCallBack(self, direction):
        self.currNode.obstCallBack(direction)

    def saveLocalMap(self):
        # save the local map
        if self.foreNode != 0:
            self.foreNode.saveMap()

        if self.backNode != 0:
            self.backNode.saveMap()

    def saveState(self):

        self.mapAlgorithm.saveState()

    def getCurrentNode(self):
        return self.currNode

    # FIXME:  Perhaps this should be moved to the PokeWalls behavior since this the only thing
    # that requires it

    def keepStablePose(self):
        self.stablePose.update()
