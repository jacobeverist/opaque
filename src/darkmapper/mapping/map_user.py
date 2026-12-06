import logging
import pickle as pickle
from copy import deepcopy
from math import fabs, sqrt
from typing import Any

import numpy
import pylab

from darkmapper import output as run_output
from darkmapper.estimation.motion import getInPlaceGuess, getStepGuess
from darkmapper.geometry.pose import Pose as GeoPose

from . import bayes_mapper as BayesMapper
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
    def __init__(self, body, truth=None, isStable=False, args: Any = None):
        """``body`` is a ``darkmapper.robot.Body``; ``truth`` a ``darkmapper.robot.GroundTruth``
        or None, read only for evaluation: plots, saved state and the nodes' ground-truth
        poses."""
        self.isStable = isStable
        self.body = body
        self.truth = truth
        self.stablePose = body.stable_pose()

        self.args = args

        walls = truth.walls() if truth is not None else []
        self.mapAlgorithm = BayesMapper.BayesMapper(walls, args=self.args)
        self.mapAlgorithm.poseData.odomNoise = body.odom_noise
        # the nodes of the current stop in sweep order (the first is the anchor), and of the
        # previous stop. The current stop stays until the next one starts after localizePose
        self.stop: list[Any] = []
        self.prevStop: list[Any] = []
        self._stopDone = False

        # LocalNode once the first node exists (0 before)
        self.currNode: Any = 0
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

        # ground truth (walls, actual posture) in black, the estimated posture in blue
        if self.truth is not None:
            for wall in self.truth.walls():
                w = numpy.asarray(wall, dtype=float)
                pylab.plot(w[:, 0], w[:, 1], color="k", alpha=0.5)
            actual = numpy.asarray(self.truth.posture(), dtype=float)
            pylab.plot(actual[:, 0], actual[:, 1], color="k", alpha=0.3, linewidth=4)
        est = self.body.est_posture()
        if est is not None:
            e = numpy.asarray(est, dtype=float)
            pylab.plot(e[:, 0], e[:, 1], color="b", alpha=0.3, linewidth=4)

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

    def stopNode(self, faceDir) -> Any:
        """The current stop's first node facing ``faceDir``, 0 when it has none."""
        return next((n for n in self.stop if n.faceDir == faceDir), 0)

    @property
    def foreNode(self) -> Any:
        return self.stopNode(True)

    @property
    def backNode(self) -> Any:
        return self.stopNode(False)

    def localizePose(self):
        """End the stop: load its nodes into the mapper and integrate them as one stop."""
        for node in self.stop:
            node.saveMap()
        nodeIDs = [self.mapAlgorithm.loadNewNode(node) for node in self.stop]
        self.mapAlgorithm.integrateStop(nodeIDs)
        self.localNodes.extend(self.stop)
        self._stopDone = True
        # pickled mapper snapshot for debugging; nothing reads it back
        if run_output.plots:
            with open("map_%04u.obj" % nodeIDs[-1], "wb") as output:
                pickle.dump(self.mapAlgorithm, output, pickle.HIGHEST_PROTOCOL)

    @property
    def numNodes(self):
        return self.mapAlgorithm.numNodes

    def _addNode(self, faceDir, travelDir, obs=None):
        if self._stopDone:
            self.prevStop, self.stop, self._stopDone = self.stop, [], False
        self.currNode = LocalNode(
            self.body,
            self.numNodes + len(self.stop),
            self.pixelSize,
            stabilizePose=self.isStable,
            faceDir=faceDir,
            travelDir=travelDir,
            useBloom=self.args.bloom,
            useBend=self.args.bend,
            obs=obs,
            truth=self.truth,
        )
        self.stop.append(self.currNode)

    def add_observation(self, obs):
        """Add a completed sweep (a ``darkmapper.robot.Observation``) as a node and guess its
        pose, as ``newNode`` with the sweep's updates and ``forceUpdate`` do. A later sweep of
        the same stop with the same face is added to that face's node: the robot does not move
        during a stop, so it was made in the same frame."""
        node = self.stopNode(obs.face) if not self._stopDone else 0
        if node:
            node.add_sweep(obs)
            return
        self._addNode(obs.face, obs.travel_dir, obs=obs)
        self._guessPose()

    def newNode(self, faceDir, travelDir):
        """Start a node that the robot updates while it moves (the snake)."""
        self._addNode(faceDir, travelDir)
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
        self._guessPose()

    def _guessPose(self):
        """Pose of the current node from the previous pair: odometry, or the step guess for a
        front node and the in-place guess for a back node."""
        nodeID = self.currNode.nodeID
        direction = self.currNode.travelDir

        mapHyp = self.getMaxHyp()

        poseData = deepcopy(mapHyp.poseData)

        if nodeID > 0:
            anchor = self.stop[0]
            self._fillPoseData(poseData, anchor)

            if len(self.stop) == 1 and anchor.odomPose is not None:
                # the estimate is the odometry since the last reset: no step guess
                prevAnchor = self.prevStop[0] if self.prevStop else None
                anchor.odomDelta = odometryDelta(prevAnchor, anchor)
            elif len(self.stop) == 1:
                prevID = self.prevStop[0].nodeID
                estPose0 = mapHyp.getNodePose(prevID)
                estPose2 = anchor.getGlobalGPACPose()

                newPose2 = getStepGuess(poseData, prevID, nodeID, estPose0, estPose2, direction)

                anchor.setGPACPose(newPose2)

            node = self.currNode
            if len(self.stop) > 1 and node.odomPose is not None:
                # the base did not move between the sweeps of a stop
                node.setEstPose(anchor.getEstPose())
            elif len(self.stop) > 1:
                self._fillPoseData(poseData, node)

                # the guess process gives a meaningful guess for these node's poses
                # before this, it is meaningless

                estPose2 = anchor.getGlobalGPACPose()
                estPose3 = node.getGlobalGPACPose()

                supportLine = mapHyp.paths[0]
                newPose3 = getInPlaceGuess(
                    poseData, anchor.nodeID, nodeID, estPose2, estPose3, supportLine, direction
                )

                node.setGPACPose(newPose3)

    @staticmethod
    def _fillPoseData(poseData, node):
        """Copy ``node``'s hull, medial axis and features into ``poseData`` for the guesses."""
        nodeID = node.nodeID
        hull1, medial1 = computeHullAxis(nodeID, node, tailCutOff=False)
        poseData.aHulls[nodeID] = hull1
        poseData.medialAxes[nodeID] = medial1
        poseData.numLeafs[nodeID] = node.getNumLeafs()
        poseData.faceDirs[nodeID] = node.faceDir
        poseData.isBowties[nodeID] = node.isBowtie
        poseData.medialLongPaths[nodeID] = node.medialLongPaths
        poseData.correctedPostures[nodeID] = node.getStableGPACPosture()
        poseData.isNodeFeatureless[nodeID] = node.getIsFeatureless()
        poseData.frontProbeError[nodeID] = node.frontProbeError
        poseData.backProbeError[nodeID] = node.backProbeError
        poseData.travelDirs[nodeID] = node.travelDir
        poseData.spatialFeatures[nodeID] = node.spatialFeatures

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
