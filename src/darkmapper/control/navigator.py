import logging
import random
import time
from copy import copy, deepcopy
from enum import IntEnum
from math import sqrt
from typing import Any

from darkmapper.control.behaviors.adaptive_step import AdaptiveStep
from darkmapper.control.behaviors.anchor_transition import AnchorTransition
from darkmapper.control.behaviors.front_extend import FrontExtend
from darkmapper.control.behaviors.hold_position import HoldPosition
from darkmapper.control.behaviors.hold_transition import HoldTransition
from darkmapper.control.behaviors.path_step import PathStep
from darkmapper.control.behaviors.poke_walls import PokeWalls
from darkmapper.control.snake_control import SnakeControl
from darkmapper.estimation.contacts import AverageContacts
from darkmapper.mapping.map_user import MapUser

logger = logging.getLogger(__name__)

random.seed(0)

MAX_NODES = 60


class RunFinished(Exception):
    """Raised when the map has more than max_poses nodes; ends the run (darkmapper.cli.run)."""


class NavState(IntEnum):
    """Global states of the explorer, in the order a step cycle visits them."""

    INIT_ANCHOR = 0
    START_ESTIMATOR = 1
    STABILIZE_REFERENCES = 2
    START_MAPPER = 3
    FRONT_EXTEND = 4
    ADAPTIVE_STEP = 5
    POKE_FORWARD = 6
    REST_AFTER_FORWARD_POKE = 7
    POKE_BACKWARD = 8
    REST_AFTER_BACKWARD_POKE = 9
    PLAN_PATH = 10
    FOLLOW_PATH = 11
    IDLE = 12


class PathState(IntEnum):
    """States of doPathFollow: path steps, with poking and rest between them."""

    START = 0
    PATH_STEP = 1
    POKE_FORWARD = 2
    REST_AFTER_FORWARD_POKE = 3
    POKE_BACKWARD = 4
    REST_AFTER_BACKWARD_POKE = 5


class TestNavigation(SnakeControl):
    # 3 Steps, go right path, go left path, go back to origin
    # compute path at each step

    def __init__(self, probe, drawThings, args):

        SnakeControl.__init__(self)

        # the behavior the current state runs (0 between behaviors); the behavior classes do not
        # share an interface for getMask, getTopJoint, torques and curlErrors
        self.behavior: Any = 0
        self.holdP: Any = 0

        self.drawThings = drawThings
        self.probe = probe

        robotParam = self.probe.robotParam

        self.args = args

        self.maxNumPoses = self.args.max_poses

        self.numJoints = robotParam["numJoints"]

        self.robotParam = self.probe.robotParam

        self.setTimerAliasing(1)

        self.travelDir = True

        # pose estimation
        # the probe has not moved yet: its placement defines the map frame
        self.insertionPose = self.probe.getActualJointPose(19)
        self.contacts = AverageContacts(self.probe, self.insertionPose)
        self.contacts.setTimerAliasing(5)

        # get the probe state
        probeState = self.probe.getProbeState()
        torques = probeState["torques"]

        self.torques = [torques[i] for i in range(self.numJoints)]

        self.frontDivDist = 0.0
        self.backDivDist = 0.0

        self.targetPoint = []

        self.exploreRoot = [0.5, 0.0]
        self.exploreRoot = [-3.5, 0.0]
        self.pathStep = 0

        self.localPathDirection = True
        self.localPathState = PathState.START
        self.localState = 0
        self.globalState = NavState.INIT_ANCHOR
        self.prevTime = 0

        self.stepDist = 0.14

        # error tracking for path-following
        # self.lastDist = 1e100
        self.lastDist1 = 1e100
        self.distCount = 0
        self.targetReached = False
        self.isCollided = False
        self.collisionCount = 0

        self.isAnchored = False

        self.postureCounter = 0

        self.isCapture = False
        self.renderTransition = False

        self.isInitialized = False

        self.globalTimer = 1

        self.termPathID = -1
        self.termPoint = None

        self.inversion = 1

    def grabImage(self):

        inc = 200

        if self.globalTimer % inc == 0:
            self.drawThings.render()

            self.drawThings.saveView("scene%06u.png" % (self.globalTimer / inc))

    def frameStarted(self):

        self.grabImage()

        if self.globalState > 2 and self.globalTimer % 10 == 0:
            pnts = []
            for i in range(self.numJoints):
                pnts.append(self.contacts.getClosestPose(i))
            self.drawThings.renderPoints(pnts)

        self.probe.setAnchor(self.isAnchored)

        # alias the control sequence by some time step
        SnakeControl.frameStarted(self)
        if not self.isStep():
            return

        # get the probe state
        probeState = self.probe.getProbeState()

        state = NavState(self.globalState)
        # the initial anchoring waits two control steps
        if state != NavState.INIT_ANCHOR or self.globalTimer > 2:
            getattr(self, "_global_" + state.name.lower())(probeState)

        for i in range(self.numJoints):
            self.probe.setJointTorque(i, self.torques[i])

    def doInitAnchor(self):
        # get the probe state
        probeState = self.probe.getProbeState()

        # create the first behavior
        if self.localState == 0:
            logger.debug("START:  doInitAnchor()")

            self.behavior = AnchorTransition(self.robotParam, self.inversion)

            self.localState = 1

        # immediately begin running behavior
        if self.localState == 1:
            isDone = self.behavior.step(probeState)
            joints1 = self.behavior.getJoints()

            self.mergeJoints([joints1])

            if isDone:
                self.localState = 0
                self.behavior = 0

                self.isAnchored = True

                logger.debug("FINISH:  doInitAnchor()")
                return True

        return False

    def doFrontExtend(self):
        # get the probe state
        probeState = self.probe.getProbeState()

        # create the first behavior
        if self.localState == 0:
            logger.debug("START:  doFrontExtend()")

            self.lastPose1 = self.contacts.getAveragePose(0)
            self.lastPose2 = self.contacts.getAveragePose(39)

            # extend the front
            self.behavior = FrontExtend(self.robotParam, self.contacts, self.travelDir)
            self.behavior.reset(probeState, self.travelDir)

            # hold the back pose anchor
            self.holdP = HoldPosition(self.robotParam)
            self.holdP.reset(probeState)

            self.localState = 1
            self.isAnchored = False

        elif self.localState == 1:
            # step the main behavior
            isDone = self.behavior.step(probeState)

            # get and merge the joints for the two behaviors
            joints1 = self.holdP.getJoints()
            joints2 = self.behavior.getJoints()
            self.mergeJoints([joints2, joints1])

            val = self.behavior.getMask()
            self.contacts.setMask(val)

            self.contacts.step(probeState)

            if isDone:
                self.topJoint = self.behavior.getTopJoint()

                self.localState = 0
                self.behavior = 0
                self.holdP = 0

                logger.debug("FINISH:  doFrontExtend()")
                return True

        return False

    def doAdaptiveStep(self):
        # get the probe state
        probeState = self.probe.getProbeState()

        if self.localState == 0:
            logger.debug("START:  doAdaptiveStep()")

            self.behavior = AdaptiveStep(
                self.robotParam,
                probeState,
                self.contacts,
                self.mapGraph,
                self.travelDir,
                self.inversion,
            )
            self.behavior.reset(probeState)
            self.behavior.setTopJoint(self.topJoint)

            self.localState = 1
            self.isAnchored = False

        elif self.localState == 1:
            isDone = self.behavior.step(probeState)

            joints2 = self.behavior.getJoints()
            self.mergeJoints([joints2])

            val = self.behavior.getMask()
            self.contacts.setMask(val)

            # set the new torques
            self.torques = [self.behavior.torques[i] for i in range(self.numJoints)]

            for i in range(len(self.torques)):
                if self.torques[i] is None:
                    self.torques[i] = self.probe.maxTorque

            self.contacts.step(probeState)

            if isDone:
                self.behavior = 0
                self.localState = 0

                logger.debug("FINISH:  doAdaptiveStep()")
                return True

        return False

    def doPokeWalls(self, direction):
        # get the probe state
        probeState = self.probe.getProbeState()

        if self.localState == 0:
            logger.debug("START:  doPokeWalls()")

            self.behavior = PokeWalls(
                self.robotParam, self.contacts, direction, self.mapGraph.obstCallBack
            )

            self.localState = 1
            self.isAnchored = True

        elif self.localState == 1:
            isDone = self.behavior.step(probeState)

            joints2 = self.behavior.getJoints()
            self.mergeJoints([joints2])

            # set the new torques
            self.torques = [self.behavior.torques[i] for i in range(self.numJoints)]

            for i in range(len(self.torques)):
                if self.torques[i] is None:
                    self.torques[i] = self.probe.maxTorque

            if self.behavior.hasInitialized():
                self.mapGraph.keepStablePose()

                if self.globalTimer % 20 == 0:
                    self.mapGraph.update(direction)

            if isDone:
                if direction:
                    self.mapGraph.currNode.frontProbeError = self.behavior.curlErrors
                else:
                    self.mapGraph.currNode.backProbeError = self.behavior.curlErrors

                self.behavior = 0
                self.localState = 0

                logger.debug("FINISH:  doPokeWalls()")
                return True

        return False

    def doReturnToRest(self):
        # get the probe state
        probeState = self.probe.getProbeState()

        # create the first behavior
        if self.localState == 0:
            logger.debug("START:  doReturnToRest()")

            self.behavior = HoldTransition(self.robotParam)
            self.behavior.reset(self.restState)

            self.localState = 1
            self.isAnchored = True

            self.torques = [self.probe.maxTorque for i in range(self.numJoints)]

        # immediately begin running behavior
        if self.localState == 1:
            isDone = self.behavior.step(probeState)
            joints1 = self.behavior.getJoints()

            self.mergeJoints([joints1])

            if isDone:
                self.localState = 0
                self.behavior = 0

                logger.debug("FINISH:  doReturnToRest()")
                return True

        return False

    def doPathStep(self, wayPaths, direction):
        # get the probe state
        probeState = self.probe.getProbeState()

        # create the first behavior
        if self.localState == 0:
            logger.debug("%s %s", "START:  doPathStep()", direction)

            # instantiate the behavior
            self.behavior = PathStep(
                self.robotParam, probeState, self.contacts, self.mapGraph, self.inversion
            )

            newPaths = deepcopy(wayPaths)
            if not direction:
                newPaths.reverse()
            self.behavior.setPath(newPaths)
            self.behavior.computeCurve()

            # anchoring turned off
            self.isAnchored = False

            self.localPathDirection = self.behavior.getDirection()

            self.localState = 1

        elif self.localState == 1:
            # step the behavior forward
            isDone = self.behavior.step(probeState)

            # get the joints from the behavior
            joints = self.behavior.getJoints()
            self.mergeJoints([joints])

            # set the new torques
            self.torques = [self.behavior.torques[i] for i in range(self.numJoints)]

            # set the active nodes mask
            val = self.behavior.getMask()
            self.contacts.setMask(val)

            # update the motion model
            self.contacts.step(probeState)

            if isDone:
                self.localState = 0

                # anchoring turned on
                self.isAnchored = True

                self.localState = 0
                self.behavior = 0

                logger.debug("FINISH:  doPathStep()")
                return True

        return False

    def doPathFollow(self, wayPoints, wayPaths):
        # get the probe state
        probeState = self.probe.getProbeState()

        # manage the paths
        return getattr(self, "_path_" + PathState(self.localPathState).name.lower())(
            probeState, wayPoints, wayPaths
        )

    def _global_init_anchor(self, probeState):
        # anchor the robot initially

        isDone = self.doInitAnchor()
        if isDone:
            pass
            self.globalState = NavState.START_ESTIMATOR

    def _global_start_estimator(self, probeState):
        # create the motion model object
        self.contacts = AverageContacts(self.probe, self.insertionPose)

        self.globalState = NavState.STABILIZE_REFERENCES

    def _global_stabilize_references(self, probeState):
        # get stable reference nodes on the snake body
        self.contacts.setMask([1.0 for i in range(self.numJoints)])
        self.contacts.step(probeState)

        if self.contacts.isStable():
            # re-anchor on the estimator's own pose of joint 19 (relative to the insertion pose)
            self.contacts.resetPose(self.contacts.getAveragePose(19))
            logger.debug(
                "%s %s", "startup pose estimate of joint 19:", self.contacts.getAveragePose(19)
            )
            logger.debug(
                "%s %s", "startup pose actual (evaluation only):", self.probe.getActualJointPose(19)
            )
            self.globalState = NavState.START_MAPPER
            self.lastPose1 = self.contacts.getAveragePose(0)
            self.lastPose2 = self.contacts.getAveragePose(39)

    def _global_start_mapper(self, probeState):
        # create the mapping object
        # self.mapGraph = MapGraph(self.probe, self.contacts, isStable = True)
        # self.mapGraph = MapUser(self.probe, self.contacts, isStable = True,
        # self.maxNumPoses, self.numPoseParticles, self.bloomFeature,
        # self.bendFeature)
        self.mapGraph = MapUser(self.probe, self.contacts, isStable=True, args=self.args)
        # self.maxNumPoses, self.numPoseParticles, self.bloomFeature, self.bendFeature)

        self.restState = deepcopy(probeState)

        self.globalState = NavState.FRONT_EXTEND

        self.restState = deepcopy(probeState)

        faceDir = True
        self.mapGraph.newNode(faceDir, self.travelDir)
        self.mapGraph.forceUpdate(faceDir)

        self.contacts.resetPose(self.mapGraph.currNode.getEstPose())
        self.lastPose1 = self.contacts.getAverageSegPose(0)
        self.lastPose2 = self.contacts.getAverageSegPose(39)

        self.isCapture = True

        self.currPose1 = self.contacts.getAverageSegPose(0)

        logger.debug("%s %s", "Start Time:", time.perf_counter())
        self.mapGraph.drawNavigation([], [])

    def _global_front_extend(self, probeState):
        # extend the front of the snake
        isDone = self.doFrontExtend()

        if isDone:
            self.globalState = NavState.ADAPTIVE_STEP

    def _global_adaptive_step(self, probeState):
        # do a concertina gait step
        isDone = self.doAdaptiveStep()

        if isDone:
            self.restState = deepcopy(probeState)

            self.currPose = self.contacts.getAverageSegPose(0)
            deltaDist = sqrt(
                (self.currPose[0] - self.lastPose1[0]) ** 2
                + (self.currPose[1] - self.lastPose1[1]) ** 2
            )
            logger.debug("%s %s", "deltaDist =", deltaDist)

            faceDir = True
            self.mapGraph.newNode(faceDir, self.travelDir)
            self.mapGraph.forceUpdate(faceDir)

            self.contacts.resetPose(self.mapGraph.currNode.getEstPose())
            self.lastPose1 = self.contacts.getAverageSegPose(0)
            self.lastPose2 = self.contacts.getAverageSegPose(39)

            self.globalState = NavState.POKE_FORWARD

            self.isCapture = True

            self.mapGraph.drawNavigation([], [])

    def _global_poke_forward(self, probeState):
        # do a forward poking behavior to sense the environment
        isDone = self.doPokeWalls(True)

        if isDone:
            self.globalState = NavState.REST_AFTER_FORWARD_POKE

    def _global_rest_after_forward_poke(self, probeState):
        # return to the rest position
        isDone = self.doReturnToRest()

        if isDone:
            self.globalState = NavState.POKE_BACKWARD

            self.mapGraph.correctPosture()

            self.mapGraph.drawConstraints()

            faceDir = False
            self.mapGraph.newNode(faceDir, self.travelDir)
            self.mapGraph.forceUpdate(faceDir)

            self.contacts.resetPose(self.mapGraph.currNode.getEstPose())
            self.lastPose1 = self.contacts.getAverageSegPose(0)
            self.lastPose2 = self.contacts.getAverageSegPose(39)

            self.mapGraph.drawNavigation([], [])

    def _global_poke_backward(self, probeState):
        # do a backward poking behavior to sense the environment
        isDone = self.doPokeWalls(False)

        if isDone:
            self.globalState = NavState.REST_AFTER_BACKWARD_POKE

    def _global_rest_after_backward_poke(self, probeState):
        # return to the rest position
        isDone = self.doReturnToRest()

        if isDone:
            logger.debug("%s %s", "Stop Time:", time.perf_counter())

            self.isCapture = False

            self.mapGraph.correctPosture()
            self.mapGraph.pairDone()

            # check for collisions so we know when to stop
            frontSum = 0.0
            logger.debug("%s", self.mapGraph.numNodes)

            frontProbeError = self.mapGraph.foreNode.frontProbeError
            for n in frontProbeError:
                frontSum += n
            foreAvg = frontSum / len(frontProbeError)

            backSum = 0.0
            backProbeError = self.mapGraph.backNode.backProbeError
            for n in backProbeError:
                backSum += n
            backAvg = backSum / len(backProbeError)

            logger.debug("%s %s", "frameStarted: foreAvg =", foreAvg)
            logger.debug("%s %s", "frameStarted: backAvg =", backAvg)
            logger.debug("%s %s", "travelDir =", self.travelDir)

            if self.travelDir:
                if foreAvg >= 1.1:
                    if self.collisionCount >= 1:
                        self.globalState = NavState.PLAN_PATH
                        self.isCollided = True
                        self.collisionCount = 0
                    else:
                        if self.collisionCount == 0:
                            self.inversion *= -1
                        self.globalState = NavState.FRONT_EXTEND
                        self.collisionCount += 1
                else:
                    self.globalState = NavState.FRONT_EXTEND
                    self.collisionCount = 0

            else:
                if backAvg >= 1.1:
                    if self.collisionCount >= 1:
                        self.globalState = NavState.PLAN_PATH
                        self.isCollided = True
                        self.collisionCount = 0
                    else:
                        if self.collisionCount == 0:
                            self.inversion *= -1
                        self.globalState = NavState.FRONT_EXTEND
                        self.collisionCount += 1

                else:
                    self.globalState = NavState.FRONT_EXTEND
                    self.collisionCount = 0

            logger.debug(
                "%s %s %s %s %s %s %s %s",
                "collisionCount =",
                self.collisionCount,
                self.isCollided,
                self.globalState,
                foreAvg,
                backAvg,
                self.inversion,
                self.travelDir,
            )
            self.mapGraph.localizePose()
            self.contacts.resetPose(self.mapGraph.getMaxPose())
            self.lastPose = self.contacts.getAverageSegPose(0)

            self.mapGraph.saveLocalMap()
            self.mapGraph.saveState()
            self.mapGraph.drawConstraints()

            self.mapGraph.drawNavigation([], [])

            if self.mapGraph.numNodes > self.maxNumPoses:
                raise RunFinished()

    def _global_plan_path(self, probeState):
        self.contacts.setCautious(True)
        # select the destination and generate path

        # select the point to go to
        if self.targetPoint == []:
            self.termPoint, self.termPathID = self.mapGraph.selectNextDestination()
            self.wayPoints, self.wayPaths = self.mapGraph.recomputePath(
                self.termPathID, self.termPoint
            )

            # determine if we are already at the destination, otherwise recompute
            dest = self.wayPoints[0]
            wayPath = self.wayPaths[0]

            destReached, goalDist = self.mapGraph.isDestReached(dest, wayPath)
            if destReached:
                self.mapGraph.pathTermVisited(self.termPathID)
                self.termPathID = -1

        else:
            self.termPoint = self.targetPoint
            self.termPathID = -1

        self.termPoint, self.termPathID = self.mapGraph.selectNextDestination()
        self.wayPoints, self.wayPaths = self.mapGraph.recomputePath(self.termPathID, self.termPoint)

        logger.debug("%s %s", "self.wayPoints =", self.wayPoints)
        logger.debug("%s %s", "self.wayPaths =", self.wayPaths)

        self.mapGraph.drawNavigation(self.wayPaths[0], self.wayPoints[0])

        self.globalState = NavState.FOLLOW_PATH

    def _global_follow_path(self, probeState):
        if self.mapGraph.numNodes > self.maxNumPoses:
            raise RunFinished()

        # Instantiate the Path Step behavior and give it the path to follow

        # do the path following behavior
        isDone = self.doPathFollow(self.wayPoints, self.wayPaths)

        if isDone:
            if self.termPathID != -1:
                self.mapGraph.pathTermVisited(self.termPathID)
                self.termPathID = -1
            else:
                # invert our pose so we can hit other junctions
                self.inversion *= -1

            self.restState = deepcopy(probeState)

            if self.isCollided:
                self.travelDir = not self.travelDir
                self.isCollided = False

            self.currPose = self.contacts.getAverageSegPose(0)
            deltaDist = sqrt(
                (self.currPose[0] - self.lastPose1[0]) ** 2
                + (self.currPose[1] - self.lastPose1[1]) ** 2
            )
            logger.debug("%s %s", "deltaDist =", deltaDist)
            faceDir = True
            self.mapGraph.newNode(faceDir, self.travelDir)
            self.mapGraph.forceUpdate(faceDir)
            self.contacts.resetPose(self.mapGraph.currNode.getEstPose())
            self.lastPose1 = self.contacts.getAverageSegPose(0)
            self.lastPose2 = self.contacts.getAverageSegPose(39)
            self.globalState = NavState.POKE_FORWARD
            self.isCapture = True

            self.globalState = NavState.POKE_FORWARD
            self.contacts.setCautious(False)

            self.mapGraph.drawNavigation([], [])

    def _global_idle(self, probeState):
        pass

    def _path_start(self, probeState, wayPoints, wayPaths):
        logger.debug("START:  doPathFollow()")
        self.targetReached = False

        self.localDirection = True

        self.localWayPoints = deepcopy(wayPoints)
        self.localWayPaths = deepcopy(wayPaths)

        logger.debug("%s %s", len(self.localWayPoints), "wayPoints")
        for i in range(len(self.localWayPoints)):
            logger.debug("%s", self.localWayPoints[i])

        self.drawThings.drawPath(self.localWayPaths[0])
        self.drawThings.drawPoints(self.localWayPoints)

        self.currPose1 = self.contacts.getAverageSegPose(0)
        self.currPose2 = self.contacts.getAverageSegPose(39)

        # determine distance to the next way point
        dest = self.localWayPoints[0]
        wayPath = self.localWayPaths[0]

        # - get splice of wayPath
        destReached, goalDist = self.mapGraph.isDestReached(dest, wayPath)

        # - get splice of GPAC, is it the same as wayPaths?
        # - if so, get closest points on wayPath
        # - have either of the tips passed the waypoint?

        self.mapGraph.getNearestPathPoint(self.currPose1)
        self.mapGraph.getNearestPathPoint(self.currPose2)

        # self.frontDivDist = sqrt((self.currPose1[0]-frontPathPoint[0])**2 +
        # (self.currPose1[1]-frontPathPoint[1])**2)
        # self.backDivDist = sqrt((self.currPose2[0]-backPathPoint[0])**2 +
        # (self.currPose2[1]-backPathPoint[1])**2)

        self.lastFrontDivDist = 0.0
        self.lastBackDivDist = 0.0

        self.frontDivDist = self.mapGraph.getDistanceToPath(self.currPose1, self.localWayPaths[0])
        self.backDivDist = self.mapGraph.getDistanceToPath(self.currPose2, self.localWayPaths[0])

        logger.debug(
            "%s %s %s %s %s",
            "path divergence distance:",
            self.frontDivDist,
            self.backDivDist,
            self.lastFrontDivDist,
            self.lastBackDivDist,
        )

        self.lastDist1 = goalDist

        # self.lastDist1 = self.mapGraph.getPathLength(frontPathPoint, dest,
        # self.localWayPaths[0])
        # self.lastDist2 = self.mapGraph.getPathLength(backPathPoint, dest,
        # self.localWayPaths[0])

        # pop the next way point if we are already close to the first one
        # if self.lastDist1 < 0.3:
        if destReached:
            self.localWayPoints = self.localWayPoints[1:]
            self.localWayPaths = self.localWayPaths[1:]

            if len(self.localWayPoints) > 0:
                self.drawThings.drawPath(self.localWayPaths[0])
                self.drawThings.drawPoints(self.localWayPoints)

                # determine distance to the next way point
                dest = self.localWayPoints[0]
                wayPath = self.localWayPaths[0]
                destReached, goalDist = self.mapGraph.isDestReached(dest, wayPath)

                # self.lastDist1 = sqrt((dest[0]-self.currPose1[0])**2 +
                # (dest[1]-self.currPose1[1])**2)
                # self.lastDist2 = sqrt((dest[0]-self.currPose2[0])**2 +
                # (dest[1]-self.currPose2[1])**2)
                # self.lastDist1 =
                # self.mapGraph.getPathLength(frontPathPoint, dest,
                # self.localWayPaths[0])
                # self.lastDist2 =
                # self.mapGraph.getPathLength(backPathPoint, dest,
                # self.localWayPaths[0])

                self.lastFrontDivDist = 0.0
                self.lastBackDivDist = 0.0

                self.frontDivDist = self.mapGraph.getDistanceToPath(
                    self.currPose1, self.localWayPaths[0]
                )
                self.backDivDist = self.mapGraph.getDistanceToPath(
                    self.currPose2, self.localWayPaths[0]
                )
                # self.frontDivDist =
                # sqrt((self.currPose1[0]-frontPathPoint[0])**2 +
                # (self.currPose1[1]-frontPathPoint[1])**2)
                # self.backDivDist =
                # sqrt((self.currPose2[0]-backPathPoint[0])**2 +
                # (self.currPose2[1]-backPathPoint[1])**2)

                logger.debug(
                    "%s %s %s %s %s",
                    "path divergence distance:",
                    self.frontDivDist,
                    self.backDivDist,
                    self.lastFrontDivDist,
                    self.lastBackDivDist,
                )

                self.lastDist1 = goalDist

                logger.debug("%s %s", "lastDist1: ", self.lastDist1)

            else:
                self.targetReached = True
                self.drawThings.drawPath([])
                self.drawThings.drawPoints([])

                # if self.localDirection:
                # 	self.travelDir = self.localPathDirection
                # else:
                # 	self.travelDir = not self.localPathDirection

                return True

        # we are not already there, so turn off the collision flag since we are moving
        self.isCollided = False

        self.distCount = 0
        self.localPathState = PathState.PATH_STEP

        self.backtrackCount = 0
        self.isBacktrack = False

        return False

    def _path_path_step(self, probeState, wayPoints, wayPaths):
        # do a path step on this path
        isDone = self.doPathStep(self.localWayPaths[0], self.localDirection)

        # compute distance to the target destination point
        if self.globalTimer % 10 == 0:
            self.currPose1 = self.contacts.getAverageSegPose(0)
            self.currPose2 = self.contacts.getAverageSegPose(39)
            frontPathPoint = self.mapGraph.getNearestPathPoint(self.currPose1)
            backPathPoint = self.mapGraph.getNearestPathPoint(self.currPose2)

            dest = self.localWayPoints[0]

            dist1 = self.mapGraph.getPathLength(frontPathPoint, dest, self.localWayPaths[0])
            dist2 = self.mapGraph.getPathLength(backPathPoint, dest, self.localWayPaths[0])

            # check if we've crossed the destination
            if dist1 < 0.5 or dist2 < 0.5:
                if not self.targetReached:
                    logger.debug(
                        "%s %s %s %s %s",
                        "target reached at wayPoint:",
                        dest,
                        "with dist1,dist2 =",
                        dist1,
                        dist2,
                    )
                self.targetReached = True

        if isDone:
            self.restState = deepcopy(probeState)

            self.currPose1 = self.contacts.getAverageSegPose(0)
            self.currPose2 = self.contacts.getAverageSegPose(39)

            frontPathPoint = self.mapGraph.getNearestPathPoint(self.currPose1)
            backPathPoint = self.mapGraph.getNearestPathPoint(self.currPose2)

            lastFrontPathPoint = self.mapGraph.getNearestPathPoint(self.lastPose1)
            lastBackPathPoint = self.mapGraph.getNearestPathPoint(self.lastPose2)

            deltaDist1 = self.mapGraph.getPathLength(
                frontPathPoint, lastFrontPathPoint, self.localWayPaths[0]
            )
            deltaDist2 = self.mapGraph.getPathLength(
                backPathPoint, lastBackPathPoint, self.localWayPaths[0]
            )
            logger.debug("%s %s %s", "deltaDist1,deltaDist2 =", deltaDist1, deltaDist2)

            self.localPathState = PathState.POKE_FORWARD

            self.lastPose1 = self.contacts.getAverageSegPose(0)
            self.lastPose2 = self.contacts.getAverageSegPose(39)

            self.currPose1 = copy(self.lastPose1)
            self.currPose2 = copy(self.lastPose2)

            self.lastFrontDivDist = self.frontDivDist
            self.lastBackDivDist = self.backDivDist

            self.frontDivDist = self.mapGraph.getDistanceToPath(
                self.currPose1, self.localWayPaths[0]
            )
            self.backDivDist = self.mapGraph.getDistanceToPath(
                self.currPose2, self.localWayPaths[0]
            )

            # self.frontDivDist =
            # sqrt((self.currPose1[0]-frontPathPoint[0])**2 +
            # (self.currPose1[1]-frontPathPoint[1])**2)
            # self.backDivDist = sqrt((self.currPose2[0]-backPathPoint[0])**2
            # + (self.currPose2[1]-backPathPoint[1])**2)

            logger.debug(
                "%s %s %s %s %s",
                "path divergence distance:",
                self.frontDivDist,
                self.backDivDist,
                self.lastFrontDivDist,
                self.lastBackDivDist,
            )

            # collision detection
            frontSum = 0.0
            frontProbeError = self.mapGraph.foreNode.frontProbeError
            for n in frontProbeError:
                frontSum += n
            foreAvg = frontSum / len(frontProbeError)

            backSum = 0.0
            backProbeError = self.mapGraph.backNode.backProbeError
            for n in backProbeError:
                backSum += n
            backAvg = backSum / len(backProbeError)

            if len(self.localWayPoints) > 0:
                dest = self.localWayPoints[0]

                path = self.localWayPaths[0]

                self.drawThings.drawPath(path)
                self.drawThings.drawPoints(self.localWayPoints)

                destReached, goalDist = self.mapGraph.isDestReached(dest, path, foreAvg, backAvg)

                frontPathPoint = self.mapGraph.getNearestPathPoint(self.currPose1)
                backPathPoint = self.mapGraph.getNearestPathPoint(self.currPose2)

                logger.debug("%s %s %s %s", "distance from", dest, "=", goalDist)

                # better directional detection when more complicated maps
                # check if we're going away from our target
                if goalDist > self.lastDist1:
                    self.distCount += 1
                else:
                    self.distCount = 0

                logger.debug("%s %s", "lastDist1 =", self.lastDist1)
                logger.debug("%s %s", "distCount =", self.distCount)
                self.lastDist1 = goalDist

                if self.isBacktrack:
                    self.backtrackCount += 1
                    if self.backtrackCount > 1:
                        self.isBacktrack = False
                        self.localDirection = not self.localDirection

                elif self.frontDivDist > 1.0 or self.backDivDist > 1.0:
                    logger.debug("%s %s %s", "backtracking:", self.frontDivDist, self.backDivDist)
                    self.isBacktrack = True
                    self.localDirection = not self.localDirection

                    # if we've reached our target after this step, go to next waypoint
                    # if self.targetReached:
                elif destReached:
                    # if there is another way point, set the path and begin
                    self.localWayPoints = self.localWayPoints[1:]
                    self.localWayPaths = self.localWayPaths[1:]

                    if len(self.localWayPoints) > 0:
                        self.targetReached = False
                    else:
                        # all points traveled, end behavior
                        self.localPathState = PathState.START

                        logger.debug("FINISH:  doPathFollow()")
                        self.drawThings.drawPath([])
                        self.drawThings.drawPoints([])

                        if self.localDirection:
                            self.travelDir = self.localPathDirection
                        else:
                            self.travelDir = not self.localPathDirection
                        return True

                    # elif self.distCount >= 2:
                # elif self.distCount >= 1:
                elif False:
                    logger.debug(
                        "%s %s %s %s",
                        "changing direction from",
                        self.localDirection,
                        "to",
                        not self.localDirection,
                    )
                    # if we're going the wrong way, reverse our direction
                    self.localDirection = not self.localDirection
                    self.lastDist1 = 1e100
                    self.distCount = 0

            faceDir = True
            self.mapGraph.newNode(faceDir, self.localPathDirection)
            self.mapGraph.forceUpdate(faceDir)
            self.contacts.resetPose(self.mapGraph.currNode.getEstPose())

            self.mapGraph.drawNavigation(self.localWayPaths[0], self.localWayPoints[0])

            self.lastPose1 = self.contacts.getAverageSegPose(0)
            self.lastPose2 = self.contacts.getAverageSegPose(39)

            self.currPose1 = copy(self.lastPose1)
            self.currPose2 = copy(self.lastPose2)

        return False

    def _path_poke_forward(self, probeState, wayPoints, wayPaths):
        # do a forward poking behavior to sense the environment
        isDone = self.doPokeWalls(True)

        if isDone:
            self.localPathState = PathState.REST_AFTER_FORWARD_POKE

        return False

    def _path_rest_after_forward_poke(self, probeState, wayPoints, wayPaths):
        # return to the rest position
        isDone = self.doReturnToRest()

        if isDone:
            self.mapGraph.correctPosture()
            self.mapGraph.drawConstraints()
            faceDir = False
            self.mapGraph.newNode(faceDir, self.localPathDirection)
            self.mapGraph.forceUpdate(faceDir)

            self.contacts.resetPose(self.mapGraph.currNode.getEstPose())
            self.lastPose1 = self.contacts.getAverageSegPose(0)
            self.lastPose2 = self.contacts.getAverageSegPose(39)

            self.mapGraph.drawNavigation(self.localWayPaths[0], self.localWayPoints[0])

            self.localPathState = PathState.POKE_BACKWARD

        return False

    def _path_poke_backward(self, probeState, wayPoints, wayPaths):
        # do a backward poking behavior to sense the environment
        isDone = self.doPokeWalls(False)

        if isDone:
            self.localPathState = PathState.REST_AFTER_BACKWARD_POKE

        return False

    def _path_rest_after_backward_poke(self, probeState, wayPoints, wayPaths):
        # return to the rest position
        isDone = self.doReturnToRest()

        if isDone:
            self.mapGraph.correctPosture()
            self.mapGraph.pairDone()

            self.localPathState = PathState.PATH_STEP

            frontSum = 0.0
            frontProbeError = self.mapGraph.foreNode.frontProbeError
            for n in frontProbeError:
                frontSum += n
            foreAvg = frontSum / len(frontProbeError)

            backSum = 0.0
            backProbeError = self.mapGraph.backNode.backProbeError
            for n in backProbeError:
                backSum += n
            backAvg = backSum / len(backProbeError)

            logger.debug("%s %s", "PathFollow: foreAvg =", foreAvg)
            logger.debug("%s %s", "PathFollow: backAvg =", backAvg)

            self.mapGraph.localizePose()
            self.contacts.resetPose(self.mapGraph.getMaxPose())
            self.lastPose1 = self.contacts.getAverageSegPose(0)
            self.lastPose2 = self.contacts.getAverageSegPose(39)

            self.mapGraph.saveLocalMap()
            self.mapGraph.saveState()
            self.mapGraph.drawConstraints()

            # map state hypothesis no longer active, terminate path following
            if self.mapGraph.mapAlgorithm.activeHypID is None:
                self.mapGraph.drawNavigation([], [])
                return True

            try:
                self.localWayPoints, self.localWayPaths = self.mapGraph.recomputePath(
                    self.termPathID, self.termPoint
                )
            except Exception:
                # we lost our destination from the map
                self.mapGraph.drawNavigation(self.localWayPaths[0], self.localWayPoints[0])
                self.targetReached = True
                self.termPathID = -1
                return True

            self.mapGraph.drawNavigation(self.localWayPaths[0], self.localWayPoints[0])

            if self.mapGraph.numNodes > self.maxNumPoses:
                raise RunFinished()

        return False
