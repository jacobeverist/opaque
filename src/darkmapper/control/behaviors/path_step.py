import logging
from copy import copy, deepcopy
from math import fabs, pi, sqrt
from typing import Any

from darkmapper.control.behaviors.adaptive_anchor_curve import AdaptiveAnchorCurve
from darkmapper.control.behaviors.back_concertina_curve import BackConcertinaCurve
from darkmapper.control.behaviors.behavior import Behavior
from darkmapper.control.behaviors.fast_local_curve_fit import FastLocalCurveFit
from darkmapper.control.behaviors.front_anchor_fit import FrontAnchorFit
from darkmapper.control.behaviors.global_curve_fit import GlobalCurveFit
from darkmapper.control.behaviors.global_curve_slide import GlobalCurveSlide
from darkmapper.control.behaviors.hold_transition import HoldTransition
from darkmapper.control.behaviors.voronoi_fit import VoronoiFit

logger = logging.getLogger(__name__)

"""
1.  Check condition in FrontAnchorFit when curve goes beyond joint 0
2.  If joint 0 passed and anchor is loose, start over with higher splice joint
3.  Changing splice joint will shorten tail of BackConcertinaCurve
4.  Add the front anchoring state and then the concertina gait state to behavior control
"""


class PathStep(Behavior):
    def __init__(self, robotParam, probeState, contacts, mapGraph, inversion=1):
        Behavior.__init__(self, robotParam)

        logger.debug("creating PathStep")

        self.numJoints = self.robotParam["numJoints"]
        self.numSegs = self.robotParam["numSegs"]
        self.maxTorque = self.robotParam["maxTorque"]
        self.probeState = probeState

        self.mapGraph = mapGraph
        self.contacts = contacts
        self.frontAnchorFit: Any = 0
        self.concertinaFit: Any = 0

        self.inversion = inversion

        self.compliantTorque = 0.1

        self.direction = True
        self.isInit = False

        self.holdT = HoldTransition(robotParam)

        self.cPoints = []

        self.isJerking = False
        self.jerkingDone = False
        self.jerkAngle: Any = 0
        self.prevJerkAngle = self.jerkAngle
        self.jerkErrors = []
        self.jerkJoint: Any = 0
        self.jerkJoints = [0, 1, 2, 3]
        self.jerkState: Any = 0

        self.errorJoint: Any = 0
        self.errorPose1 = [0.0, 0.0, 0.0]
        self.errorPose2 = [0.0, 0.0, 0.0]
        self.originPose = [0.0, 0.0, 0.0]

        self.nomJerk: Any = 0.0
        self.nomJerks = [0.0, 0.0, 0.0, 0.0]
        self.jerkAngles = [0.0, 0.0, 0.0, 0.0]
        self.jerkAngles2 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        self.prevJerkAngles = [0.0, 0.0, 0.0, 0.0]

        if True:
            self.spliceJoint = 7
        else:
            self.spliceJoint = 31

        self.lastSpliceAngle = 0.0

        self.mask: list[Any] = [0.0 for i in range(0, 40)]
        self.count = 0

        self.frozenJoints: list[Any] = [None for i in range(self.numJoints)]

        self.currPeak = 0

        self.minAmp: Any = 0.0
        self.maxAmp: Any = 0.0
        self.ampInc = 0.04

        self.plotCount = 0

        # flag true when the HoldTransition behavior has completed its behavior, select
        # next transition
        self.transDone = False

        # flag true when all the joints are stable, then step the HoldTransition behavior
        self.refDone = False

        self.frontAnchoringState = True
        self.frontAnchoringDone = False
        self.frontExtending = True
        self.frontExtendDone = False

    def getMask(self):
        return self.mask

    def setPath(self, path):
        logger.debug("%s %s", "setting path: ", path)

        self.path = deepcopy(path)

        self.pathCurve1 = VoronoiFit(deepcopy(self.path))
        self.pathCurve2 = VoronoiFit(deepcopy(self.path))

        logger.debug("creating GlobalCurveFit")
        # self.globalCurveFit = GlobalCurveFit(self.robotParam, self.contacts,
        # self.pathCurve1, localNode = self.mapGraph.currNode)
        self.globalCurveFit = GlobalCurveFit(self.robotParam, self.contacts, self.pathCurve1)

        logger.debug("creating GlobalCurveSlide")
        # self.globalCurveSlide = GlobalCurveSlide(self.robotParam, self.contacts,
        # self.pathCurve2, localNode = self.mapGraph.currNode)
        self.globalCurveSlide = GlobalCurveSlide(self.robotParam, self.contacts, self.pathCurve2)

        result = self.globalCurveSlide.getPathDirection()

        logger.debug("%s %s %s", "received", result, "from globalCurveSlide")

        self.setDirection(result)

    def getDirection(self):
        return self.direction

    def setDirection(self, isForward):

        self.direction = isForward

        logger.debug("%s %s", "setting PathStep direction =", self.direction)

        self.mask = [0.0 for i in range(0, 40)]
        self.count = 0

        self.frontAnchoringState = True
        self.frontAnchoringDone = False
        self.frontExtending = True
        self.frontExtendDone = False

        self.minAmp = 0.0
        self.maxAmp = 0.0
        self.ampInc = 0.04

        self.currPeak = 0
        self.lastSpliceAngle = 0.0

        if self.direction:
            self.spliceJoint = 7
        else:
            self.spliceJoint = 31

        # reset everything
        self.frontAnchorFit = 0
        self.frontCurve: Any = 0
        self.adaptiveCurve: Any = 0
        self.concertinaFit = 0

    def computeCurve(self):

        self.frontCurve = AdaptiveAnchorCurve(4 * pi, self.robotParam["segLength"], self.inversion)

        if self.frontAnchorFit == 0:
            self.frontAnchorFit = FrontAnchorFit(self.robotParam, self.direction, self.spliceJoint)
            self.frontAnchorFit.setCurve(self.frontCurve)
            self.frontAnchorFit.setSpliceJoint(self.spliceJoint)

        else:
            self.frontAnchorFit.setCurve(self.frontCurve)
            self.frontAnchorFit.setSpliceJoint(self.spliceJoint)

        self.adaptiveCurve = BackConcertinaCurve(4 * pi, self.inversion)
        self.adaptiveCurve.setTailLength(2.0)

        if self.concertinaFit == 0:
            self.concertinaFit = FastLocalCurveFit(
                self.robotParam, self.direction, self.adaptiveCurve, 38
            )

            if self.direction:
                self.concertinaFit.setStartNode(self.spliceJoint)
            else:
                self.concertinaFit.setEndNode(self.spliceJoint)
        else:
            self.concertinaFit.setCurve(self.adaptiveCurve)
            if self.direction:
                self.concertinaFit.setStartNode(self.spliceJoint)
            else:
                self.concertinaFit.setEndNode(self.spliceJoint)

        self.frontAnchorFit.step(self.probeState)
        self.concertinaFit.step(self.probeState)

        resultJoints = self.spliceFitJoints()

        # straighten the part of frontAnchorFit that is not actuated
        if self.frontAnchorFit.anterior:
            startNode = 0
            endNode = self.frontAnchorFit.lastJoint
        else:
            startNode = self.frontAnchorFit.lastJoint
            endNode = self.numJoints - 1

        self.globalCurveFit.setBoundaries(startNode, endNode)

        for i in range(startNode, endNode + 1):
            resultJoints[i] = 0.0

        self.globalCurveSlide.reset(self.probeState, resultJoints)

        self.globalCurveSlide.step(self.probeState)
        resultJoints2 = self.globalCurveSlide.getJoints()

        self.globalCurveFit.step(self.probeState)

        self.holdT.reset(self.probeState, resultJoints2)
        self.refDone = False

        self.computeMaskAndOutput()

    def spliceFitJoints(self, isStart=False):

        result: list[Any] = [None for i in range(self.numJoints)]

        if self.frontAnchoringState:
            joints1 = self.frontAnchorFit.getJoints()
        else:
            joints1 = self.frozenJoints

        joints2 = self.concertinaFit.getJoints()

        self.concertinaFit.spliceJoint = self.spliceJoint
        self.concertinaFit.spliceAngle = pi / 180.0 * joints1[self.spliceJoint]

        newJointVal = joints1[self.spliceJoint] + joints2[self.spliceJoint]

        tempJoints = copy(joints1)
        tempJoints[self.spliceJoint] = newJointVal

        jointList = [tempJoints, joints2]

        # merge the joints prioritizing the first to last
        for joints in jointList:
            for i in range(len(joints)):
                if result[i] is None and joints[i] is not None:
                    result[i] = joints[i]

        return result

    def computeAnchorErrors(self):
        numPoses = len(self.errorPoses1)
        xDiff = 0.0
        yDiff = 0.0
        for p in self.errorPoses1:
            xDiff += p[0]
            yDiff += p[1]

        xDiff /= numPoses
        yDiff /= numPoses

        err1 = sqrt(xDiff**2 + yDiff**2)

        err1 = sqrt(self.errorPose1[0] ** 2 + self.errorPose1[1] ** 2)

        numPoses = len(self.errorPoses2)
        xDiff = 0.0
        yDiff = 0.0
        for p in self.errorPoses2:
            xDiff += p[0]
            yDiff += p[1]

        xDiff /= numPoses
        yDiff /= numPoses

        err2 = sqrt(xDiff**2 + yDiff**2)

        err2 = sqrt(self.errorPose2[0] ** 2 + self.errorPose2[1] ** 2)

        numPoses = len(self.errorPoses3)
        xDiff = 0.0
        yDiff = 0.0
        for p in self.errorPoses3:
            xDiff += p[0]
            yDiff += p[1]

        xDiff /= numPoses
        yDiff /= numPoses

        err3 = sqrt(xDiff**2 + yDiff**2)

        return err1, err2, err3

    def doExtendFront(self):

        logger.debug("Extend Front")

        if self.globalCurveSlide.step(self.probeState):
            self.frontExtendDone = True
            self.frontExtending = False

        joints = self.globalCurveSlide.getJoints()

        self.holdT.reset(self.probeState, joints)

    def doFrontAnchor(self):

        stateJoints = self.probeState["joints"]
        cmdJoints = self.probeState["cmdJoints"]
        errors = self.probeState["errors"]

        # compute the maximum error of the joints in the current peak
        anchorJoints = self.frontAnchorFit.getPeakJoints()
        anchorJoints.sort()

        maxError = 0.0
        for j in anchorJoints:
            err = errors[j]
            if fabs(err) > maxError:
                maxError = fabs(err)

        # check for terminating criteria
        currAmp = self.frontCurve.getPeakAmp()
        nextVal = currAmp

        # draw the state of the curve fitting
        # self.drawFit()

        if not self.isJerking:
            # perform amplitude operation here

            # error threshold that determines we have made an anchor contact
            if maxError > 0.3 and self.maxAmp != 0.0:
                # if the difference between amplitudes is < 0.01
                if fabs(self.maxAmp - self.minAmp) < 0.01:
                    # A: Section of snake successfully anchored

                    # set our new peak to solid so we don't recompute its values
                    if self.currPeak != 0:
                        self.currPeak += 2
                        self.minAmp = 0.0
                        self.maxAmp = 0.0

                        nextVal = 0.0
                        self.ampInc = 0.04

                    else:
                        self.isJerking = True

                else:
                    # B: Section of snake experiencing error, now narrow down a tight fit

                    currAmp = self.frontCurve.getPeakAmp()

                    # FIXME:  will these comparisons always work because of floating point error?
                    # FIXME:  if self.minAmp is 0 and currAmp is 0, will
                    # reduce to negative amplitude
                    # error with zero amplitude means that the straight
                    # segments are already under stress
                    if currAmp == self.minAmp:
                        # C:  Overshoot.  Minimum is too high.
                        # Reduce amplitude minimum, set current to maximum

                        # FIXME:  sometimes the amplitude goes below zero.
                        self.minAmp -= self.ampInc

                        # do not allow the amplitude to go negative
                        if self.minAmp < 0.0:
                            self.minAmp = 0.0

                        self.maxAmp = currAmp
                        nextVal = self.minAmp

                    else:
                        # D: Bring amplitude down to minimum, and lower the step size

                        # bring it down to the minimum again
                        nextVal = self.minAmp

                        # cut down the step size
                        self.ampInc /= 2.0

            else:
                # E:  Not experience any error, increase the amplitude by step size

                # error not maxed out, so set min to the current amplitude
                self.minAmp = currAmp

                nextVal = self.minAmp + self.ampInc

                # maximum is the value we just set
                self.maxAmp = nextVal

        # change the amplitude
        # print "setting amp = " , nextVal
        self.frontCurve.setPeakAmp(nextVal)

        if self.isJerking:
            anchorJoints = self.frontAnchorFit.getPeakJoints()
            if len(anchorJoints) > 0:
                if self.direction:
                    maxJoint = max(anchorJoints)
                    self.jerkJoint = maxJoint + 1

                    self.jerkJoints = []
                    for k in range(0, 4):
                        jointNum = maxJoint + k + 1
                        if jointNum > 38:
                            break
                        self.jerkJoints.append(jointNum)

                    self.errorJoint = maxJoint

                else:
                    minJoint = min(anchorJoints)
                    self.jerkJoint = minJoint - 1

                    self.jerkJoints = []
                    for k in range(0, 4):
                        jointNum = minJoint - k - 1
                        if jointNum < 0:
                            break
                        self.jerkJoints.append(jointNum)

                    self.errorJoint = minJoint

                if self.jerkState == 0:
                    self.nomJerk = stateJoints[self.jerkJoint] * 180.0 / pi

                    for k in range(len(self.jerkJoints)):
                        self.nomJerks[k] = stateJoints[self.jerkJoints[k]] * 180.0 / pi

                    self.prevJerkAngle = self.jerkAngle
                    self.jerkAngle = 60

                    for k in range(len(self.jerkJoints)):
                        self.prevJerkAngles[k] = self.jerkAngles[k]
                        self.jerkAngles[k] = 60

                    self.originPoses = []
                    for k in anchorJoints:
                        self.originPoses.append(self.contacts.getAveragePose(k))

                    self.originPose = self.contacts.getAveragePose(self.errorJoint)

                    self.jerkState = 1

                elif self.jerkState == 1:
                    errs = []
                    for k in range(len(self.jerkJoints)):
                        errs.append(stateJoints[self.jerkJoints[k]] - cmdJoints[self.jerkJoints[k]])
                        self.prevJerkAngles[k] = self.jerkAngles[k]

                    self.jerkErrors.append(stateJoints[self.jerkJoint] - cmdJoints[self.jerkJoint])
                    self.prevJerkAngle = self.jerkAngle
                    self.jerkAngle = -60

                    for k in range(len(self.jerkJoints)):
                        self.prevJerkAngles[k] = self.jerkAngles[k]
                        self.jerkAngles[k] = -60

                    self.errorPoses1 = []
                    for k in range(len(anchorJoints)):
                        tempPose = self.contacts.getAveragePose(anchorJoints[k])
                        originPose = self.originPoses[k]
                        self.errorPoses1.append(
                            [
                                tempPose[0] - originPose[0],
                                tempPose[1] - originPose[1],
                                tempPose[2] - originPose[2],
                            ]
                        )

                    tempPose = self.contacts.getAveragePose(self.errorJoint)
                    self.errorPose1 = [
                        tempPose[0] - self.originPose[0],
                        tempPose[1] - self.originPose[1],
                        tempPose[2] - self.originPose[2],
                    ]

                    self.originPoses = []
                    for k in anchorJoints:
                        self.originPoses.append(self.contacts.getAveragePose(k))

                    self.jerkState = 2

                elif self.jerkState == 2:
                    self.jerkErrors.append(stateJoints[self.jerkJoint] - cmdJoints[self.jerkJoint])

                    self.prevJerkAngle = self.jerkAngle
                    self.jerkAngle = 0

                    for k in range(len(self.jerkJoints)):
                        self.prevJerkAngles[k] = self.jerkAngles[k]
                        self.jerkAngles[k] = 0

                    self.errorPoses2 = []
                    for k in range(len(anchorJoints)):
                        tempPose = self.contacts.getAveragePose(anchorJoints[k])
                        originPose = self.originPoses[k]
                        self.errorPoses2.append(
                            [
                                tempPose[0] - originPose[0],
                                tempPose[1] - originPose[1],
                                tempPose[2] - originPose[2],
                            ]
                        )

                    tempPose = self.contacts.getAveragePose(self.errorJoint)
                    self.errorPose2 = [
                        tempPose[0] - self.originPose[0],
                        tempPose[1] - self.originPose[1],
                        tempPose[2] - self.originPose[2],
                    ]

                    self.jerkState = 5
                    self.errorPoses3 = [[0.0, 0.0, 0.0] for i in range(4)]

                elif self.jerkState == 5:
                    self.jerkingDone = True

                    for k in range(len(self.jerkJoints)):
                        self.prevJerkAngles[k] = self.jerkAngles[k]

                    self.jerkState = 0

        if self.isJerking and self.jerkingDone:
            # if the anchor is not secure, lets try it again
            err1, err2, err3 = self.computeAnchorErrors()

            logger.debug("%s %s %s %s", "anchor errors =", err1, err2, err3)

            if False:
                # TODO
                # if the anchor failed, increment the splice joint higher

                # if self.direction:
                # 	self.spliceJoint = 7
                # else:
                # 	self.spliceJoint = 31

                # if we've exhausted too many joints, lets just quit with what we have
                if self.direction and self.spliceJoint >= 15:
                    self.frontAnchoringDone = True
                elif not self.direction and self.spliceJoint <= 23:
                    self.frontAnchoringDone = True

                else:
                    if self.direction:
                        self.spliceJoint += 2
                    else:
                        self.spliceJoint -= 2

                    self.mask = [0.0 for i in range(0, 40)]
                    self.count = 0

                    self.minAmp = 0.0
                    self.maxAmp = 0.0
                    self.ampInc = 0.04
                    self.currPeak = 0

                    self.lastSpliceAngle = 0.0
                    self.frontAnchorFit = 0
                    self.frontCurve = 0
                    self.adaptiveCurve = 0
                    self.concertinaFit = 0

                    self.computeCurve()

            else:
                # Front anchoring is done!
                # we're done with this behavior. go to concertina gait
                self.frontAnchoringDone = True

            # reset everything to default values
            self.minAmp = 0.0
            self.maxAmp = 0.0

            nextVal = 0.0
            self.ampInc = 0.04

            self.isJerking = False
            self.jerkingDone = False

            self.jerkErrors = []

        # reset all torques of the joints to maximum
        for i in range(self.numJoints):
            self.torques[i] = self.maxTorque

        # weaken head joints
        # 30*2.5 is maximum
        anchorJoints = self.frontAnchorFit.getPeakJoints()

        # Lead joints of the snake are weakened when not part of front-anchoring
        if len(anchorJoints) > 0 and self.frontCurve.getPeakAmp() > 0:
            if not self.direction:
                maxJoint = max(anchorJoints)
                for i in range(maxJoint + 1, self.numJoints):
                    if i <= self.numJoints - 1:
                        self.torques[i] = self.compliantTorque
            else:
                minJoint = min(anchorJoints)
                for i in range(0, minJoint - 1):
                    if i <= self.numJoints - 1:
                        self.torques[i] = self.compliantTorque

        # execute the local curve fitting
        self.frontAnchorFit.step(self.probeState)

        # compute the bounds for behavior for global curve fitting
        if self.frontAnchorFit.anterior:
            startNode = 0
            endNode = self.frontAnchorFit.lastJoint
            self.globalCurveFit.setBoundaries(startNode, endNode)
        else:
            startNode = self.frontAnchorFit.lastJoint
            endNode = self.numJoints - 1
            self.globalCurveFit.setBoundaries(startNode, endNode)

        # Set the joints, with joints2 as priority over joints1
        # self.mergeJoints([joints2, joints1])

        resultJoints = self.spliceFitJoints()

        self.holdT.reset(self.probeState, resultJoints)

        if self.isJerking:
            for k in range(len(self.jerkJoints)):
                self.holdT.positions[self.jerkJoints[k]] = self.nomJerks[k] + self.jerkAngles[k]

    def doBackConcertina(self):

        self.transDone = False

        # compute the maximum error of the joints in the current peak
        peakJoints = self.concertinaFit.getPeakJoints(
            self.currPeak
        ) + self.concertinaFit.getPeakJoints(self.currPeak + 1)
        peakJoints.sort()

        errors = self.probeState["errors"]

        maxError = 0.0
        for j in peakJoints:
            err = errors[j]
            if fabs(err) > maxError:
                maxError = fabs(err)

        currAmp = self.adaptiveCurve.getPeakAmp(self.currPeak)
        nextVal = currAmp

        # perform amplitude operation here
        # print "errors:", maxError, errors
        # print self.probeState['joints']
        # print self.probeState['cmdJoints']
        # print "amps before:", self.minAmp, self.maxAmp, self.ampInc, currAmp, nextVal

        # error threshold that determines we have made an anchor contact
        if maxError > 0.3 and self.maxAmp != 0.0:
            # if the difference between amplitudes is < 0.01
            if fabs(self.maxAmp - self.minAmp) < 0.01:
                # A: Section of snake successfully anchored

                # set our new peak to solid so we don't recompute its values
                self.concertinaFit.setSolid(self.currPeak)
                self.concertinaFit.setSolid(self.currPeak + 1)
                self.currPeak += 2
                self.minAmp = 0.0
                self.maxAmp = 0.0

                nextVal = 0.0
                self.ampInc = 0.04

            else:
                # B: Section of snake experiencing error, now narrow down a tight fit

                currAmp = self.adaptiveCurve.getPeakAmp(self.currPeak)

                if currAmp == self.minAmp:
                    # C:  Overshoot.  Minimum is too high.
                    # Reduce amplitude minimum, set current to maximum

                    self.minAmp -= self.ampInc

                    # do not allow the amplitude to go negative
                    if self.minAmp < 0.0:
                        self.minAmp = 0.0

                    self.maxAmp = currAmp
                    nextVal = self.minAmp

                else:
                    # D: Bring amplitude down to minimum, and lower the step size

                    # bring it down to the minimum again
                    nextVal = self.minAmp

                    # cut down the step size
                    self.ampInc /= 2.0

        else:
            # E:  Not experience any error, increase the amplitude by step size

            # error not maxed out, so set min to the current amplitude
            self.minAmp = currAmp

            nextVal = self.minAmp + self.ampInc

            # maximum is the value we just set
            self.maxAmp = nextVal

        # reset all torques of the joints to maximum
        for i in range(self.numJoints):
            self.torques[i] = self.maxTorque

        # stretch tail to remove closed-chain interference
        self.adaptiveCurve.setTailLength(5.0)
        self.adaptiveCurve.setPeakAmp(self.currPeak, nextVal)
        self.adaptiveCurve.setPeakAmp(self.currPeak + 1, nextVal)

        # execute the local curve fitting
        self.concertinaFit.step(self.probeState)

        # weaken the feeder joints
        # 30*2.5 is maximum
        peakJoints = self.concertinaFit.getPeakJoints(self.currPeak + 1)
        if len(peakJoints) > 0:
            if self.direction:
                maxJoint = max(peakJoints)

                for i in range(maxJoint + 2, self.numJoints):
                    if i <= self.numJoints - 1:
                        self.torques[i] = self.compliantTorque
            else:
                minJoint = min(peakJoints)

                for i in range(0, minJoint - 1):
                    if i <= self.numJoints - 1:
                        self.torques[i] = self.compliantTorque

        resultJoints = self.spliceFitJoints()
        self.holdT.reset(self.probeState, resultJoints)

        peakJoints = self.concertinaFit.getPeakJoints(
            self.currPeak
        ) + self.concertinaFit.getPeakJoints(self.currPeak + 1)
        peakJoints.sort()

    def step(self, probeState):
        Behavior.step(self, probeState)

        self.count += 1
        isDone = False

        self.probeState["joints"]
        torques = self.probeState["torques"]

        self.torques = []
        for i in range(0, self.numJoints):
            self.torques.append(torques[i])

        if self.transDone:
            self.transDone = False

            # termination cases
            if not self.frontAnchoringState:
                peakJoints = self.concertinaFit.getPeakJoints(
                    self.currPeak
                ) + self.concertinaFit.getPeakJoints(self.currPeak + 1)
                peakJoints.sort()

                currAmp = self.adaptiveCurve.getPeakAmp(self.currPeak)

                if len(peakJoints) == 0 and self.currPeak != 0:
                    isDone = True
                    logger.debug("terminating caseA")

                elif self.direction and 38 in peakJoints and currAmp > 0.5:
                    isDone = True
                    logger.debug("terminating caseB")

                elif not self.direction and 0 in peakJoints and currAmp > 0.5:
                    isDone = True
                    logger.debug("terminating caseC")

            if isDone:
                joints = probeState["joints"]

                # prevent the back anchor from slithering around or buckling
                if self.direction:
                    for i in range(self.numJoints - 9, self.numJoints - 1):
                        self.holdT.positions[i] = 180.0 / pi * joints[i]
                else:
                    for i in range(0, 6):
                        self.holdT.positions[i] = 180.0 / pi * joints[i]

                self.holdT.step(probeState)

            else:
                if self.frontAnchoringState:
                    if self.frontExtending:
                        logger.debug("Front Extend Step")
                        self.doExtendFront()
                        if self.frontExtendDone:
                            self.frontExtending = False

                    else:
                        logger.debug("Front Anchor Step")
                        self.doFrontAnchor()

                        if self.frontAnchoringDone:
                            self.frontAnchoringDone = False
                            self.frontAnchoringState = False
                            self.frontExtended = False

                            # save the current joints and use them from now on

                            joints = probeState["joints"]

                            # prevent the front anchor from causing error
                            if self.direction:
                                for i in range(0, self.spliceJoint):
                                    self.frozenJoints[i] = 180.0 / pi * joints[i]
                                self.frozenJoints[self.spliceJoint] = (
                                    self.frontAnchorFit.getJoints()[self.spliceJoint]
                                )
                            else:
                                for i in range(self.spliceJoint + 1, self.numJoints):
                                    self.frozenJoints[i] = 180.0 / pi * joints[i]
                                self.frozenJoints[self.spliceJoint] = (
                                    self.frontAnchorFit.getJoints()[self.spliceJoint]
                                )

                else:
                    peakJoints = self.concertinaFit.getPeakJoints(self.currPeak)

                    logger.debug("Concertina Step")
                    self.doBackConcertina()

                self.refDone = False
                self.transDone = self.holdT.step(probeState)

        else:
            # make no movements until all reference nodes are activated
            if self.refDone:
                self.transDone = self.holdT.step(probeState)

        self.computeMaskAndOutput()

        if self.frontCurve.isOutOfSegments(self.frontAnchorFit.lastPosition):
            logger.debug("%s %s", "NOTE: ran out of segments on splice joint", self.spliceJoint)

            # if we've exhausted too many joints, lets just quit with what we have
            if self.direction and self.spliceJoint >= 15:
                self.frontAnchoringDone = True
            elif not self.direction and self.spliceJoint <= 23:
                self.frontAnchoringDone = True
            else:
                if self.direction:
                    self.spliceJoint += 2
                else:
                    self.spliceJoint -= 2

                self.mask = [0.0 for i in range(0, 40)]
                self.count = 0

                self.minAmp = 0.0
                self.maxAmp = 0.0
                self.ampInc = 0.04
                self.currPeak = 0

                self.lastSpliceAngle = 0.0
                self.frontAnchorFit = 0
                self.frontCurve = 0
                self.adaptiveCurve = 0
                self.concertinaFit = 0

                self.computeCurve()

        if isDone:
            self.mask = [0.0 for i in range(0, 40)]
            self.count = 0

            self.frontAnchoringState = True
            self.frontAnchoringDone = False
            self.frontExtending = True
            self.frontExtendDone = False

            self.minAmp = 0.0
            self.maxAmp = 0.0
            self.ampInc = 0.04

            self.currPeak = 0
            self.lastSpliceAngle = 0.0

            if self.direction:
                self.spliceJoint = 7
            else:
                self.spliceJoint = 31

            # reset everything
            self.frontAnchorFit = 0
            self.frontCurve = 0
            self.adaptiveCurve = 0
            self.concertinaFit = 0

            self.computeCurve()

        return isDone

    def computeMaskAndOutput(self):

        anchorJoints = self.frontAnchorFit.getJoints()

        joints = self.holdT.getJoints()

        if self.frontAnchoringState and self.frontExtendDone:
            self.globalCurveFit.step(self.probeState)

            # collect joint settings for both behaviors

            joints2 = self.globalCurveFit.getJoints()

            if self.frontAnchorFit.anterior:
                for p in range(0, self.frontAnchorFit.lastJoint + 1):
                    joints[p] = joints2[p]
            else:
                for p in range(self.frontAnchorFit.lastJoint, self.numJoints):
                    joints[p] = joints2[p]

        self.robotParam["segLength"]

        # Set the joints
        if self.refDone:
            self.mergeJoints([joints])
            # update mask for ContactReference
            for i in range(self.numJoints):
                if (
                    (not self.frontAnchoringState and anchorJoints[i] is not None)
                    or self.concertinaFit.isJointSolid(i)
                    or joints[i] is None
                ):
                    self.mask[i] = 1.0

                    # for activating the back anchor joints when front anchoring or extending
                # elif self.frontAnchoringState and self.direction and i >
                # (self.spliceJoint + 2.0/segLength):
                elif self.frontAnchoringState and self.direction and i > 19:
                    self.mask[i] = 1.0

                # elif self.frontAnchoringState and not self.direction and i <
                # (self.spliceJoint - 2.0/segLength):
                elif self.frontAnchoringState and not self.direction and i < 19:
                    self.mask[i] = 1.0

                else:
                    self.mask[i] = 0.0

        else:
            # transition the masks, and wait for them to be stable, then change the joints

            allActive = True
            # update mask for ContactReference
            for i in range(self.numJoints):
                if (
                    (not self.frontAnchoringState and anchorJoints[i] is not None)
                    or self.concertinaFit.isJointSolid(i)
                    or joints[i] is None
                ):
                    self.mask[i] = 1.0

                    # check if all reference points have been created
                    if not self.contacts.activeRef[i]:
                        allActive = False

                # for activating the back anchor joints when front anchoring or extending
                if self.frontAnchoringState:
                    if self.direction and i > 19:
                        self.mask[i] = 1.0

                        # check if all reference points have been created
                        if not self.contacts.activeRef[i]:
                            allActive = False

                        # add the mask for the inactive portion of the
                        # back concertina gait while front anchoring
                    # elif not self.direction and i < (self.spliceJoint - 2.0/segLength):
                    elif not self.direction and i < 19:
                        self.mask[i] = 1.0

                        # check if all reference points have been created
                        if not self.contacts.activeRef[i]:
                            allActive = False

            if allActive:
                self.refDone = True

    def reset(self, probeState):

        self.probeState = probeState

        # reset everything

        self.frontAnchorFit = 0
        self.frontCurve = 0
        self.computeCurve()

        self.mask = [0.0 for i in range(0, 40)]
        self.count = 0

        self.currPeak = 0
