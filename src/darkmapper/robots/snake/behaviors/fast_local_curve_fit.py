from copy import copy
from math import cos, pi, sin, sqrt
from typing import Any

from numpy import arange

from darkmapper.errors import InvariantError, NoSolutionError
from darkmapper.mapping.functions import LeftOnEdge
from darkmapper.robots.snake.behaviors.behavior import Behavior

fastLocalNodeCount = 0


class FastLocalCurveFit(Behavior):
    def __init__(self, robotParam, anterior=True, curve: Any = 0, cutoff=19):
        global fastLocalNodeCount

        Behavior.__init__(self, robotParam)

        self.numJoints = robotParam["numJoints"]
        self.numSegs = self.robotParam["numSegs"]
        self.segLength = self.robotParam["segLength"]

        self.startNode: Any = 0
        self.endNode = 39

        self.curve = curve

        # anterior or posterior
        self.anterior = anterior

        self.rootNode = cutoff

        # whether peaks are solid or not
        self.solid = [False for i in range(30)]

        # the commanded angles for solid joints, None if joint is not solid
        self.solidJoints: list[Any] = [None for i in range(0, 39)]

        # the actual angles for solid joints, None if joint is not solid
        self.solidCompJoints: list[Any] = [None for i in range(0, 39)]

        # joints classified according to their solid index, does not change
        self.solidJointClasses = [[] for i in range(30)]

        # location of joint origin of commanded in curve space, does not change
        self.solidJointPositions: list[Any] = [None for i in range(0, 39)]

        # classification of joints into peak indices, updated every step
        self.jointClasses = [[] for i in range(30)]
        self.jointErrorClasses = [[] for i in range(30)]

        # last round setting of joint angles and origins
        self.jointPositions: list[Any] = [None for i in range(0, 39)]
        self.jointAngles: list[Any] = [None for i in range(0, 39)]

        self.plotCount = 0

        self.spliceJoint = 0
        self.spliceAngle = 0.0

        """
		# There are 2 possibilities to how the local fit is computed
		# if we assume that the curve is always on the extrema, and never the interior of the snake
		# Front half:
		#    - rooted at tip
		# Back Half
		#    - rooted at tip
		"""

        # nodes for drawing purposes
        self.nodeCount = fastLocalNodeCount
        fastLocalNodeCount += 1
        self.childNodes = []
        self.childEntities = []

        self.parentNode = 0

    def setStartNode(self, node):
        self.startNode = node

    def setEndNode(self, node):
        self.endNode = node

    def setCurve(self, curve):
        self.curve = curve

    def setBoundaries(self, startNode, endNode):
        self.startNode = startNode
        self.endNode = endNode

    def getPeakJoints(self, index):
        return self.jointClasses[index]

    def isJointSolid(self, joint):
        peakIndex = -1

        # We haven't initialized the solid joint classes yet, return false
        if len(self.solidJointClasses[0]) == 0:
            return False

        for i in range(len(self.solidJointClasses)):
            if self.solidJointClasses[i].count(joint) > 0:
                peakIndex = i
                break

        if peakIndex == -1:
            return False
        else:
            if self.solid[peakIndex + 1]:
                return True
            else:
                if self.anterior:
                    maxJoint = max(self.solidJointClasses[peakIndex])
                    if maxJoint != joint:
                        return True
                    else:
                        return False
                else:
                    minJoint = min(self.solidJointClasses[peakIndex])
                    if minJoint != joint:
                        return True
                    else:
                        return False

    def getSolidIndex(self, joint):
        peakIndex = -1

        # We haven't initialized the solid joint classes yet, return false
        if len(self.solidJointClasses[0]) == 0:
            return False

        for i in range(len(self.solidJointClasses)):
            if self.solidJointClasses[i].count(joint) > 0:
                peakIndex = i

        if peakIndex == -1:
            raise InvariantError("getSolidIndex: peakIndex == -1")
        else:
            return peakIndex

    def setSolid(self, index):

        stateJoints = self.probeState["joints"]

        joints = self.getPeakJoints(index)

        if len(joints) == 0:
            return

        self.solid[index] = True

        for i in joints:
            self.solidJoints[i] = pi / 180.0 * self.getJoints()[i]
            # self.solidJoints[i] = cmdJoints[i)

            self.solidCompJoints[i] = stateJoints[i]

            if i == self.spliceJoint:
                self.solidCompJoints[i] -= self.spliceAngle

            self.solidJointClasses[index].append(i)
            self.solidJointPositions[i] = copy(self.jointPositions[i])

        # don't set the previous joint solid if it's not part of this curve
        if index > 0:
            if self.anterior:
                # now set the maximum joint of the previous peak
                minJoint = min(joints) - 1
                if minJoint >= 0:
                    self.solidJoints[minJoint] = pi / 180.0 * self.getJoints()[minJoint]
                    # self.solidJoints[minJoint] = cmdJoints[minJoint)

                    self.solidCompJoints[minJoint] = stateJoints[minJoint]
                    if minJoint == self.spliceJoint:
                        self.solidCompJoints[minJoint] -= self.spliceAngle

                    # print "setting solid joint", minJoint,
                    # stateJoints[minJoint), self.solidCompJoints[minJoint]

                    self.solidJointPositions[minJoint] = copy(self.jointPositions[minJoint])

            else:
                # now set the maximum joint of the previous peak
                maxJoint = max(joints) + 1
                if maxJoint <= self.numJoints - 1:
                    self.solidJoints[maxJoint] = pi / 180.0 * self.getJoints()[maxJoint]
                    # self.solidJoints[maxJoint] = cmdJoints[maxJoint)

                    self.solidCompJoints[maxJoint] = stateJoints[maxJoint]
                    if maxJoint == self.spliceJoint:
                        self.solidCompJoints[maxJoint] -= self.spliceAngle

                    # print "setting solid joint", maxJoint,
                    # stateJoints[maxJoint), self.solidCompJoints[maxJoint]

                    self.solidJointPositions[maxJoint] = copy(self.jointPositions[maxJoint])

    def classifyJoints(self):

        self.jointClasses = [[] for i in range(30)]
        self.jointErrorClasses = [[] for i in range(30)]

        for i in range(len(self.jointPositions)):
            pos = self.jointPositions[i]

            # don't classify an unfitted joint
            if pos is None:
                continue

            ampIndex = -1

            # determine classification index
            # if pos[0] < 3.0*self.curve.ampSpacing/2.0:
            # 	ampIndex = 0
            # else:
            # 	ampIndex = int((pos[0] - self.curve.ampSpacing/2.0) / self.curve.ampSpacing)

            if pos[0] >= self.curve.getHeadLength():
                for j in range(len(self.curve.infPoints)):
                    infX = self.curve.infPoints[j]
                    if pos[0] < infX:
                        ampIndex = j
                        break

            # save this classification
            # print "appending", i, "to ampIndex=", ampIndex
            if ampIndex >= 0:
                self.jointClasses[ampIndex].append(i)

                errIndex = int(pos[0] / self.curve.ampSpacing)
                self.jointErrorClasses[errIndex].append(i)

    def forwardFit(self):

        # origin is at the tip of segment 0, so we need to set the joint center to -self.segLength
        originPose = [0.0, 0.0, 0.0]

        minJoint = 0
        maxJoint = self.rootNode

        if minJoint < self.startNode:
            minJoint = self.startNode
        if maxJoint > self.endNode:
            maxJoint = self.endNode

        # indices
        ind = list(range(minJoint, maxJoint + 1))

        maxU = 0.0

        # positions and angles of the joints computed for this step
        self.jointPositions = [None for i in range(self.numJoints)]
        self.jointAngles = [None for i in range(self.numJoints)]

        radius = self.segLength
        breakFromFit = False

        for currJoint in ind:
            crossOvers = []

            self.jointPositions[currJoint] = originPose

            if self.isJointSolid(currJoint):
                # this is a solid joint
                solidIndex = self.getSolidIndex(currJoint)
            else:
                # not a solid joint
                solidIndex = -1

            # 2 peaks in a row must be solid before we re-use old data
            # this is to allow segments spanning two neighboring peaks to adjust freely
            if solidIndex >= 0 and self.solid[solidIndex]:
                # set to actual angle
                self.setJoint(currJoint, self.solidCompJoints[currJoint] * 180.0 / pi)

                # theoretical angle
                sampAngle = self.solidJoints[currJoint]

                totalAngle = originPose[2] - sampAngle
                xTotal = originPose[0] + self.segLength * cos(totalAngle)
                zTotal = originPose[1] + self.segLength * sin(totalAngle)
                pnt = [xTotal, zTotal, totalAngle]
                originPose = pnt

                self.jointAngles[currJoint] = sampAngle

            else:
                self.foo = 0

                samples = []
                localMin = 1e10
                localAng = 0

                for angle in arange(-150, 150, 1.0):
                    # looking for cross over events, distance passes threshold of radius
                    sampAngle = angle * pi / 180.0

                    totalAngle = originPose[2] - sampAngle
                    xTotal = originPose[0] + self.segLength * cos(totalAngle)
                    zTotal = originPose[1] + self.segLength * sin(totalAngle)
                    pnt = [xTotal, zTotal, totalAngle]

                    if pnt[0] >= originPose[0]:
                        # min, u, curvePoint =
                        # self.curve.findClosestPoint(pnt,
                        # xNotLessThan=originPose[0])

                        try:
                            curvePoint = self.curve.computeX(pnt, xNotLessThan=originPose[0])

                            dist = sqrt(
                                (curvePoint[0] - originPose[0]) ** 2
                                + (curvePoint[1] - originPose[1]) ** 2
                            )

                            pntDist = sqrt(
                                (curvePoint[0] - pnt[0]) ** 2 + (curvePoint[1] - pnt[1]) ** 2
                            )
                            if pntDist < localMin:
                                localMin = pntDist
                                localAng = sampAngle

                            samples.append([sampAngle, pnt, dist, curvePoint])

                            if len(samples) > 1:
                                # check if this is a true cross over
                                dist1 = samples[-1][2]
                                dist2 = samples[-2][2]
                                edge = [samples[-1][3], samples[-2][3]]
                                pnt1 = samples[-1][1]
                                pnt2 = samples[-2][1]
                                avgPoint = [(pnt2[0] + pnt1[0]) / 2.0, (pnt2[1] + pnt1[1]) / 2.0]

                                if dist1 > radius and dist2 < radius:
                                    if LeftOnEdge(edge, pnt1) and not LeftOnEdge(edge, pnt2):
                                        crossOvers.append(
                                            [samples[-1][0], samples[-2][0], avgPoint]
                                        )
                                    elif not LeftOnEdge(edge, pnt1) and LeftOnEdge(edge, pnt2):
                                        crossOvers.append(
                                            [samples[-1][0], samples[-2][0], avgPoint]
                                        )

                                elif dist1 < radius and dist2 > radius:
                                    if LeftOnEdge(edge, pnt1) and not LeftOnEdge(edge, pnt2):
                                        crossOvers.append(
                                            [samples[-1][0], samples[-2][0], avgPoint]
                                        )
                                    elif not LeftOnEdge(edge, pnt1) and LeftOnEdge(edge, pnt2):
                                        crossOvers.append(
                                            [samples[-1][0], samples[-2][0], avgPoint]
                                        )

                        except NoSolutionError:  # computeX: x past the end of the curve
                            # x point is beyond curve range
                            # breaking assumption only works if tail is straight
                            # print "exception"
                            # traceback.print_exc()
                            breakFromFit = True
                            break

                if breakFromFit:
                    break

                if len(crossOvers) == 0:
                    crossOvers.append([1.0 * pi / 180.0 + localAng, -1.0 * pi / 180.0 + localAng])

                # if no crossover event, take the minimal distance and search the neighborhood

                samples2 = []
                candidates = []
                for events in crossOvers:
                    angle1 = events[0] * 180.0 / pi
                    angle2 = events[1] * 180.0 / pi
                    if angle1 > angle2:
                        tempAngle = angle1
                        angle1 = angle2
                        angle2 = tempAngle

                    minDist = 1e100
                    candidate = []

                    for angle in arange(angle1, angle2, 0.1):
                        sampAngle = angle * pi / 180.0
                        totalAngle = originPose[2] - sampAngle
                        xTotal = originPose[0] + self.segLength * cos(totalAngle)
                        zTotal = originPose[1] + self.segLength * sin(totalAngle)
                        pnt = [xTotal, zTotal, totalAngle]

                        if pnt[0] > originPose[0]:
                            min, u, curvePoint = self.curve.findClosestPoint(
                                pnt, xNotLessThan=originPose[0]
                            )
                            samples2.append([sampAngle, pnt, min, u, curvePoint])

                            if minDist > min:
                                minDist = min
                                candidate = [sampAngle, pnt, min, u, curvePoint]

                    candidates.append(candidate)

                # 4. find closest of all these points and select it for the servo position

                # select the point with lowest x
                min_i = -1
                minX = 1e100
                for i in range(len(candidates)):
                    pnt = candidates[i][1]

                    if minX > pnt[0]:
                        minX = pnt[0]
                        min_i = i

                # new servo position and segment end set to new origin
                newServo = candidates[min_i][0] * 180.0 / pi
                newOrigin = candidates[min_i][1]

                # determine if we've reached the end of the curve
                if candidates[min_i][3] >= maxU:
                    maxU = candidates[min_i][3]

                    if maxU == 1.0:
                        pass

                originPose = newOrigin

                # 5. kinematically update the frame of reference for the next
                # joint and go to 1 for joint i+1
                if maxU != 1.0:
                    self.setJoint(currJoint, newServo)
                    self.jointAngles[currJoint] = newServo * pi / 180.0
                else:
                    break

        # position of last joint iterated through
        # ind is never empty
        self.jointPositions[currJoint] = originPose  # pyright: ignore[reportPossiblyUnboundVariable]

        # now classify the joints to their assigned peaks
        self.classifyJoints()

    # this code has been modified and the changes are untested

    def backwardFit(self):

        # origin is at the tip of segment 39
        originPose = [0.0, 0.0, pi]

        # indices
        minJoint = 0
        maxJoint = self.rootNode

        if minJoint < self.startNode:
            minJoint = self.startNode
        if maxJoint > self.endNode:
            maxJoint = self.endNode

        ind = list(range(minJoint, maxJoint + 1))
        ind.reverse()

        maxU = 0.0

        # positions and angles of the joints computed for this step
        self.jointPositions = [None for i in range(self.numJoints)]
        self.jointAngles = [None for i in range(self.numJoints)]

        radius = self.segLength
        breakFromFit = False

        for currJoint in ind:
            crossOvers = []

            self.jointPositions[currJoint] = originPose

            if self.isJointSolid(currJoint):
                # this is a solid joint
                solidIndex = self.getSolidIndex(currJoint)
            else:
                # not a solid joint
                solidIndex = -1

            # 2 peaks in a row must be solid before we re-use old data
            # this is to allow segments spanning two neighoring peaks to adjust freely
            if solidIndex >= 0 and self.solid[solidIndex]:
                # if False:
                # set to actual angle
                self.setJoint(currJoint, self.solidCompJoints[currJoint] * 180.0 / pi)

                # theoretical angle
                sampAngle = self.solidJoints[currJoint]

                totalAngle = originPose[2] + sampAngle
                xTotal = originPose[0] - self.segLength * cos(totalAngle)
                zTotal = originPose[1] - self.segLength * sin(totalAngle)
                pnt = [xTotal, zTotal, totalAngle]
                originPose = pnt

                self.jointAngles[currJoint] = sampAngle

            else:
                self.foo = 0

                samples = []
                localMin = 1e10
                localAng = 0

                for angle in arange(-150, 150, 1.0):
                    # looking for cross over events, distance passes threshold of radius
                    sampAngle = angle * pi / 180.0

                    totalAngle = originPose[2] + sampAngle
                    xTotal = originPose[0] - self.segLength * cos(totalAngle)
                    zTotal = originPose[1] - self.segLength * sin(totalAngle)
                    pnt = [xTotal, zTotal, totalAngle]

                    if pnt[0] >= originPose[0]:
                        try:
                            curvePoint = self.curve.computeX(pnt, xNotLessThan=originPose[0])

                            dist = sqrt(
                                (curvePoint[0] - originPose[0]) ** 2
                                + (curvePoint[1] - originPose[1]) ** 2
                            )

                            pntDist = sqrt(
                                (curvePoint[0] - pnt[0]) ** 2 + (curvePoint[1] - pnt[1]) ** 2
                            )
                            if pntDist < localMin:
                                localMin = pntDist
                                localAng = sampAngle

                            samples.append([sampAngle, pnt, dist, curvePoint])

                            if len(samples) > 1:
                                # check if this is a true cross over
                                dist1 = samples[-1][2]
                                dist2 = samples[-2][2]
                                edge = [samples[-1][3], samples[-2][3]]
                                pnt1 = samples[-1][1]
                                pnt2 = samples[-2][1]
                                avgPoint = [(pnt2[0] + pnt1[0]) / 2.0, (pnt2[1] + pnt1[1]) / 2.0]

                                if dist1 > radius and dist2 < radius:
                                    if LeftOnEdge(edge, pnt1) and not LeftOnEdge(edge, pnt2):
                                        crossOvers.append(
                                            [samples[-1][0], samples[-2][0], avgPoint]
                                        )
                                    elif not LeftOnEdge(edge, pnt1) and LeftOnEdge(edge, pnt2):
                                        crossOvers.append(
                                            [samples[-1][0], samples[-2][0], avgPoint]
                                        )

                                elif dist1 < radius and dist2 > radius:
                                    if LeftOnEdge(edge, pnt1) and not LeftOnEdge(edge, pnt2):
                                        crossOvers.append(
                                            [samples[-1][0], samples[-2][0], avgPoint]
                                        )
                                    elif not LeftOnEdge(edge, pnt1) and LeftOnEdge(edge, pnt2):
                                        crossOvers.append(
                                            [samples[-1][0], samples[-2][0], avgPoint]
                                        )

                        except NoSolutionError:  # computeX: x past the end of the curve
                            # x point is beyond curve range
                            # breaking assumption only works if tail is straight
                            breakFromFit = True
                            break

                if breakFromFit:
                    break

                if len(crossOvers) == 0:
                    crossOvers.append([1.0 * pi / 180.0 + localAng, -1.0 * pi / 180.0 + localAng])

                # if no crossover event, take the minimal distance and search the neighborhood

                samples2 = []
                candidates = []
                for events in crossOvers:
                    angle1 = events[0] * 180.0 / pi
                    angle2 = events[1] * 180.0 / pi
                    if angle1 > angle2:
                        tempAngle = angle1
                        angle1 = angle2
                        angle2 = tempAngle

                    minDist = 1e100
                    candidate = []

                    for angle in arange(angle1, angle2, 0.1):
                        sampAngle = angle * pi / 180.0
                        totalAngle = originPose[2] + sampAngle
                        xTotal = originPose[0] - self.segLength * cos(totalAngle)
                        zTotal = originPose[1] - self.segLength * sin(totalAngle)

                        pnt = [xTotal, zTotal, totalAngle]

                        if pnt[0] > originPose[0]:
                            min, u, curvePoint = self.curve.findClosestPoint(
                                pnt, xNotLessThan=originPose[0]
                            )
                            samples2.append([sampAngle, pnt, min, u, curvePoint])

                            if minDist > min:
                                minDist = min
                                candidate = [sampAngle, pnt, min, u, curvePoint]

                    candidates.append(candidate)

                # 4. find closest of all these points and select it for the servo position

                # select the point with lowest x
                min_i = -1
                minX = 1e100
                for i in range(len(candidates)):
                    pnt = candidates[i][1]

                    if minX > pnt[0]:
                        minX = pnt[0]
                        min_i = i

                # new servo position and segment end set to new origin
                newServo = candidates[min_i][0] * 180.0 / pi
                newOrigin = candidates[min_i][1]

                if candidates[min_i][3] >= maxU:
                    maxU = candidates[min_i][3]

                    if maxU == 1.0:
                        pass

                originPose = newOrigin

                # 5. kinematically update the frame of reference for the next
                # joint and go to 1 for joint i+1
                if maxU != 1.0:
                    self.setJoint(currJoint, newServo)
                    self.jointAngles[currJoint] = newServo * pi / 180.0
                else:
                    break

        # position of last joint iterated through
        # ind is never empty
        self.jointPositions[currJoint] = originPose  # pyright: ignore[reportPossiblyUnboundVariable]

        # now classify the joints to their assigned peaks
        self.classifyJoints()

    def step(self, probeState):
        Behavior.step(self, probeState)

        if not self.isStep():
            return False

        if self.startNode == -1 or self.endNode == -1:
            return False

        self.resetJoints()

        # load the angles of the solid joints

        if self.anterior:
            self.forwardFit()

        else:
            self.backwardFit()

        self.plotCount += 1

        return False
