import math
from math import cos, pi, sin, sqrt
from typing import Any

from numpy import arange

from darkmapper.errors import NoSolutionError
from darkmapper.mapping.functions import LeftOnEdge
from darkmapper.robots.snake.behaviors.behavior import Behavior

fastLocalNodeCount = 0


class FrontAnchorFit(Behavior):
    def __init__(self, robotParam, anterior=True, spliceJoint=19):
        global fastLocalNodeCount

        Behavior.__init__(self, robotParam)

        self.numSegs = self.robotParam["numSegs"]
        self.numJoints = self.robotParam["numJoints"]
        self.segLength = self.robotParam["segLength"]

        # anterior or posterior
        self.anterior = anterior

        if self.anterior:
            self.startNode: Any = 0
            self.endNode = spliceJoint
        else:
            self.startNode = spliceJoint
            self.endNode = self.numJoints - 1

        self.curve: Any = 0

        self.lastPosition = [0.0, 0.0, 0.0]
        self.lastJoint: Any = 0

    def setSpliceJoint(self, spliceJoint):

        if self.anterior:
            self.startNode = 0
            self.endNode = spliceJoint
        else:
            self.startNode = spliceJoint
            self.endNode = self.numJoints - 1

    def setCurve(self, curve):
        self.curve = curve

    def setBoundaries(self, startNode, endNode):
        self.startNode = startNode
        self.endNode = endNode
        self.centerNode = endNode - math.floor(endNode - startNode) / 2

    def getPeakJoints(self):
        # if self.endNode > self.startNode:
        # 	return range(self.startNode, self.endNode+1)
        # else:
        # 	return range(self.endNode, self.startNode+1)
        joints = []

        for i in range(self.startNode, self.endNode + 1):
            pos = self.jointPositions[i]

            # don't classify an unfitted joint
            if pos is None:
                continue

            p1 = self.curve.controlA["p1"]

            if pos[0] < p1[0]:
                joints.append(i)

        return joints

    def forwardFit(self):

        # origin is at the tip of segment 39
        originPose = [0.0, 0.0, pi]

        # indices
        minJoint = 0
        maxJoint = self.numJoints - 1

        if minJoint < self.startNode:
            minJoint = self.startNode
        if maxJoint > self.endNode:
            maxJoint = self.endNode

        ind = list(range(minJoint, maxJoint + 1))
        ind.reverse()

        maxU = 0.0

        # positions and angles of the joints computed for this step
        self.jointPositions: list[Any] = [None for i in range(self.numJoints)]
        self.jointAngles: list[Any] = [None for i in range(self.numJoints)]

        radius = self.segLength
        breakFromFit = False

        for currJoint in ind:
            self.lastJoint = currJoint

            crossOvers = []

            self.jointPositions[currJoint] = originPose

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
                                    crossOvers.append([samples[-1][0], samples[-2][0], avgPoint])
                                elif not LeftOnEdge(edge, pnt1) and LeftOnEdge(edge, pnt2):
                                    crossOvers.append([samples[-1][0], samples[-2][0], avgPoint])

                            elif dist1 < radius and dist2 > radius:
                                if LeftOnEdge(edge, pnt1) and not LeftOnEdge(edge, pnt2):
                                    crossOvers.append([samples[-1][0], samples[-2][0], avgPoint])
                                elif not LeftOnEdge(edge, pnt1) and LeftOnEdge(edge, pnt2):
                                    crossOvers.append([samples[-1][0], samples[-2][0], avgPoint])

                    except NoSolutionError:  # computeX: x past the end of the curve
                        # x point is beyond curve range
                        # breaking assumption only works if tail is straight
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

            # 5. kinematically update the frame of reference for the next joint and go
            # to 1 for joint i+1
            if maxU != 1.0:
                self.setJoint(currJoint, newServo)
                self.jointAngles[currJoint] = newServo * pi / 180.0
            else:
                break

        # position of last joint iterated through
        self.lastPosition = originPose

    def backwardFit(self):

        # origin is at the tip of segment 0, so we need to set the joint center to -self.segLength
        originPose = [0.0, 0.0, 0.0]

        minJoint = 0
        maxJoint = self.numJoints - 1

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
            self.lastJoint = currJoint

            crossOvers = []

            self.jointPositions[currJoint] = originPose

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
                    # min, u, curvePoint = self.curve.findClosestPoint(pnt,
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
                                    crossOvers.append([samples[-1][0], samples[-2][0], avgPoint])
                                elif not LeftOnEdge(edge, pnt1) and LeftOnEdge(edge, pnt2):
                                    crossOvers.append([samples[-1][0], samples[-2][0], avgPoint])

                            elif dist1 < radius and dist2 > radius:
                                if LeftOnEdge(edge, pnt1) and not LeftOnEdge(edge, pnt2):
                                    crossOvers.append([samples[-1][0], samples[-2][0], avgPoint])
                                elif not LeftOnEdge(edge, pnt1) and LeftOnEdge(edge, pnt2):
                                    crossOvers.append([samples[-1][0], samples[-2][0], avgPoint])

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

            # 5. kinematically update the frame of reference for the next joint and go
            # to 1 for joint i+1
            if maxU != 1.0:
                self.setJoint(currJoint, newServo)
                self.jointAngles[currJoint] = newServo * pi / 180.0
            else:
                break

        # position of last joint iterated through
        # self.jointPositions[currJoint]= originPose

        # position of last joint iterated through
        self.lastPosition = originPose

    def step(self, probeState):

        Behavior.step(self, probeState)

        if not self.isStep():
            return False

        if self.startNode == -1 or self.endNode == -1:
            return False

        self.resetJoints()

        if self.anterior:
            self.forwardFit()

        else:
            self.backwardFit()

        return False
