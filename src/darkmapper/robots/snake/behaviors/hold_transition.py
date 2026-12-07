from math import fabs, pi

from darkmapper.robots.snake.behaviors.behavior import Behavior
from darkmapper.robots.snake.behaviors.transition import Transition


class HoldTransition(Behavior):
    def __init__(self, robotParam):
        Behavior.__init__(self, robotParam)

        self.transitionTime = -1.0
        self.transition = Transition(robotParam)
        self.isTransitioning = False
        self.hasTransitioned = False

        self.isDone = False
        self.count = 0

        self.positions = [0.0 for i in range(self.numJoints)]

    def reset(self, probeState, joints=None, transitionTime=-1.0):

        if joints is None:
            joints = []
        stateJoints = probeState["joints"]

        self.positions = []

        if len(joints) > 0:
            for i in range(len(joints)):
                self.positions.append(joints[i])
        else:
            for i in range(self.numJoints):
                self.positions.append(180.0 / pi * stateJoints[i])

        self.count = 0
        self.isTransitioning = False
        self.hasTransitioned = False
        self.isDone = False

        self.transitionTime = transitionTime

    def step(self, probeState):
        Behavior.step(self, probeState)

        if self.isTransitioning:
            self.resetJoints()

            # first steps
            isDone = self.transition.step(probeState)

            resJoints = self.transition.getJoints()
            self.mergeJoints([resJoints])

            if isDone:
                self.isDone = True
                self.isTransitioning = False

            return False

        if not self.isStep():
            return False

        self.resetJoints()

        for i in range(self.numJoints):
            self.setJoint(i, self.positions[i])

        if not self.hasTransitioned:
            joints = probeState["joints"]

            initState = []
            for i in range(self.numJoints):
                if self.positions[i] is not None:
                    initState.append(180.0 * joints[i] / pi)
                else:
                    initState.append(None)

            targetState = self.getJoints()

            errSum = 0.0
            for i in range(len(initState)):
                if initState[i] is not None:
                    errSum += fabs(initState[i] - targetState[i])

            transTime = int(errSum / 16.0)

            if self.transitionTime > 0.0:
                transTime = int(self.transitionTime)

            # set target and initial poses
            self.transition.setInit(initState)
            self.transition.setTarget(targetState)
            self.transition.resetTime(transTime)

            # first steps
            self.transition.step(probeState)

            resJoints = self.transition.getJoints()
            self.resetJoints()
            self.mergeJoints([resJoints])

            self.hasTransitioned = True
            self.isTransitioning = True

        if self.isDone:
            self.count += 1

        if self.count >= 3:
            self.count = 0
            self.isDone = False
            self.hasTransitioned = False
            self.isTransitioning = False
            return True

        return False
