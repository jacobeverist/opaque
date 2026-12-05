from typing import Any


class Behavior:
    """Base of the motion behaviors. The controller calls ``step(probeState)`` every frame; a
    behavior sets joint targets in radians (``getJoints``: one value per joint, ``None`` leaves the
    joint to a lower-priority behavior) and returns True when it has finished."""

    def __init__(self, robotParam: dict[str, Any]):

        self.robotParam = robotParam
        self.numJoints = robotParam["numJoints"]
        self.timeInc = 1
        self.gaitTimer = 0

        self._joints: list[Any] = [None for i in range(self.numJoints)]

    def getJoints(self) -> list[Any]:
        return self._joints

    def resetJoints(self) -> None:
        self._joints = [None for i in range(self.numJoints)]

    def setJoint(self, i: int, val: Any) -> None:
        self._joints[i] = val

    def mergeJoints(self, jointList: list[list[Any]]) -> None:

        result: list[Any] = [None for i in range(self.numJoints)]

        # merge the joints prioritizing the first to last
        for joints in jointList:
            for i in range(len(joints)):
                if result[i] is None and joints[i] is not None:
                    result[i] = joints[i]

        for i in range(len(result)):
            if result[i] is not None:
                self.setJoint(i, result[i])

    def setTimerAliasing(self, timeInc: int) -> None:
        self.timeInc = timeInc

    def step(self, probeState: dict[str, Any]) -> bool:
        self.gaitTimer += 1
        self.probeState = probeState
        return False

    def isStep(self) -> bool:
        if self.gaitTimer % self.timeInc == 0:
            return True

        return False
