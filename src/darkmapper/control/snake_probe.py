"""MuJoCo backend with the API of the former Bullet extension ``bulletsnakeprobe``.

MuJoCoProbe (formerly BulletProbe) calls these methods and converts positions and quaternions to
legacy poses, so this class reports them in the old Bullet frame: Y up, map (x, y) on (x, z), and
an orientation that is a rotation about -Y by the segment heading.
"""

import math

from darkmapper.sim.mujoco_snake import MuJoCoSnake
from darkmapper.sim.robot import RobotParams


def _heading_from_quat(quat):
    # Heading encoded by a Bullet quaternion (x, y, z, w), as MuJoCoProbe.getActualSegPose reads it.
    x, y, z, w = quat
    angle = 2.0 * math.acos(max(-1.0, min(1.0, w)))
    angle = math.atan2(math.sin(angle), math.cos(angle))
    return angle if y < 0 else -angle


class MuJoCoSnakeProbe:
    def __init__(self, quatR, pos, numSegs, segLength, segHeight, segWidth, friction):
        self.params = RobotParams(
            num_segs=numSegs,
            seg_length=segLength,
            seg_height=segHeight,
            seg_width=segWidth,
            friction=friction,
        )
        self.start = (pos[0], pos[2], _heading_from_quat(quatR))
        self.wallPoints = []
        self.sim = MuJoCoSnake(self.params, [], self.start)

    def addWall(self, points):
        self.wallPoints.append([p[:2] for p in points])

    def createWalls(self):
        # the model is rebuilt with the walls; called before the first frame
        targets = self.sim.joint_targets()
        limits = self.sim.joint_force_limits()
        self.sim = MuJoCoSnake(self.params, self.wallPoints, self.start)
        self.sim.set_joint_targets(targets)
        self.sim.set_joint_force_limits(limits)

    def frameStarted(self):
        self.sim.step()

    def savePose(self):
        pass

    def restorePose(self):
        pass

    def getServo(self, i):
        return float(self.sim.data.qpos[self.sim._qadr[i]])

    def getServoCmd(self, i):
        return float(self.sim._targets[i])

    def setServo(self, i, angle):
        self.sim.set_joint_target(i, angle)

    def setJointTorque(self, i, torque):
        self.sim.set_joint_force_limit(i, torque)

    def getJointTorque(self, i):
        return float(self.sim._limits[i])

    def getGlobalPosition(self, i):
        x, y = self.sim.data.xpos[self.sim._bodies[i], :2]
        return [float(x), self.params.seg_height / 2, float(y)]

    def getGlobalOrientation(self, i):
        mat = self.sim.data.xmat[self.sim._bodies[i]]
        heading = math.atan2(mat[3], mat[0])
        return [0.0, -math.sin(heading / 2), 0.0, math.cos(heading / 2)]
