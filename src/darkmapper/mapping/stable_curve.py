import random
from math import acos, asin, sqrt
from random import gauss

import numpy
import scipy
import scipy.interpolate
from numpy import linspace

from darkmapper.geometry.pca import principal_axes

from .legacy_pose import Pose

# Gross Posture Approximation Curve


class StableCurve:
    def __init__(self, points, rotated=True, smooth=0.5, kp=2):

        random.seed(0)

        self.pointSet = points
        self.smoothNess = smooth
        self.kp = kp

        self.rotated = rotated
        self.rotAngle = 0.0
        self.rotatedPoints = []
        self.rotateProfile = Pose([0.0, 0.0, 0.0])

        newP = []

        if self.rotated:
            self.rotatedPoints, self.rotAngle = self.horizontalizePosture(points)
            for p in self.rotatedPoints:
                newP.append(p)
        else:
            for p in points:
                newP.append(p)

        # unzip the points
        intArray = [[], []]

        # perturb the points to prevent degeneracies
        for p in newP:
            try:
                intArray[0].append(p[0] + gauss(0.0, 0.0001))
            except Exception:
                intArray[0].append(p[0])

            try:
                intArray[1].append(p[1] + gauss(0.0, 0.0001))
            except Exception:
                intArray[1].append(p[1])

        foreArray = [[], []]
        backArray = [[], []]
        for i in range(20):
            foreArray[0].append(intArray[0][i])
            foreArray[1].append(intArray[1][i])
        for i in range(20, 39):
            backArray[0].append(intArray[0][i])
            backArray[1].append(intArray[1][i])

        # horizontalizePosture() leaves x decreasing; scipy >= 0.15 requires increasing x, so sort
        foreArray = [
            list(a)
            for a in zip(*sorted(zip(foreArray[0], foreArray[1], strict=False)), strict=False)
        ]
        backArray = [
            list(a)
            for a in zip(*sorted(zip(backArray[0], backArray[1], strict=False)), strict=False)
        ]

        self.foreSpline = scipy.interpolate.UnivariateSpline(foreArray[0], foreArray[1], s=2.5)
        self.backSpline = scipy.interpolate.UnivariateSpline(backArray[0], backArray[1], s=2.5)

    def horizontalizePosture(self, posture):

        x_list = []
        y_list = []

        for p in posture:
            x_list.append(p[0])
            y_list.append(p[1])

        cov_a = numpy.cov(x_list, y_list)

        loadings = []

        # NOTE:  seems to create opposing colinear vectors if data is colinear, not
        # orthogonal vectors

        try:
            loadings = principal_axes(cov_a)

        except Exception:
            raise

        if len(loadings) < 2:
            raise RuntimeError("horizontalizePosture: len(loadings) < 2")

        highVarVec = loadings[0]
        lowVarVec = loadings[1]

        angle = acos(highVarVec[0])
        if asin(highVarVec[1]) < 0:
            angle = -angle

        self.rotateProfile = Pose([0.0, 0.0, angle])

        rotatedPosture = []
        for i in range(len(posture)):
            rotatedPosture.append(self.rotateProfile.convertGlobalPoseToLocal(posture[i]))

        # enforce condition that 0'th node has greater X than -1'th node so we do not have
        # 180 degree errors
        if rotatedPosture[0][0] < rotatedPosture[-1][0]:
            # rotate by 180 degrees
            highVarVec = [-highVarVec[0], -highVarVec[1]]
            lowVarVec = [-lowVarVec[0], -lowVarVec[1]]

            angle = acos(highVarVec[0])
            if asin(highVarVec[1]) < 0:
                angle = -angle

            self.rotateProfile = Pose([0.0, 0.0, angle])

            rotatedPosture = []
            for i in range(len(posture)):
                rotatedPosture.append(self.rotateProfile.convertGlobalPoseToLocal(posture[i]))

        # print "posture:", posture
        # print "rotatedPosture:", rotatedPosture
        # return the first vector returned from PCA because this has the highest variance
        return rotatedPosture, angle

    def getUniformSamples(self):
        pass

    def getPoints(self):
        x1 = linspace(self.rotatedPoints[0][0], self.rotatedPoints[9][0], 20)
        y1 = self.foreSpline(x1)

        x2 = linspace(self.rotatedPoints[30][0], self.rotatedPoints[38][0], 20)
        y2 = self.backSpline(x2)

        newPoints1 = []
        newPoints2 = []
        if self.rotated:
            for i in range(len(x1)):
                newPoints1.append(self.rotateProfile.convertLocalToGlobal([x1[i], y1[i]]))
            for i in range(len(x2)):
                newPoints2.append(self.rotateProfile.convertLocalToGlobal([x2[i], y2[i]]))
        else:
            for i in range(len(x1)):
                newPoints1.append([x1[i], y1[i]])
            for i in range(len(x2)):
                newPoints2.append([x2[i], y2[i]])

        return newPoints1 + newPoints2

    def getPoses(self):

        knots1 = self.foreSpline.get_knots()

        xMid1 = (knots1[0] + knots1[1]) / 2.0
        yMid1 = self.foreSpline(xMid1)

        x1 = xMid1 + 0.3
        y1 = self.foreSpline(x1)

        newPoint1 = [xMid1, yMid1]
        newPoint2 = [x1, y1]

        if self.rotated:
            newPoint1 = self.rotateProfile.convertLocalToGlobal(newPoint1)
            newPoint2 = self.rotateProfile.convertLocalToGlobal(newPoint2)

        # tangent vector
        vec = [newPoint2[0] - newPoint1[0], newPoint2[1] - newPoint1[1]]

        # normalize
        mag = sqrt(vec[0] ** 2 + vec[1] ** 2)
        vec = [vec[0] / mag, vec[1] / mag]

        angle = acos(vec[0])
        if asin(vec[1]) < 0:
            angle = -angle

        pose1 = [newPoint1[0], newPoint1[1], angle]

        knots2 = self.backSpline.get_knots()

        xMid2 = (knots2[0] + knots2[1]) / 2.0
        yMid2 = self.backSpline(xMid2)

        x2 = xMid2 + 0.3
        y2 = self.backSpline(x2)

        newPoint1 = [xMid2, yMid2]
        newPoint2 = [x2, y2]

        if self.rotated:
            newPoint1 = self.rotateProfile.convertLocalToGlobal(newPoint1)
            newPoint2 = self.rotateProfile.convertLocalToGlobal(newPoint2)

        # tangent vector
        vec = [newPoint2[0] - newPoint1[0], newPoint2[1] - newPoint1[1]]

        # normalize
        mag = sqrt(vec[0] ** 2 + vec[1] ** 2)
        vec = [vec[0] / mag, vec[1] / mag]

        angle = acos(vec[0])
        if asin(vec[1]) < 0:
            angle = -angle

        pose2 = [newPoint1[0], newPoint1[1], angle]

        return pose1, pose2
