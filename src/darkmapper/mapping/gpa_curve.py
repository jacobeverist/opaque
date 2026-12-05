import numpy
from math import sqrt
import scipy.interpolate
from random import gauss
from copy import copy
from math import floor, asin, acos
from time import time
from numpy import linspace, concatenate

from .legacy_pose import Pose
from darkmapper.geometry.pca import principal_axes
import scipy

"Gross Posture Approximation Curve"


class GPACurve:
    def __init__(self, points, rotated=False, smooth=0.5, kp=2):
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
            # print "rotAngle =", self.rotAngle
            for p in self.rotatedPoints:
                newP.append(p)
        else:
            for p in points:
                newP.append(p)

        # unzip the points
        intArray = [[], []]

        " perturb the points to prevent degeneracies "
        for p in newP:
            intArray[0].append(p[0])
            intArray[1].append(p[1])
            # intArray[0].append(p[0] + gauss(0.0,0.0001))
            # intArray[1].append(p[1] + gauss(0.0,0.0001))

        " performing spline fit "
        self.tck, self.u = scipy.interpolate.splprep(intArray, s=self.smoothNess, k=self.kp)

        # print "spline points:", newP

        " perturb the points to prevent degeneracies "
        # self.spline = scipy.interpolate.UnivariateSpline(intArray[0], intArray[1], s = 2.0)

        # print self.spline

        # knots = self.spline.get_knots()
        # print knots
        # xMid = (knots[0] + knots[1])/2.0

        self.isChanged = True
        self.savedPose = []

        self.getPose()

    def getKnots(self):

        # print x1, x2
        # print x
        x = self.spline.get_knots()
        y = self.spline(x)

        xP = []
        yP = []
        if self.rotated:
            for i in range(len(x)):
                newPoint = self.rotateProfile.convertLocalToGlobal([x[i], y[i]])
                xP.append(newPoint[0])
                yP.append(newPoint[1])

            return xP, yP

        return x, y

    def getPlot(self):

        knots = self.spline.get_knots()
        x = linspace(knots[0], knots[-1], 100)
        y = self.spline(x)

        xP = []
        yP = []
        if self.rotated:
            for i in range(len(x)):
                newPoint = self.rotateProfile.convertLocalToGlobal([x[i], y[i]])
                xP.append(newPoint[0])
                yP.append(newPoint[1])

            return xP, yP

        return x, y

    def horizontalizePosture(self, posture):

        x_list = []
        y_list = []

        for p in posture:
            x_list.append(p[0])
            y_list.append(p[1])

        cov_a = numpy.cov(x_list, y_list)

        loadings = []

        " NOTE:  seems to create opposing colinear vectors if data is colinear, not orthogonal vectors "

        try:
            loadings = principal_axes(cov_a)

        except:
            raise

        if len(loadings) < 2:
            raise

        highVarVec = loadings[0]
        lowVarVec = loadings[1]

        angle = acos(highVarVec[0])
        if asin(highVarVec[1]) < 0:
            angle = -angle

        self.rotateProfile = Pose([0.0, 0.0, angle])

        rotatedPosture = []
        for i in range(len(posture)):
            rotatedPosture.append(self.rotateProfile.convertGlobalPoseToLocal(posture[i]))

        "return the first vector returned from PCA because this has the highest variance"

        return rotatedPosture, angle

    def getUniformSamples(self):

        samples = numpy.arange(0.0, 1.0, 0.01)
        # samples = numpy.arange(0.0,1.0,0.05)
        # samples = numpy.arange(0.0,1.0,0.1)
        sample_points = self.getUVecSet(samples)
        # print len(sample_points)
        sample_points = self.makePointsUniform(sample_points)
        # print len(sample_points)

        # for p in sample_points:
        # 	print p

        return sample_points

    def makePointsUniform(self, points, max_spacing=0.04):
        # def makePointsUniform(self, points, max_spacing = 0.05):

        "make the points uniformly distributed"

        new_points = []

        for i in range(len(points) - 1):
            p0 = points[i]
            p1 = points[i + 1]
            dist = sqrt((p0[0] - p1[0]) ** 2 + (p0[1] - p1[1]) ** 2)

            vec = [p1[0] - p0[0], p1[1] - p0[1]]
            vec[0] /= dist
            vec[1] /= dist

            new_points.append(copy(p0))

            if dist > max_spacing:
                " cut into pieces max_spacing length or less "
                numCount = int(floor(dist / max_spacing))

                for j in range(1, numCount + 1):
                    newP = [
                        j * max_spacing * vec[0] + p0[0],
                        j * max_spacing * vec[1] + p0[1],
                        p0[2],
                    ]
                    new_points.append(newP)

        return new_points

    def findClosestFromPointSet(self):
        pass

    def getPointOfDist(self, dist):
        # return a point of dist distance along the spline from the origin

        # if spline not long enough!
        totalLen = self.length()
        if dist > totalLen:
            raise

        if dist == totalLen:
            point = self.getU(1.0)
            return point

        # spline distance should not be negative
        if dist < 0:
            raise

        if dist == 0.0:
            point = self.getU(0.0)
            return point

        estU = 0.5
        jumpVal = 0.5

        count = 0

        while True:
            count += 1
            if count > 10:
                return []

            estDist = self.dist(0.0, estU)
            jumpVal /= 2.0

            # print estDist, dist

            if abs(dist - estDist) < 0.01:
                point = self.getU(estU)
                return point

            # increase the estimate
            if estDist < dist:
                estU += jumpVal

            # decrease the estimate
            if estDist > dist:
                estU -= jumpVal

    # compute the distance along the curve between the points parameterized by u1 and u2
    def getPose(self, iter=0.0001):

        if not self.isChanged:
            return self.savedPose

        u1 = 0.0
        u2 = 1.0
        totalDist = 0.0

        unew = numpy.arange(u1, u2 + iter, iter)
        out = scipy.interpolate.splev(unew, self.tck)

        points = []
        for i in range(len(out[0])):
            points.append([out[0][i], out[1][i]])

        origin = points.pop(0)
        while len(points) > 0:
            pnt = points[0]
            # print pnt, origin
            dist = sqrt((pnt[0] - origin[0]) ** 2 + (pnt[1] - origin[1]) ** 2)
            totalDist += dist
            origin = points.pop(0)

        halfDist = totalDist / 2.0

        # print "totalDist =", totalDist
        # print "halfDist =", halfDist

        totalDist = 0.0

        points = []
        for i in range(len(out[0])):
            points.append([out[0][i], out[1][i]])

        midPoint1 = []
        midPoint2 = []
        origin = points[0]
        for i in range(1, len(points)):
            pnt = points[i]
            dist = sqrt((pnt[0] - origin[0]) ** 2 + (pnt[1] - origin[1]) ** 2)
            totalDist += dist
            origin = pnt

            if totalDist >= halfDist:
                # print "midPoint =", i, i+1, "at", totalDist
                midPoint1 = points[i]
                midPoint2 = points[i + 1]
                break

        if self.rotated:
            midPoint1 = self.rotateProfile.convertLocalToGlobal(midPoint1)
            midPoint2 = self.rotateProfile.convertLocalToGlobal(midPoint2)

        # tangent vector
        vec = [midPoint2[0] - midPoint1[0], midPoint2[1] - midPoint1[1]]

        # normalize
        mag = sqrt(vec[0] ** 2 + vec[1] ** 2)
        vec = [vec[0] / mag, vec[1] / mag]

        angle = acos(vec[0])
        if asin(vec[1]) < 0:
            angle = -angle

        self.savedPose = [midPoint1[0], midPoint1[1], angle]
        self.isChanged = False

        return self.savedPose

    # compute the distance along the curve between the points parameterized by u1 and u2
    def dist(self, u1, u2, iter=0.0001):
        totalDist = 0.0

        if u1 >= u2:
            raise

        unew = numpy.arange(u1, u2 + iter, iter)
        out = scipy.interpolate.splev(unew, self.tck)

        points = []
        for i in range(len(out[0])):
            points.append([out[0][i], out[1][i]])

        # print "measuring", u1, "to", u2+iter, "with", len(points), "results"
        # print points

        if len(unew) <= 1:
            return 0.0

        origin = points.pop(0)
        while len(points) > 0:
            pnt = points[0]
            # print pnt, origin
            dist = sqrt((pnt[0] - origin[0]) ** 2 + (pnt[1] - origin[1]) ** 2)
            totalDist += dist
            origin = points.pop(0)

        return totalDist

    # compute the tangent vector to u1
    def getUVector(self, u1, iter=0.01):

        if u1 < 0.0 or u1 > 1.0:
            print("ERROR: u =", u1)
            raise

        if u1 > 1.0 - iter:
            u1 = u1 - iter

        unew1 = [u1]
        newPoint1 = scipy.interpolate.splev(unew1, self.tck)
        unew2 = [u1 + iter]
        newPoint2 = scipy.interpolate.splev(unew2, self.tck)

        if self.rotated:
            newPoint1 = self.rotateProfile.convertLocalToGlobal(newPoint1)
            newPoint2 = self.rotateProfile.convertLocalToGlobal(newPoint2)

        # tangent vector
        vec = [newPoint2[0] - newPoint1[0], newPoint2[1] - newPoint1[1]]

        # normalize
        mag = sqrt(vec[0] ** 2 + vec[1] ** 2)
        vec = [vec[0] / mag, vec[1] / mag]

        return vec

    # return the length of the curve
    def length(self, iter=0.0001):
        totalDist = 0

        unew = numpy.arange(0, 1.0 + iter, iter)
        out = scipy.interpolate.splev(unew, self.tck)

        points = []
        for i in range(len(out[0])):
            points.append([out[0][i], out[1][i]])

        origin = points.pop(0)
        while len(points) > 0:
            pnt = points[0]
            dist = sqrt((pnt[0] - origin[0]) ** 2 + (pnt[1] - origin[1]) ** 2)
            totalDist += dist
            origin = points.pop(0)

        return totalDist

    " this matching algorithm tries to put the splines directly on top of each other "

    def matchSpline2(self, rearSpline, plot=False, index=0):

        samples = numpy.arange(0.0, 1.0, 0.1)
        sample_points = self.getUSet(samples)
        sample_points2 = rearSpline.getUSet(samples)
        distances = []

        for i in range(len(sample_points)):
            dist = sqrt(
                (sample_points[i][0] - sample_points2[i][0]) ** 2
                + (sample_points[i][1] - sample_points2[i][1]) ** 2
            )
            distances.append(dist)

        cost = sum(distances)

        """
		if plot:
			pylab.clf()
			self.drawSpline()
			rearSpline.drawSpline()

			for i in range(0,len(sample_points)):
				xP = [sample_points[i][0], sample_points2[i][0]]
				yP = [sample_points[i][1], sample_points2[i][1]]
				pylab.plot(xP,yP,color='0.5')
				pylab.scatter(xP,yP,color='0.5',linewidth='1')

			pylab.xlim(-6,10)
			pylab.ylim(-4,10)
		
			pylab.title("Cost = %f" % cost)
			pylab.savefig("test_%04u.png" % index)	
		"""

        return cost

    def matchSpline(self, rearSpline, plot=False, index=0):
        # this spline is fore, the new one is rear
        # the assumption here is represented by the function call
        # whether this is forward, or the other is forward

        # parametric boundaries of the spline sections we are comparing
        u0_F = 0.0
        u0_R = 0.0
        u1_F = 1.0
        u1_R = 1.0

        # since this is forward, u = 0.0 for fore, needs to match with some u on rear
        # get the this point for u=0.0
        self.originF = self.getU(0.0)

        # now find the closest point on the rear spline to self.originF
        dist, u0_R, self.originR = rearSpline.findClosestPoint(self.originF)

        # these are now our origins: self.originF, self.originR

        # now find the terminator of fore from rear
        self.termR = rearSpline.getU(1.0)
        dist, u1_F, self.termF = self.findClosestPoint(self.termR)

        # now we sample ten points in the fore spline boundaries
        diff = u1_F - u0_F
        inc = diff / 10.0
        # print "u0_F =", u0_F, "u1_F =", u1_F
        # print "u0_R =", u0_R, "u1_R =", u1_R

        # if the end points are the same, lets default to a full length comparison
        if u1_F == u0_F:
            samples = numpy.arange(0.0, 1.0, 0.1)
        else:
            samples = numpy.arange(u0_F, u1_F, inc)

        sample_points = self.getUSet(samples)

        # for each sample point, compute the min distance to the rear spline
        distances = []
        closePoints = []
        for p in sample_points:
            dist, u_value, closest_p = rearSpline.findClosestPoint(p)
            distances.append(dist)
            closePoints.append(closest_p)

        cost = sum(distances)

        # now we sample ten points in the rear spline boundaries
        diff = u1_R - u0_R
        inc = diff / 10.0

        if u1_R == u0_R:
            samples2 = numpy.arange(0.0, 1.0, 0.1)
        else:
            samples2 = numpy.arange(u0_R, u1_R, inc)

        sample_points2 = rearSpline.getUSet(samples2)

        # for each sample point, compute the min distance to the rear spline
        distances = []
        closePoints2 = []
        for p in sample_points2:
            dist, u_value, closest_p = self.findClosestPoint(p)
            distances.append(dist)
            closePoints2.append(closest_p)

        cost += sum(distances)

        """
		if plot:
			pylab.scatter([self.originF[0], self.originR[0]], [self.originF[1], self.originR[1]])
			pylab.scatter([self.termF[0], self.termR[0]], [self.termF[1], self.termR[1]])

			for i in range(0,len(sample_points)):
				xP = [sample_points[i][0], closePoints[i][0]]
				yP = [sample_points[i][1], closePoints[i][1]]
				pylab.plot(xP,yP,color='0.5')
				pylab.scatter(xP,yP,color='0.5',linewidth='1')

			for i in range(0,len(sample_points2)):
				xP = [sample_points2[i][0], closePoints2[i][0]]
				yP = [sample_points2[i][1], closePoints2[i][1]]
				pylab.plot(xP,yP,color='0.5')
				pylab.scatter(xP,yP,color='0.5',linewidth='1')
		"""

        return cost

    def drawSpline(self, clr="0.5"):
        unew = numpy.arange(0, 1.01, 0.01)
        out = scipy.interpolate.splev(unew, self.tck)

        points = []
        for i in range(len(out[0])):
            points.append([out[0][i], out[1][i]])

        if self.rotated:
            newPoints = []
            for p in points:
                newPoints.append(self.rotateProfile.convertLocalToGlobal(p))
            # out = newPoints
        # pylab.plot(out[0],out[1], color = clr)

    def getU(self, u):
        if u < 0.0 or u > 1.0:
            print("ERROR: u =", u)
            raise

        unew = [u]
        newPoint = scipy.interpolate.splev(unew, self.tck)

        if self.rotated:
            newPoint = self.rotateProfile.convertLocalToGlobal(newPoint)

        return newPoint

    def getUSet(self, u_set):
        for u in u_set:
            if u < 0.0 or u > 1.0:
                print("ERROR: u =", u)
                raise

        newPoints = scipy.interpolate.splev(u_set, self.tck)
        # zip the points together
        zipPoints = []
        for i in range(0, len(newPoints[0])):
            zipPoints.append([newPoints[0][i], newPoints[1][i]])

        if self.rotated:
            rotPoints = []
            for p in zipPoints:
                rotPoints.append(self.rotateProfile.convertLocalToGlobal(p))
            zipPoints = rotPoints

        return zipPoints

    def getUVecSet(self, u_set):
        for u in u_set:
            if u < 0.0 or u > 1.0:
                print("ERROR: u =", u)
                raise

        newPoints = scipy.interpolate.splev(u_set, self.tck)

        if self.rotated:
            points = []
            for i in range(len(newPoints[0])):
                points.append([newPoints[0][i], newPoints[1][i]])

            rotPoints = []
            for p in points:
                rotPoints.append(self.rotateProfile.convertLocalToGlobal(p))

            " unzip points "
            newPoints = [[], []]
            for p in rotPoints:
                newPoints[0].append(p[0])
                newPoints[1].append(p[1])

        # zip the points together
        zipPoints = []

        iter = 0.01

        for i in range(len(u_set)):
            u = u_set[i]
            if u > 1.0 - iter:
                u = u - iter

            unew1 = [u]
            newPoint1 = scipy.interpolate.splev(unew1, self.tck)
            unew2 = [u + iter]
            newPoint2 = scipy.interpolate.splev(unew2, self.tck)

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

            zipPoints.append([newPoints[0][i], newPoints[1][i], angle])

        # for i in range(0,len(newPoints[0])):
        # 	zipPoints.append([newPoints[0][i],newPoints[1][i]])

        return zipPoints

    def findClosestPoint(self, pos):
        # find closest location on spline to pos
        # we do this in three nested searches,
        # sampling 10 uniformly distributed points at each level

        sample = numpy.arange(0.0, 1.01, 0.01)
        points = self.getUSet(sample)
        min, min_i = self.findMinDistancePoint(points, pos)

        # print min, min_i

        if min_i == 0:
            # sample above index zero
            high_u = sample[1]
            low_u = sample[0]

        elif min_i == len(sample) - 1:
            # sample below index zero
            high_u = sample[9]
            low_u = sample[8]

        else:
            # sample above and below min index
            high_u = sample[min_i + 1]
            low_u = sample[min_i - 1]

        diff = high_u - low_u
        # print "high_u =", high_u
        inc = diff / 10.0
        sample2 = numpy.arange(low_u, high_u, inc)

        sample3 = []
        for samp in sample2:
            sample3.append(samp)
        if high_u == 1.0:
            sample3 += [1.0]

        points2 = self.getUSet(sample3)
        min, min_i = self.findMinDistancePoint(points2, pos)

        # return distance, u value, and point
        return min, sample2[min_i], points2[min_i]

    def findMinDistancePoint(self, points, pos):

        # compute distances of each point to pos
        min = 10e9
        min_i = 0
        for i in range(0, len(points)):
            p = points[i]
            dist = sqrt((p[0] - pos[0]) ** 2 + (p[1] - pos[1]) ** 2)
            if dist < min:
                min_i = i
                min = dist

        return min, min_i
