from copy import copy
from math import floor, sqrt

from darkmapper import output as run_output

# import pylab
from darkmapper.control.behaviors.spline_fit import SplineFit


class VoronoiFit:
    def __init__(self, pnts=None):

        if pnts is None:
            pnts = []
        self.points = copy(pnts)
        len(self.points)

        maxDist = 0.0
        minDist = 1e100
        sumDist = 0

        # FIXME: add in points if there are not enough
        newPoints = self.fillPoints(self.points)

        self.points = newPoints
        len(self.points)

        for i in range(len(self.points) - 1):
            p0 = self.points[i]
            p1 = self.points[i + 1]
            dist = sqrt((p1[0] - p0[0]) ** 2 + (p1[1] - p0[1]) ** 2)

            sumDist += dist

            if dist > maxDist:
                maxDist = dist

            if dist < minDist:
                minDist = dist

        sumDist / (len(self.points) - 1)

        # print maxDist, minDist, avgDist

        # self.points.reverse()

        # print "spline fitting:", self.points
        self.curve = SplineFit(self.points, smooth=0.1)

        self.draw()

    def fillPoints(self, points):

        new_points = []
        max_spacing = 0.02

        for i in range(len(points) - 1):
            p0 = points[i]
            p1 = points[i + 1]
            dist = sqrt((p0[0] - p1[0]) ** 2 + (p0[1] - p1[1]) ** 2)

            vec = [p1[0] - p0[0], p1[1] - p0[1]]
            vec[0] /= dist
            vec[1] /= dist

            new_points.append(copy(p0))

            if dist > max_spacing:
                # cut into pieces max_spacing length or less
                numCount = int(floor(dist / max_spacing))

                for j in range(1, numCount + 1):
                    newP = [j * max_spacing * vec[0] + p0[0], j * max_spacing * vec[1] + p0[1]]
                    new_points.append(newP)

        new_points.append(copy(points[-1]))

        return new_points

    def draw(self):
        if not run_output.plots:
            return
        """
        xP = []
        yP = []

        for p in self.points:
                xP.append(p[0])
                yP.append(p[1])

        pylab.clf()
        pylab.scatter(xP,yP, color='r')
        self.curve.drawSpline()

        pylab.xlim(-4.5,4.5)
        pylab.ylim(-4,4)

        pylab.savefig("curveFit.png")

        """

    def getU(self, u):
        return self.curve.getU(u)

    def getUVector(self, u, iter=0.01):

        vecSum = [0.0, 0.0]
        for i in range(5):
            tVec = self.curve.getUVector(0.8 - i * 0.01)
            # print tVec
            vecSum[0] += tVec[0]
            vecSum[1] += tVec[1]

        mag = sqrt(vecSum[0] ** 2 + vecSum[1] ** 2)
        vecSum[0] = vecSum[0] / mag
        vecSum[1] = vecSum[1] / mag

        return vecSum

    def findClosestPoint(self, point):
        minDist, u, linePoint1 = self.curve.findClosestPoint(point)

        vec = self.curve.getUVector(u)
        # print "u =", u
        # return minDist, copy(linePoint1), vec

        # p0 = self.curve.getU(u)
        # p1 = self.curve.getU(u + 0.01)

        # vec = [p1[0]-p0[0],p1[1]-p0[1]]
        # mag = sqrt(vec[0]**2 + vec[1]**2)
        # vec = [vec[0]/mag, vec[1]/mag]

        return minDist, copy(linePoint1), vec
