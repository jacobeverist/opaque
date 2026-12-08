import logging
import random
from collections import OrderedDict
from copy import copy
from math import ceil, cos, floor, sin, sqrt
from typing import Any

import numpy
import scipy.interpolate
from numpy import append, array
from scipy.spatial import KDTree

from darkmapper import output as run_output
from darkmapper.errors import DegenerateInputError, InvariantError

from .functions import diffAngle

logger = logging.getLogger(__name__)

# The state of each fit by input: a fit draws from its own random.Random(0), so equal inputs
# give equal fits. Instances of one input share their state, so precompute and getUniformSamples
# run once per input. ponytail: LRU of 256 per process, raise it if misses show.
_FITS: OrderedDict = OrderedDict()
_FITS_MAX = 256


class SplineFit:
    def __init__(self, points, smooth=0.1, kp=5):
        key = (tuple(map(tuple, points)), smooth, kp)
        state = _FITS.get(key)
        if state is not None:
            _FITS.move_to_end(key)
            self.__dict__ = state
            return

        # its own generator, so the global one is untouched when a degenerate input raises
        rng = random.Random(0)

        if len(points) <= 1:
            logger.debug("%s %s", "ERROR, not enough points", points)
            raise DegenerateInputError("__init__: len(points) <= 1")
        if all(p[0] == points[0][0] and p[1] == points[0][1] for p in points):
            # the subdivision below would loop forever on a curve of zero length
            raise DegenerateInputError(f"SplineFit: {len(points)} coincident points")

        if len(points) <= 5:
            logger.debug("%s %s", "SplineFit received points:", points)

            max_spacing = 0.08

            newPath3 = []

            # make sure path is geq than 5 points
            while len(newPath3) <= 5:
                max_spacing /= 2

                newPath3 = [copy(points[0])]

                for i in range(len(points) - 1):
                    p0 = points[i]
                    p1 = points[(i + 1)]
                    dist = sqrt((p0[0] - p1[0]) ** 2 + (p0[1] - p1[1]) ** 2)

                    vec = [p1[0] - p0[0], p1[1] - p0[1]]

                    if dist > 0.0:
                        vec[0] /= dist
                        vec[1] /= dist

                    if dist > max_spacing:
                        # cut into pieces max_spacing length or less
                        numCount = int(floor(dist / max_spacing))

                        for j in range(1, numCount + 1):
                            newP = [
                                j * max_spacing * vec[0] + p0[0],
                                j * max_spacing * vec[1] + p0[1],
                            ]
                            newPath3.append(newP)

                    newPath3.append(copy(p1))

                newP = []
                for p in newPath3:
                    if p not in newP:
                        newP.append(p)
                newPath3 = newP

            points = newPath3
            logger.debug("%s %s", "SplineFit recomputed points:", points)

        self.pointSet = points
        self.smoothNess = smooth
        self.kp = kp

        newP = []
        for p in points:
            if p not in newP:
                newP.append(p)

        # unzip the points
        intArray = [[], []]

        # perturb the points to prevent degeneracies
        for p in newP:
            intArray[0].append(p[0] + rng.gauss(0.0, 0.0001))
            intArray[1].append(p[1] + rng.gauss(0.0, 0.0001))

        # performing spline fit
        try:
            self.tck, self.u = scipy.interpolate.splprep(intArray, s=self.smoothNess, k=self.kp)
        except (ValueError, TypeError) as err:  # too few or coincident points for the fit
            logger.debug("%s %s", "points:", points)
            raise DegenerateInputError(f"spline fit of {len(newP)} points: {err}") from err

        # precomputed points
        self.densePoints = []
        self.distPoints = []
        self.denseAngles = []
        self.denseTree: Any = None
        self.samples = {}

        _FITS[key] = self.__dict__
        if len(_FITS) > _FITS_MAX:
            _FITS.popitem(last=False)

    def findU(self, point):

        minDist, uVal, uPoint = self.findClosestPoint(point)

        return uVal

    def getUniformSamples(self, spacing=0.04, numSamples=20, interpAngle=False):

        cached = self.samples.get((spacing, interpAngle))
        if cached is not None:
            return [list(p) for p in cached]

        if len(self.distPoints) == 0:
            self.precompute()

        totalDist = self.distPoints[-1]

        approxSamples = totalDist / spacing
        approxSamples = ceil(approxSamples) + 1.0

        iterVal = 1.0 / float(approxSamples)
        samples = numpy.arange(0.0, 1.0, iterVal)
        samples = append(samples, [1.0])
        sample_points = self.getUVecSet(samples)
        sample_points = self.makePosesUniform(
            sample_points, max_spacing=spacing, interpAngle=interpAngle
        )
        self.samples[(spacing, interpAngle)] = [list(p) for p in sample_points]
        return sample_points

    def makePosesUniform(self, points, max_spacing=0.04, interpAngle=False):
        # make the points uniformly distributed

        new_points = []

        for i in range(len(points) - 1):
            p0 = points[i]
            p1 = points[i + 1]
            dist = sqrt((p0[0] - p1[0]) ** 2 + (p0[1] - p1[1]) ** 2)

            vec = [p1[0] - p0[0], p1[1] - p0[1]]
            vec[0] /= dist
            vec[1] /= dist

            new_points.append(copy(p0))

            ang0 = p0[2]
            ang1 = p1[2]

            if dist > max_spacing:
                # cut into pieces max_spacing length or less
                numCount = int(floor(dist / max_spacing))

                angStep = diffAngle(ang0, ang1) / float(numCount + 1)

                for j in range(1, numCount + 1):
                    if interpAngle:
                        newP = [
                            j * max_spacing * vec[0] + p0[0],
                            j * max_spacing * vec[1] + p0[1],
                            p0[2] + j * angStep,
                        ]
                    else:
                        newP = [
                            j * max_spacing * vec[0] + p0[0],
                            j * max_spacing * vec[1] + p0[1],
                            p0[2],
                        ]

                    new_points.append(newP)

        return new_points

    def getUOfDist(self, startU, dist, distIter=None):
        # search algorithm.   Find a high and a low
        # subdivide and determine if higher or lower than minimum point
        # repeat to a desired precision

        magDist = abs(dist)

        returnVal = -1

        if dist >= 0:
            highU = 1.0
            lowU = startU

            if distIter is not None:
                termDist = self.dist(startU, highU, iter=distIter)
            else:
                termDist = self.dist(startU, highU)
            if termDist <= magDist:
                returnVal = highU
                return returnVal

        else:
            highU = startU
            lowU = 0.0
            if distIter is not None:
                termDist = self.dist(startU, lowU, iter=distIter)
            else:
                termDist = self.dist(startU, lowU)

            if termDist <= magDist:
                returnVal = lowU
                return returnVal

        if returnVal == -1:
            count = 0

            while True:
                # find U between the highest and lowest
                midU = (highU - lowU) / 2.0 + lowU
                if distIter is not None:
                    midDist = self.dist(startU, midU, iter=distIter)
                else:
                    midDist = self.dist(startU, midU)

                if dist >= 0:
                    if midDist > magDist:
                        highU = midU
                        lowU = lowU
                    else:
                        highU = highU
                        lowU = midU
                else:
                    if midDist > magDist:
                        highU = highU
                        lowU = midU
                    else:
                        highU = midU
                        lowU = lowU

                # terminate when close enough
                if abs(magDist - midDist) < 0.01:
                    # print "returning u =", midU, "for midU =", midU
                    # print
                    returnVal = midU
                    return returnVal

                count += 1
                if count > 30:
                    logger.debug("Fail getUofDist:")
                    logger.debug(
                        "%s %s %s %s %s %s %s %s",
                        startU,
                        dist,
                        highU,
                        lowU,
                        midU,
                        midDist,
                        magDist,
                        termDist,
                    )

                    # brute force search
                    bestDiff = 1e100
                    bestIndex = int(startU * 1000.0)
                    initDist = self.distPoints[bestIndex]
                    currDist = 0.0

                    logger.debug("%s %s %s", "bestIndex, initDist =", bestIndex, initDist)

                    if dist >= 0:
                        setIndices = list(range(bestIndex, 1000))
                        for k in setIndices:
                            currDist = self.distPoints[k] - initDist
                            deltaDiff = abs(magDist - currDist)

                            if deltaDiff < bestDiff:
                                bestDiff = deltaDiff
                                bestIndex = k
                    else:
                        setIndices = list(range(0, bestIndex + 1))
                        setIndices.reverse()
                        for k in setIndices:
                            currDist = initDist - self.distPoints[k]
                            deltaDiff = abs(magDist - currDist)

                            if deltaDiff < bestDiff:
                                bestDiff = deltaDiff
                                bestIndex = k

                    uVal = bestIndex * 0.001
                    logger.debug(
                        "%s %s %s %s %s",
                        "currDist, bestIndex, bestDiff, uVal =",
                        currDist,
                        bestIndex,
                        bestDiff,
                        uVal,
                    )

                    return uVal

    def getPointOfDist(self, dist):
        # return a point of dist distance along the spline from the origin

        # if spline not long enough!

        totalLen = self.dist_u(1.0)

        if dist > totalLen:
            point = self.densePoints[-1]

            extraLen = dist - totalLen

            angle = point[2]

            xd = point[0] + extraLen * cos(angle)
            yd = point[1] + extraLen * sin(angle)

            return [xd, yd, angle]

        if dist == totalLen:
            point = self.densePoints[-1]
            return point

        # spline distance should not be negative
        if dist < 0:
            point = self.densePoints[0]

            extraLen = dist

            angle = point[2]

            xd = point[0] + extraLen * cos(angle)
            yd = point[1] + extraLen * sin(angle)

            return [xd, yd, angle]

        if dist == 0.0:
            point = self.densePoints[0]
            return point

        uInd = self.dist_search(dist)
        return copy(self.densePoints[uInd])

        estU = 0.5
        jumpVal = 0.5

        count = 0

        while True:
            count += 1
            if count > 20:
                # "returning empty"
                return []

            if count < 4:
                estDist = self.dist(0.0, estU, iter=0.005)
            else:
                estDist = self.dist(0.0, estU, iter=0.001)

            jumpVal /= 2.0

            if abs(dist - estDist) < 0.01:
                point = self.getU(estU)
                return point

            # increase the estimate
            if estDist < dist:
                estU += jumpVal

            # decrease the estimate
            if estDist > dist:
                estU -= jumpVal

    def dist_search(self, x):
        if len(self.distPoints) == 0:
            self.precompute()

        lo = 0
        hi = len(self.distPoints)
        mid = 0

        while lo < hi:
            mid = (lo + hi) // 2
            midval = self.distPoints[mid]
            if midval <= x:
                lo = mid + 1
            elif midval > x:
                hi = mid
            else:
                return mid

        return mid

    def dist_u(self, u):
        if len(self.distPoints) == 0:
            self.precompute()

        if u <= 0.0:
            return self.distPoints[0]

        if u >= 1.0:
            return self.distPoints[-1]

        ind = u * 1000.0
        indInt = int(ind)

        return self.distPoints[indInt]

    def precompute(self):

        iter = 0.001
        unew = numpy.arange(0.0, 1.0 + iter, iter)
        out = scipy.interpolate.splev(unew, self.tck)

        # 1001 points; the tangent of the last point is that of the segment before it
        x, y = numpy.asarray(out[0]), numpy.asarray(out[1])
        nxt = numpy.minimum(numpy.arange(1, len(x) + 1), len(x) - 1)
        cur = nxt - 1
        dx = x[nxt] - x[cur]
        dy = y[nxt] - y[cur]
        mag = numpy.sqrt(dx**2 + dy**2)
        angles = numpy.arccos(dx / mag)
        # asin(v) < 0 exactly when v < 0
        angles = numpy.where(dy / mag < 0, -angles, angles)

        self.denseAngles = angles.tolist()
        self.densePoints = numpy.column_stack((x, y, angles)).tolist()
        self.denseTree = KDTree(numpy.column_stack((x, y)))

        # 1000 distances, summed in order
        steps = numpy.sqrt(numpy.diff(x) ** 2 + numpy.diff(y) ** 2)
        self.distPoints = [0.0] + numpy.cumsum(steps).tolist()

    # compute the distance along the curve between the points parameterized by u1 and u2
    def dist(self, u1, u2, iter=0.005):

        if len(self.distPoints) == 0:
            self.precompute()

        totalDist = 0.0

        if u1 >= u2:
            tempU = u1
            u1 = u2
            u2 = tempU

        dist1 = self.dist_u(u1)
        dist2 = self.dist_u(u2)

        return dist2 - dist1

        unew = numpy.arange(u1, u2 + iter, iter)
        out = scipy.interpolate.splev(unew, self.tck)

        points = []
        if len(unew) > 1:
            for i in range(len(out[0])):
                points.append([out[0][i], out[1][i]])
        elif len(unew) == 1:
            points = [out]

        if len(unew) <= 1:
            return 0.0

        origin = points.pop(0)
        while len(points) > 0:
            pnt = points[0]
            dist = sqrt((pnt[0] - origin[0]) ** 2 + (pnt[1] - origin[1]) ** 2)
            totalDist += dist
            origin = points.pop(0)

        return totalDist

    # compute the tangent vector to u1
    def getUVector(self, u1, iter=0.01):

        if u1 < 0.0 or u1 > 1.0:
            logger.debug("%s %s", "ERROR: u =", u1)
            raise InvariantError("getUVector: u1 < 0.0 or u1 > 1.0")

        iterVal = 1.0 - iter
        if u1 >= iterVal:
            u1 = u1 - iter
            # print "u1 changed to", u1
        # else:
        # 	print "u1 not changed", u1

        unew1 = [u1]
        point1 = numpy.asarray(scipy.interpolate.splev(unew1, self.tck))
        unew2 = [u1 + iter]
        point2 = numpy.asarray(scipy.interpolate.splev(unew2, self.tck))

        newPoint1 = [point1[0][0], point1[1][0]]
        newPoint2 = [point2[0][0], point2[1][0]]

        # tangent vector
        vec = [newPoint2[0] - newPoint1[0], newPoint2[1] - newPoint1[1]]

        # print "vec=", vec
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

    # this matching algorithm tries to put the splines directly on top of each other

    def drawSpline(self, clr="0.5"):
        if not run_output.plots:
            return
        unew = numpy.arange(0, 1.01, 0.01)
        scipy.interpolate.splev(unew, self.tck)

    def getU(self, u):
        if u < 0.0 or u > 1.0:
            logger.debug("%s %s", "ERROR: u =", u)
            raise InvariantError("getU: u < 0.0 or u > 1.0")

        unew = [u]
        newPoint = scipy.interpolate.splev(unew, self.tck)
        return [newPoint[0][0], newPoint[1][0]]

    def getUSet(self, u_set):
        for u in u_set:
            if u < 0.0 or u > 1.0:
                logger.debug("%s %s", "ERROR: u =", u)
                raise InvariantError("getUSet: u < 0.0 or u > 1.0")

        newPoints = scipy.interpolate.splev(u_set, self.tck)
        # zip the points together
        zipPoints = []
        for i in range(0, len(newPoints[0])):
            zipPoints.append([newPoints[0][i], newPoints[1][i]])

        return zipPoints

    def findUSet(self, points):
        """findU of each point, with one k-d tree query (per point the same search)."""
        if len(self.distPoints) == 0:
            self.precompute()
        pts = numpy.array([p[:2] for p in points], dtype=float).reshape(-1, 2)
        idx = numpy.asarray(self.denseTree.query(pts)[1])
        return numpy.clip(idx / 1000.0, 0.0, 1.0).tolist()

    def getUVectorSet(self, u_set, iter=0.01):
        """getUVector of each u, with one splev call per end point: splev evaluates each u on its
        own, and the norm uses libm pow, as Python's float ** 2."""
        if len(u_set) == 0:
            return []
        u = numpy.asarray(u_set, dtype=float)
        if ((u < 0.0) | (u > 1.0)).any():
            raise InvariantError("getUVectorSet: u < 0.0 or u > 1.0")
        u = numpy.where(u >= 1.0 - iter, u - iter, u)
        x1, y1 = numpy.asarray(scipy.interpolate.splev(u, self.tck))
        x2, y2 = numpy.asarray(scipy.interpolate.splev(u + iter, self.tck))
        dx = x2 - x1
        dy = y2 - y1
        two = numpy.full(dx.shape, 2.0)
        mag = numpy.sqrt(numpy.power(dx, two) + numpy.power(dy, two))
        return numpy.column_stack((dx / mag, dy / mag)).tolist()

    def getUVecSet(self, u_set):

        for u in u_set:
            if u < 0.0 or u > 1.0:
                logger.debug("%s %s", "ERROR: u =", u)
                raise InvariantError("getUVecSet: u < 0.0 or u > 1.0")

        newPoints = scipy.interpolate.splev(u_set, self.tck)

        # tangent from the points at u and u + 0.01 (u - 0.01 and u near the end); splev evaluates
        # each u on its own, so one call per array gives the per-point values
        iter = 0.01
        u = numpy.asarray(u_set, dtype=float)
        u = numpy.where(u > 1.0 - iter, u - iter, u)
        x1, y1 = numpy.asarray(scipy.interpolate.splev(u, self.tck))
        x2, y2 = numpy.asarray(scipy.interpolate.splev(u + iter, self.tck))
        dx = x2 - x1
        dy = y2 - y1
        mag = numpy.sqrt(dx**2 + dy**2)
        angles = numpy.arccos(dx / mag)
        # asin(v) < 0 exactly when v < 0
        angles = numpy.where(dy / mag < 0, -angles, angles)

        return [[newPoints[0][i], newPoints[1][i], angles[i].item()] for i in range(len(u_set))]

    def findClosestPoint(self, pos):
        # find closest location on spline to pos
        # we do this in three nested searches,
        # sampling 10 uniformly distributed points at each level

        if len(self.distPoints) == 0:
            self.precompute()

        # remove angle if it's there
        queryPoint = [pos[0], pos[1]]

        minVal, min_i = self.denseTree.query(array(queryPoint))

        uVal = min_i / 1000.0

        if uVal > 1.0:
            uVal = 1.0
        elif uVal < 0.0:
            uVal = 0.0

        return minVal, uVal, self.densePoints[min_i]

    def findMinDistancePoint(self, points, pos):

        # compute distances of each point to pos
        minVal = 10e9
        min_i = 0
        for i in range(0, len(points)):
            p = points[i]
            dist = sqrt((p[0] - pos[0]) ** 2 + (p[1] - pos[1]) ** 2)
            if dist < minVal:
                min_i = i
                minVal = dist

        return minVal, min_i
