"""Point, offset and covariance helpers for the ICP drivers in gen_icp: offsets in the SE(2) frame, closest points, enclosing circles and GPAC covariances (moved from gen_icp)."""

import math
from copy import copy

import numpy as np
from numba import njit

from darkmapper.errors import DegenerateInputError

from . import functions
from .legacy_pose import Pose


def computeOffset(point1, point2, ang1, ang2):
    # corner points and orientations
    overlapPoint1Pose = [point1[0], point1[1], ang1]
    overlapPoint2Pose = [point2[0], point2[1], ang2]

    # convert the desired intersection point on curve 1 into global coordinates
    poseProfile1 = Pose([0.0, 0.0, 0.0])

    # now convert this point into a pose, and perform the inverse transform using corner2Pose
    desGlobalPose2 = Pose(overlapPoint1Pose)

    # perform inverse offset from the destination pose
    negCurve2Pose = desGlobalPose2.doInverse(overlapPoint2Pose)

    # relative pose between pose 1 and pose 2 to make corners coincide and same angle
    resPose2 = desGlobalPose2.convertLocalOffsetToGlobal(negCurve2Pose)
    localOffset = poseProfile1.convertGlobalPoseToLocal(resPose2)

    return [localOffset[0], localOffset[1], localOffset[2]]


def dispPoint(p, offset):

    xd = offset[0]
    yd = offset[1]
    theta = offset[2]

    px = p[0]
    py = p[1]

    tx = px * math.cos(theta) - py * math.sin(theta) + xd
    ty = px * math.sin(theta) + py * math.cos(theta) + yd

    p_off = [tx, ty]

    Cv = p[2]

    r11 = math.cos(theta)
    r12 = -math.sin(theta)
    r21 = math.sin(theta)
    r22 = r11

    c11 = Cv[0][0]
    c12 = Cv[0][1]
    c21 = Cv[1][0]
    c22 = Cv[1][1]

    res11 = r11 * (c11 * r11 + c12 * r12) + r12 * (c21 * r11 + c22 * r12)
    res12 = r11 * (c11 * r21 + c12 * r22) + r12 * (c21 * r21 + c22 * r22)
    res21 = r21 * (c11 * r11 + c12 * r12) + r22 * (c21 * r11 + c22 * r12)
    res22 = r21 * (c11 * r21 + c12 * r22) + r22 * (c21 * r21 + c22 * r22)

    Ca = [[res11, res12], [res21, res22]]
    p_off.append(Ca)

    return p_off


def dispOffset(p, offset):
    xd = offset[0]
    yd = offset[1]
    theta = offset[2]

    px = p[0]
    py = p[1]

    p_off = [
        px * math.cos(theta) - py * math.sin(theta) + xd,
        px * math.sin(theta) + py * math.cos(theta) + yd,
    ]

    return p_off


def computeVectorCovariance(vec, x_var, y_var):

    c11 = x_var
    c12 = c21 = 0.0
    c22 = y_var

    mag = math.sqrt(vec[0] ** 2 + vec[1] ** 2)
    normVec = [vec[0] / mag, vec[1] / mag]

    if normVec[1] == 0:
        r22 = r11 = 1.0
        r12 = r21 = 0.0

    else:
        B = -1 / (normVec[1] + normVec[0] ** 2 / normVec[1])
        A = -normVec[0] * B / normVec[1]

        r22 = r11 = A
        r12 = -B
        r21 = B

    res11 = r11 * (c11 * r11 + c12 * r21) + r21 * (c21 * r11 + c22 * r21)
    res12 = r11 * (c11 * r12 + c12 * r22) + r21 * (c21 * r12 + c22 * r22)
    res21 = r12 * (c11 * r11 + c12 * r21) + r22 * (c21 * r11 + c22 * r21)
    res22 = r12 * (c11 * r12 + c12 * r22) + r22 * (c21 * r12 + c22 * r22)

    Ca = [[res11, res12], [res21, res22]]

    return Ca


def findClosestPointInA(a_trans, b):

    minDist = 1e100
    minPoint = None
    min_i = 0

    for i in range(len(a_trans)):
        p = a_trans[i]

        dist = math.sqrt((p[0] - b[0]) ** 2 + (p[1] - b[1]) ** 2)
        if dist < minDist:
            minPoint = p
            minDist = dist
            min_i = i

    if minPoint is None:
        raise DegenerateInputError(f"no closest point among {len(a_trans)} points")
    return copy(minPoint), min_i, minDist


def findClosestPointWithAngle(points1, pnt, angleThresh):

    ax = pnt[0]
    ay = pnt[1]
    a_theta = pnt[2]

    minDist = 1e100
    minPoint = None
    minI = 0

    for i in range(len(points1)):
        p = points1[i]

        angDiff = abs(functions.normalizeAngle(a_theta - p[2]))

        if angleThresh > angDiff or (math.pi - angleThresh) < angDiff:
            dist = math.sqrt((p[0] - ax) ** 2 + (p[1] - ay) ** 2)
            if dist < minDist:
                minPoint = p
                minDist = dist
                minI = i

    # no point within the angle: (None, 0, inf), which every distance threshold rejects
    if minPoint is None:
        return None, 0, math.inf
    return copy(minPoint), minI, minDist


def closestPointsWithAngle(points1, points2, angleThresh):
    """findClosestPointWithAngle(points1, p, angleThresh) for every p of points2, as index and
    distance lists: the same angle test (the legacy normalizeAngle, by 2 pi steps), distance
    and first-of-equal choice per point, for all points at once. A point with no point of
    points1 within the angle gets (0, inf)."""
    a = np.asarray([p[:3] for p in points1], dtype=float).reshape(-1, 3)
    b = np.asarray([p[:3] for p in points2], dtype=float).reshape(-1, 3)
    if len(a) == 0:
        return [0] * len(b), [math.inf] * len(b)
    angDiff = b[:, 2:3] - a[:, 2]
    while (big := angDiff > math.pi).any():
        angDiff[big] -= 2 * math.pi
    while (small := angDiff <= -math.pi).any():
        angDiff[small] += 2 * math.pi
    angDiff = np.abs(angDiff)
    inAngle = (angleThresh > angDiff) | ((math.pi - angleThresh) < angDiff)
    dx = a[:, 0] - b[:, 0:1]
    dy = a[:, 1] - b[:, 1:2]
    # libm pow, as Python's float ** 2: x * x (numpy's ** 2) differs from it in the last bit
    two = np.full(dx.shape, 2.0)
    dist = np.sqrt(np.power(dx, two) + np.power(dy, two))
    dist[~inAngle] = math.inf
    idx = np.argmin(dist, axis=1)
    best = dist[np.arange(len(b)), idx]
    idx[best == math.inf] = 0
    return idx.tolist(), best.tolist()


def findClosestPointInB(b_data, a, offset):

    xd = offset[0]
    yd = offset[1]
    theta = offset[2]

    ax = a[0]
    ay = a[1]
    a_off = [
        ax * math.cos(theta) - ay * math.sin(theta) + xd,
        ax * math.sin(theta) + ay * math.cos(theta) + yd,
    ]

    minDist = 1e100
    minPoint = None

    for p in b_data:
        dist = math.sqrt((p[0] - a_off[0]) ** 2 + (p[1] - a_off[1]) ** 2)
        if dist < minDist:
            minPoint = p
            minDist = dist

    if minPoint is not None:
        return copy(minPoint), minDist
    else:
        raise DegenerateInputError("findClosestPointInB: not (minPoint is not None)")


def addGPACVectorCovariance(points, high_var=1.0, low_var=0.001):

    newPoints = []

    for p in points:
        C = [[high_var, 0.0], [0.0, high_var]]

        # the covariance matrix that enforces the point-to-plane constraint
        normVec = [math.cos(p[2] + math.pi / 2.0), math.sin(p[2] + math.pi / 2.0)]
        C = computeVectorCovariance(normVec, low_var, high_var)

        newPoints.append([p[0], p[1], C])

    return newPoints


def isInCircle(p, radius, center):

    dist = math.sqrt((p[0] - center[0]) ** 2 + (p[1] - center[1]) ** 2)
    if dist < radius:
        return True

    return False


@njit(cache=True)
def closest_index(xs, ys, bx, by):
    """Index and distance of the point (xs[i], ys[i]) closest to (bx, by): the first of equal
    minima, with findClosestPointInA's arithmetic. -1 for no points."""
    min_dist = 1e100
    min_i = -1
    for i in range(xs.shape[0]):
        dist = math.sqrt((xs[i] - bx) ** 2 + (ys[i] - by) ** 2)
        if dist < min_dist:
            min_dist = dist
            min_i = i
    return min_i, min_dist


@njit(cache=True)
def _farthest_pair(xs, ys):
    max_a = 0.0
    i1 = -1
    i2 = -1
    for i in range(xs.shape[0]):
        for j in range(i + 1, xs.shape[0]):
            dist = math.sqrt((xs[i] - xs[j]) ** 2 + (ys[i] - ys[j]) ** 2)
            if dist > max_a:
                max_a = dist
                i1 = i
                i2 = j
    return max_a, i1, i2


def xy_arrays(points):
    """x and y of points ([x, y, ...]) as float arrays, for closest_index."""
    return np.array([p[0] for p in points], dtype=np.float64), np.array(
        [p[1] for p in points], dtype=np.float64
    )


def closest_finder(points):
    """A function b -> (index, distance) of the point of ``points`` closest to b, for many
    queries against the same points: findClosestPointInA without its copy of the point, by
    closest_index."""
    xs, ys = xy_arrays(points)

    def find(b):
        i, dist = closest_index(xs, ys, b[0], b[1])
        if i < 0:
            raise DegenerateInputError(f"no closest point among {len(points)} points")
        return i, dist

    return find


def computeEnclosingCircle(a_data):

    if len(a_data) == 0:
        raise DegenerateInputError("enclosing circle of no points")
    maxA, i1, i2 = _farthest_pair(*xy_arrays(a_data))
    # one point, or all points equal: the circle of radius 0 at that point (the legacy code
    # indexed an empty list)
    a_p1 = a_data[i1] if i1 >= 0 else a_data[0]
    a_p2 = a_data[i2] if i2 >= 0 else a_data[0]

    radiusA = maxA / 2.0

    centerA = [(a_p1[0] + a_p2[0]) / 2.0, (a_p1[1] + a_p2[1]) / 2.0]

    return radiusA, centerA
