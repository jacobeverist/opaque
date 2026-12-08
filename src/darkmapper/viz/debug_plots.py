"""Debug plots of the mapper and estimator (``darkmapper run --plots``).

The algorithm modules call these only behind ``if run_output.plots:``, passing the data to draw.
Each function draws on the current pylab figure and saves a PNG named for its arguments and a
per-name counter, relative to the working directory (the run directory).
"""

import logging
from collections import defaultdict
from typing import Any

import numpy
import pylab

from darkmapper.mapping.icp_geometry import dispOffset
from darkmapper.mapping.legacy_pose import Pose
from darkmapper.mapping.skeleton_paths import computeGlobalControlPoses

logger = logging.getLogger(__name__)

pylab.ioff()

_counts: dict[Any, int] = defaultdict(int)


def next_count(*key: Any) -> int:
    """The number of earlier calls with this key; the plot file name counter."""
    n = _counts[key]
    _counts[key] += 1
    return n


def all_branch_plot(mapState, branchPathIDs) -> None:
    parentPathIDs = mapState.getParentHash()
    pylab.clf()
    for branchResult in mapState.jointBranchEvaluations.values():
        controlPoses_G = computeGlobalControlPoses(branchResult["controlSet"], parentPathIDs)
        branchPoses_L = branchResult["branchPoses_L"]

        for path in branchResult["splices_G"]:
            xP = [p[0] for p in path]
            yP = [p[1] for p in path]
            pylab.plot(xP, yP, color="k", zorder=9, alpha=0.10)

        xC = []
        yC = []
        xB = []
        yB = []
        for pathID in branchPathIDs:
            controlPose_G = controlPoses_G[pathID]
            currFrame = Pose(controlPose_G)

            xC.append(controlPose_G[0])
            yC.append(controlPose_G[1])

            branchPose_G = currFrame.convertLocalOffsetToGlobal(branchPoses_L[pathID])
            xB.append(branchPose_G[0])
            yB.append(branchPose_G[1])

        pylab.scatter(xB, yB, color="y", zorder=8)
        pylab.scatter(xC, yC, color="k", zorder=8)

    nodeID = len(mapState.nodePoses)
    hypID = mapState.hypothesisID
    pylab.title(f"nodeID: {nodeID} hyp: {hypID}")
    n = next_count("all_branch_plot", hypID)
    pylab.savefig(f"all_branch_plot_{nodeID:04d}_{hypID:02d}_{n:04d}.png")


def navigation(truth, est, path, goalPoint, allSplices) -> None:
    """Ground truth (walls, actual posture) in black, the estimated posture in blue."""
    pylab.clf()
    if truth is not None:
        for wall in truth.walls():
            w = numpy.asarray(wall, dtype=float)
            pylab.plot(w[:, 0], w[:, 1], color="k", alpha=0.5)
        actual = numpy.asarray(truth.posture(), dtype=float)
        pylab.plot(actual[:, 0], actual[:, 1], color="k", alpha=0.3, linewidth=4)
    if est is not None:
        e = numpy.asarray(est, dtype=float)
        pylab.plot(e[:, 0], e[:, 1], color="b", alpha=0.3, linewidth=4)

    if len(path) > 0:
        pylab.plot([p[0] for p in path], [p[1] for p in path], color="r", linewidth=2, zorder=2)

    if len(goalPoint) > 0:
        pylab.scatter([goalPoint[0]], [goalPoint[1]], color="k", zorder=3)

    for sPath in allSplices:
        skel = sPath["skelPath"]
        pylab.plot([p[0] for p in skel], [p[1] for p in skel], color="g", linewidth=2, zorder=1)

    pylab.gca().invert_yaxis()
    pylab.axis("equal")
    pylab.savefig(f"navEstimate_{next_count('navEstimate'):04d}.png")


def joint_branch(
    hypothesisID,
    numNodes,
    branchPathIDs,
    allPathIDs,
    arcDists,
    controlPoses_G,
    trimmedPaths,
    splicedPaths_G,
    spliceSkeleton_G,
    tipPoints_G,
    oldTipPoints_G,
    newBranchPoses_G,
    landmarks,
    totalMatchCount,
    distSum,
) -> None:
    pylab.clf()

    for pathID in branchPathIDs:
        childFrame = Pose(controlPoses_G[pathID])

        for splicePath in splicedPaths_G:
            pylab.plot(
                [p[0] for p in splicePath],
                [p[1] for p in splicePath],
                color="r",
                zorder=10,
                alpha=0.3,
            )

        xP = []
        yP = []
        for p in trimmedPaths[pathID]:
            p1 = childFrame.convertLocalToGlobal(p)
            xP.append(p1[0])
            yP.append(p1[1])
            pylab.plot(xP, yP, color="k", alpha=0.8, zorder=8)

        for edge in spliceSkeleton_G.edges():
            pylab.plot([edge[0][0], edge[1][0]], [edge[0][1], edge[1][1]], color="k", alpha=0.2)

        for tipPoint_G in tipPoints_G:
            pylab.scatter([tipPoint_G[0]], [tipPoint_G[1]], color="b", zorder=9)

        for tipPoint_G in oldTipPoints_G:
            pylab.scatter([tipPoint_G[0]], [tipPoint_G[1]], color="y", zorder=9)

        pylab.scatter(
            [newBranchPoses_G[pathID][0]], [newBranchPoses_G[pathID][1]], color="m", zorder=9
        )

    xP = []
    yP = []
    for pathID in allPathIDs:
        currFrame = Pose(controlPoses_G[pathID])
        for point_L, _pointThresh, _pointName in landmarks[pathID]:
            point_G = currFrame.convertLocalToGlobal(point_L)
            xP.append(point_G[0])
            yP.append(point_G[1])

    pylab.scatter(xP, yP, color="k", zorder=9)

    pylab.axis("equal")
    pylab.title(f"hyp {hypothesisID} nodeID {numNodes} {totalMatchCount} {distSum:1.2f}")

    lastPathID = branchPathIDs[-1] if branchPathIDs else 0
    arcStr = "".join(f"_{arcDists[pathID]:1.1f}" for pathID in branchPathIDs)
    nameStr = f"computeJointBranch_{hypothesisID:04d}_{numNodes:04d}_{lastPathID:04d}{arcStr}.png"
    pylab.savefig(nameStr)
    logger.debug("saving %s", nameStr)


def multi_departure(
    points2,
    initPose2,
    points2_offset,
    pathPoints,
    frontMarks,
    backMarks,
    title,
    fileName,
) -> None:
    """The departure of a node's medial axis from a path. ``frontMarks`` and ``backMarks`` are five
    points each (path maximum, tip match, departure, path index, new departure), drawn in blue,
    red, green, yellow and magenta."""
    pylab.clf()
    pylab.plot([p[0] for p in points2_offset], [p[1] for p in points2_offset], color="b")

    poseOrigin2 = Pose(initPose2)
    points2_offset2 = [poseOrigin2.convertLocalOffsetToGlobal(p) for p in points2]
    pylab.plot(
        [p[0] for p in points2_offset2], [p[1] for p in points2_offset2], color="b", alpha=0.5
    )

    for marks in (frontMarks, backMarks):
        for point, color in zip(marks, "brgym", strict=True):
            pylab.scatter([point[0]], [point[1]], color=color)

    pylab.plot([p[0] for p in pathPoints], [p[1] for p in pathPoints], color="r")

    pylab.axis("equal")
    pylab.title(title)
    pylab.savefig(fileName)


def curve_overlap(vecPoints1, vecPoints2, support_pairs, cost, overlapPlotCount) -> None:
    pylab.clf()
    pylab.plot([p[0] for p in vecPoints1], [p[1] for p in vecPoints1], color="r")
    pylab.plot([p[0] for p in vecPoints2], [p[1] for p in vecPoints2], color="b")

    for pair in support_pairs:
        pylab.plot([pair[0][0], pair[1][0]], [pair[0][1], pair[1][1]])

    pylab.xlim(-5, 10)
    pylab.ylim(-8, 8)
    pylab.title(f"cost = {cost:f}, count = {len(support_pairs)}")
    pylab.savefig(f"overlapCost_{overlapPlotCount:04d}.png")


def shoot(
    medialLongPaths,
    globalJunctionPose,
    theoryMedialLongPaths,
    vertices,
    leafToLeafPaths,
    juncDists,
    juncAngSet,
    hypothesisID,
    pathID,
    maxNodeID,
    topCount,
    color,
    nodeSet,
    nodePoses,
    poseData,
    localLandmarks,
):
    """Plot the long paths and the node hulls."""
    pylab.clf()

    for path in medialLongPaths:
        xP = []
        yP = []
        for p in path:
            xP.append(p[0])
            yP.append(p[1])

        pylab.plot(xP, yP)

    if globalJunctionPose is not None:
        for path in theoryMedialLongPaths:
            xP = []
            yP = []
            for p in path:
                xP.append(p[0])
                yP.append(p[1])

            pylab.plot(xP, yP, color="k")

    if globalJunctionPose is not None:
        pylab.scatter(
            [
                globalJunctionPose[0],
            ],
            [
                globalJunctionPose[1],
            ],
            color="k",
        )

    xP = []
    yP = []
    for p in vertices:
        xP.append(p[0])
        yP.append(p[1])
    pylab.plot(xP, yP, color="r")

    sizes = []
    for path in leafToLeafPaths:
        sizes.append(len(path))

    bufStr1 = ""
    for dist in juncDists:
        if dist is not None:
            bufStr1 += f"{dist:1.2f} "

    bufStr2 = ""
    for juncAngs in juncAngSet:
        for angs in juncAngs:
            if angs is not None:
                bufStr2 += f"{angs[0]:1.2f} {angs[1]:1.2f} "

    pylab.axis("equal")
    pylab.title(f"Path {hypothesisID} {pathID} {sizes} {bufStr1} {bufStr2}")
    nameStr = f"medialOut2_{hypothesisID:02d}_{maxNodeID:03d}_{topCount:04d}.png"
    pylab.savefig(nameStr)
    logger.debug("saving %s", nameStr)

    # 1) plot the pose of local splines and postures
    # 2) plot the alpha shape of the union of pose alpha shapes and medial axis tree
    # 3) plot the alpha shape of the union of pose alpha shapes and the long medial axis
    # 4) plot the trimmed path

    pylab.clf()

    xP = []
    yP = []

    for path in medialLongPaths:
        xP = []
        yP = []
        for p in path:
            xP.append(p[0])
            yP.append(p[1])

        pylab.plot(xP, yP, color=color, linewidth=4)

    if globalJunctionPose is not None:
        for path in theoryMedialLongPaths:
            xP = []
            yP = []
            for p in path:
                xP.append(p[0])
                yP.append(p[1])

            pylab.plot(xP, yP, color="k")

    logger.debug("%s %s %s %s", "drawing pathID", pathID, "for nodes:", nodeSet)
    for nodeID in nodeSet:
        xP = []
        yP = []

        estPose1 = nodePoses[nodeID]

        if poseData.nodes[nodeID].isBowtie:
            hull1 = poseData.nodes[nodeID].aHull
        else:
            hull1 = poseData.nodes[nodeID].aHull

        # set the origin of pose 1
        poseOrigin = Pose(estPose1)

        points = []
        for p in hull1:
            p1 = poseOrigin.convertLocalToGlobal(p)
            points.append(p1)

        for p in points:
            xP.append(p[0])
            yP.append(p[1])

        pylab.plot(xP, yP, color=color)

    xP = []
    yP = []
    for p in vertices:
        xP.append(p[0])
        yP.append(p[1])

    pylab.plot(xP, yP, "--", color=color, linewidth=4)

    xP = []
    yP = []
    for point_L, _pThresh, _pName in localLandmarks:
        xP.append(point_L[0])
        yP.append(point_L[1])

    pylab.scatter(xP, yP, zorder=9, color="k")

    if globalJunctionPose is not None:
        pylab.scatter(
            [
                globalJunctionPose[0],
            ],
            [
                globalJunctionPose[1],
            ],
            color="m",
            zorder=10,
        )

    logger.debug("%s %s", "pathAndHull:", topCount)

    pylab.axis("equal")
    pylab.title(f"Path {hypothesisID} {pathID} {maxNodeID}")
    pylab.savefig(f"pathAndHull_{hypothesisID:02d}_{maxNodeID:03d}_{topCount:04d}.png")


def spliced_paths(mapState, termList, splices) -> None:
    pylab.clf()
    pylab.scatter(
        [term[0] for term in termList],
        [term[1] for term in termList],
        color="g",
        linewidth=1,
        zorder=11,
        alpha=0.9,
    )

    for sPath in splices:
        path = sPath["skelPath"]
        pylab.plot([p[0] for p in path], [p[1] for p in path], color="b", zorder=2)

    hypID = mapState.hypothesisID
    n = next_count("newSplicedPath", hypID)
    pylab.title(f"Spliced Paths, pathIDs = {mapState.getPathIDs()}")
    pylab.savefig(f"newSplicedPath_{hypID:04d}_{mapState.poseData.numNodes:04d}_{n:04d}.png")


def plot_env(axes) -> None:
    """The cross-junction test walls (test 6) used in the ICP plots, drawn on ``axes``."""
    wall1 = [
        [-14.0, -0.2],
        [-4.0, -0.2],
        [-4, -5.2],
        [-3.6, -5.2],
        [-3.6, -0.2],
        [2.0, -0.2],
        [2.0, 0.2],
    ]
    wall2 = [[-14.0, 0.2], [-4.0, 0.2], [-4.0, 5.2], [-3.6, 5.2], [-3.6, 0.2], [2.0, 0.2]]
    wall2.reverse()
    wall5 = [wall2[-1], wall1[0]]

    for wall in (wall1, wall2, wall5):
        axes.plot([p[0] + 6.0 for p in wall], [p[1] for p in wall], linewidth=2, color="g")


def overlap_icp_gpu2(
    estPose1, rootPose1, rootPose2, offset, poly1, points2, point1, point2, currAng, inPlace, n1, n2
) -> None:
    """The medial axes of two nodes at the pose found by ``overlapICP_GPU2``."""
    poseOrigin = Pose(estPose1)

    fig1 = pylab.figure(1)
    fig1.clf()
    axes2 = fig1.add_subplot(111)

    xP = []
    yP = []
    for b in poly1:
        p1 = poseOrigin.convertLocalToGlobal(b)
        xP.append(p1[0])
        yP.append(p1[1])
    axes2.plot(xP, yP, linewidth=1, color=(0.0, 0.0, 1.0))

    xP = []
    yP = []
    for b in points2:
        p1 = poseOrigin.convertLocalToGlobal(dispOffset([b[0], b[1]], offset))
        xP.append(p1[0])
        yP.append(p1[1])
    axes2.plot(xP, yP, linewidth=1, color=(1.0, 0.0, 0.0))

    p1 = poseOrigin.convertLocalToGlobal(point1)
    p2 = poseOrigin.convertLocalToGlobal(dispOffset(point2, offset))
    axes2.scatter([p1[0], p2[0]], [p1[1], p2[1]], color="b")

    gpac1 = poseOrigin.convertLocalToGlobal(rootPose2)
    gpac2 = poseOrigin.convertLocalToGlobal(dispOffset(rootPose1, offset))
    axes2.scatter([gpac1[0], gpac2[0]], [gpac1[1], gpac2[1]], color="r")

    plot_env(axes2)

    axes2.set_title(f"{n1!r} {n2!r}, ang = {currAng:1.3f}, inplace={int(inPlace)}")
    axes2.set_xlim(estPose1[0] - 4, estPose1[0] + 4)
    axes2.set_ylim(estPose1[1] - 3, estPose1[1] + 3)
    fig1.savefig(f"ICP_plot_{n1:06d}_{n2:06d}_{next_count('ICP_plot'):06d}.png")
    pylab.clf()
    pylab.figure(1)
