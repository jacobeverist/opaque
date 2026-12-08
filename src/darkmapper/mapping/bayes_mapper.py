import json
import logging
import random
import time
from copy import copy, deepcopy
from math import pi
from typing import Any

import matplotlib.pyplot as plt
import pylab
from numpy import matrix

from darkmapper import fallbacks
from darkmapper import output as run_output
from darkmapper.errors import DegenerateInputError, NoSolutionError
from darkmapper.estimation.pose_particles import (
    batchDisplaceParticles,
    drawPoseParticles,
    localizePoseParticles,
)
from darkmapper.perception.io import to_plain

from . import icp_geometry
from .functions import printStack
from .legacy_pose import Pose
from .local_node import computeHullAxis
from .map_process import addToPaths2
from .map_state import MapState
from .pose_data import PoseData, freeze
from .skeleton_paths import computeGlobalControlPoses

logger = logging.getLogger(__name__)

# what a pose step of a stop (particle displacement, localization) changes in a map hypothesis
POSE_STEP_STATE = (
    "poseParticles",
    "nodePoses",
    "nodeRawPoses",
    "pathClasses",
    "currMaxIndex",
    "isNoLocalize",
)


def pose_step(mapState, nodeIDs, step, fn, *args):
    """Run a pose step of a stop, ``fn(mapState, *args)``. If it finds no answer or its input is
    degenerate, the stop keeps the poses it had before the step: the hypothesis's particles,
    node poses and paths are restored (``stop_pose_kept``; strict mode raises). A bug is not
    caught."""
    saved = {name: deepcopy(getattr(mapState, name)) for name in POSE_STEP_STATE}
    try:
        fn(mapState, *args)
    except (NoSolutionError, DegenerateInputError) as err:
        fallbacks.fallback(
            "stop_pose_kept", err, nodeIDs[0], f"{step} found no answer: poses from before it kept"
        )
        for name, value in saved.items():
            setattr(mapState, name, value)
        mapState.generatePaths()


class BayesMapper:
    def __init__(self, walls, args=None):

        self.args = args

        self.walls = walls

        self.poseData = PoseData()

        self.poseData.numNodes = 0
        # (field, node ID) -> (entry, its JSON text), for saveState
        self._jsonCache: dict = {}

        # the map; saved state files number it 0
        self.mapState = MapState(self.poseData, 0, args=self.args)

        self.shootIDs = 1

        self.poseData.medialAxes = {}
        self.poseData.aHulls = {}
        self.poseData.isBowties = {}
        self.poseData.faceDirs = {}
        self.poseData.travelDirs = {}
        self.poseData.medialLongPaths = {}
        self.poseData.numLeafs = {}
        self.poseData.correctedPostures = {}
        self.poseData.isNodeFeatureless = {}
        self.poseData.frontProbeError = {}
        self.poseData.backProbeError = {}
        self.poseData.spatialFeatures = {}

        self.pathDrawCount = 0
        self.pathPlotCount = 0
        self.statePlotCount = 0
        self.trimCount = 0
        self.multiDepCount = 0
        self.profCount = 0

        self.tempCount = 0

        self.colors = []
        self.colors.append([0, 0, 255])
        self.colors.append([0, 255, 0])
        self.colors.append([255, 0, 0])
        self.colors.append([255, 0, 255])
        self.colors.append([255, 255, 0])
        self.colors.append([0, 255, 255])

        for color in self.colors:
            color[0] = float(color[0]) / 256.0
            color[1] = float(color[1]) / 256.0
            color[2] = float(color[2]) / 256.0

        for _i in range(1000):
            self.colors.append((random.random(), random.random(), random.random()))

        self.E_overlap = matrix([[0.1, 0.0, 0.0], [0.0, 0.01, 0.0], [0.0, 0.0, 0.02]])

        self.E_inplace = matrix([[0.05, 0.0, 0.0], [0.0, 0.05, 0.0], [0.0, 0.0, pi / 16.0]])

    @property
    def numNodes(self):
        return self.poseData.numNodes

    def loadNewNode(self, newNode):
        """Add a node's data to the map and every hypothesis; returns its ID. The stop's nodes
        are integrated together by ``integrateStop``."""

        nodeID = self.poseData.numNodes

        logger.debug("incrementing numNodes")
        logger.debug("%s", self.poseData.numNodes)
        self.poseData.numNodes += 1
        logger.debug("%s", self.poseData.numNodes)

        # frozen copies: every hypothesis shares them, and the node keeps its own data
        hull1, medial1 = computeHullAxis(nodeID, newNode, tailCutOff=False)
        p = self.poseData
        p.aHulls[nodeID] = freeze(hull1)
        p.medialAxes[nodeID] = freeze(medial1)
        p.numLeafs[nodeID] = newNode.getNumLeafs()
        p.faceDirs[nodeID] = newNode.faceDir
        p.isBowties[nodeID] = newNode.isBowtie
        p.medialLongPaths[nodeID] = freeze(newNode.medialLongPaths)
        p.correctedPostures[nodeID] = freeze(newNode.getStableGPACPosture())
        p.isNodeFeatureless[nodeID] = newNode.getIsFeatureless()
        p.frontProbeError[nodeID] = freeze(newNode.frontProbeError)
        p.backProbeError[nodeID] = freeze(newNode.backProbeError)
        p.travelDirs[nodeID] = newNode.travelDir
        p.spatialFeatures[nodeID] = freeze(newNode.spatialFeatures)
        if newNode.odomPose is not None and newNode.faceDir:
            # a stop placed by odometry; the first stop's delta is None
            p.odomDeltas[nodeID] = freeze(newNode.odomDelta)

        mapState = self.mapState
        mapState.updatePoseData(self.poseData)

        logger.debug("%s %s", "loading", nodeID)

        mapState.gndPoses[nodeID] = newNode.getGndGlobalGPACPose()
        mapState.gndRawPoses[nodeID] = newNode.getGndPose()
        mapState.nodePoses[nodeID] = newNode.getGlobalGPACPose()

        # FIXME:  raw pose does not get updated yet with GPAC pose

        mapState.nodeRawPoses[nodeID] = newNode.getEstPose()

        return nodeID

    def integrateStop(self, nodeIDs):
        """Integrate the loaded nodes of one stop: displace the particles from the previous
        stop, check for branching, add the nodes to the paths and localize."""
        prevNodeIDs = self.poseData.stops[-1] if self.poseData.stops else None
        stop = freeze(list(nodeIDs))
        self.poseData.stops.append(stop)
        self.mapState.poseData.stops.append(stop)
        self.integrateNode(self.mapState, nodeIDs, prevNodeIDs)

    def integrateNode(self, mapState, nodeIDs, prevNodeIDs):
        # ponytail: a stop is a front and a back sweep; N sweeps per stop is plan step 3b
        nodeID1, nodeID2 = nodeIDs

        logger.info("integrating stop %s", nodeIDs)

        if prevNodeIDs is not None:
            # ESTIMATE TRAVEL WITH MEDIAL OVERLAP CONSTRAINT FROM THE PREVIOUS STOP
            time1 = time.time()
            pose_step(
                mapState,
                nodeIDs,
                "displacement",
                batchDisplaceParticles,
                nodeID1,
                nodeID2,
                prevNodeIDs,
            )

            drawPoseParticles(mapState)
            time2 = time.time()
            logger.debug("%s %s", "TIME displace =", time2 - time1)

        logger.debug("%s %s %s", "nodeID1, nodeID2 =", nodeID1, nodeID2)

        # CHECK FOR A BRANCHING EVENT

        mapState.isNodeBranching[nodeID1] = False
        mapState.isNodeBranching[nodeID2] = False

        time1 = time.time()
        self.shootIDs = addToPaths2(self.shootIDs, mapState, nodeID1, nodeID2)
        drawPoseParticles(mapState)
        time2 = time.time()
        logger.debug("%s %s", "TIME addToPaths =", time2 - time1)

        time1 = time.time()

        pose_step(
            mapState,
            nodeIDs,
            "localization",
            localizePoseParticles,
            nodeID1,
            nodeID2,
            prevNodeIDs,
        )

        time2 = time.time()

        logger.debug("%s %s", "TIME localize =", time2 - time1)

        # merge a shoot if it does not diverge
        isSubsumed = False
        logger.debug("%s %s", "branchDivergeCount:", mapState.branchDivergeCount)
        for val in list(mapState.branchDivergeCount.values()):
            if val >= 2:
                isSubsumed = True
        while isSubsumed:
            logger.debug("%s %s", "branchDivergeCount:", mapState.branchDivergeCount)
            for pathID, divergeCount in mapState.branchDivergeCount.items():
                if divergeCount >= 2:
                    mapState.mergePath(pathID)
                    mapState.generatePaths()
                    drawPoseParticles(mapState)
                    break
            isSubsumed = False
            for val in list(mapState.branchDivergeCount.values()):
                if val >= 2:
                    isSubsumed = True

        if fallbacks.strict():
            mapState.checkInvariants(nodeIDs)

        self.drawPathAndHull2(mapState)

    def saveState(self):
        """Write ``stateSave_<node>.json`` and ``mapStateSave_<id>_<node>.json`` into the cwd."""
        p = self.poseData
        state = {
            "walls": self.walls,
            "numNodes": p.numNodes,
            "particleIDs": 1,
            "medialAxes": p.medialAxes,
            "aHulls": p.aHulls,
            "isBowties": p.isBowties,
            "faceDirs": p.faceDirs,
            "medialLongPaths": p.medialLongPaths,
            "numLeafs": p.numLeafs,
            "correctedPostures": p.correctedPostures,
            "isNodeFeatureless": p.isNodeFeatureless,
            "frontProbeError": p.frontProbeError,
            "backProbeError": p.backProbeError,
            "travelDirs": p.travelDirs,
            "spatialFeatures": p.spatialFeatures,
            "mapHypIDs": [0],
        }
        saveCount = p.numNodes - 1
        # json.dump's text, but each node's entry is encoded once: entries do not change after
        # the node is loaded (PoseData.snapshot), so rewriting them every stop was most of the
        # time of a long run
        fields = []
        for name, value in state.items():
            fields.append("%s: %s" % (json.dumps(name), self._fieldJson(name, value)))
        with open("stateSave_%04u.json" % saveCount, "w") as f:
            f.write("{" + ", ".join(fields) + "}")

        self.mapState.saveState(saveCount)

    def _fieldJson(self, name, value):
        if not isinstance(value, dict) or not all(type(k) is int or type(k) is str for k in value):
            return json.dumps(value, default=to_plain)
        items = []
        for k, v in value.items():
            hit = self._jsonCache.get((name, k))
            if hit is None or hit[0] is not v:
                hit = (v, json.dumps(v, default=to_plain))
                self._jsonCache[(name, k)] = hit
            items.append("%s: %s" % (json.dumps(str(k)), hit[1]))
        return "{" + ", ".join(items) + "}"

    def getNearestPathPoint(self, originPoint):
        return self.mapState.getNearestPathPoint(originPoint)

    def computeNavigationPath(self, startPose, endPose):
        return self.mapState.computeNavigationPath(startPose, endPose)

    def plotEnv(self, axes: Any = 0):

        if not run_output.plots:
            return
        walls = self.walls

        if axes == 0:
            for wall in walls:
                xP = []
                yP = []
                for i in range(len(wall)):
                    p = copy(wall[i])
                    xP.append(p[0])
                    yP.append(p[1])

                pylab.plot(xP, yP, linewidth=2, color="g", zorder=0)

        else:
            for wall in walls:
                xP = []
                yP = []
                for i in range(len(wall)):
                    p = copy(wall[i])
                    xP.append(p[0])
                    yP.append(p[1])

                axes.plot(xP, yP, linewidth=2, color="g", zorder=0)

    def drawPathAndHull2(self, mapState):
        # 1) plot the pose of local splines and postures
        # 2) plot the alpha shape of the union of pose alpha shapes and medial axis tree
        # 3) plot the alpha shape of the union of pose alpha shapes and the long medial axis
        # 4) plot the trimmed path

        if not run_output.plots:
            return
        fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, sharex=True, sharey=True)
        fig.set_size_inches(16, 12)
        fig.tight_layout(pad=4.0)

        ax1.set_xlim(-10, 10)
        ax1.set_aspect("equal")

        poses = []
        for i in range(self.poseData.numNodes):
            poses.append(mapState.getNodePose(i))

        for i in range(self.poseData.numNodes):
            hull = self.poseData.aHulls[i]
            currPose = mapState.getNodePose(i)

            Pose(currPose)
            posture1 = self.poseData.correctedPostures[i]

            posture_trans = []
            for p in posture1:
                posture_trans.append(icp_geometry.dispOffset(p, currPose))

            hull_trans = []
            for p in hull:
                hull_trans.append(icp_geometry.dispOffset(p, currPose))

            xP = []
            yP = []
            for p in posture_trans:
                xP.append(p[0])
                yP.append(p[1])
            ax1.plot(xP, yP, color="b")

            xP = []
            yP = []
            for p in hull_trans:
                xP.append(p[0])
                yP.append(p[1])
            ax2.plot(xP, yP, color="b")

        xP = []
        yP = []
        for pose in poses:
            xP.append(pose[0])
            yP.append(pose[1])
        ax1.scatter(xP, yP, color="k", linewidth=1, zorder=10)

        ax1.set_title("%d Poses" % self.poseData.numNodes)
        ax2.set_title("%d Poses" % self.poseData.numNodes)

        # plot 3

        pathIDs = mapState.getPathIDs()

        allNodes = []
        for k in pathIDs:
            nodeSet = mapState.getNodes(k)
            allNodes += copy(nodeSet)

        allNodes.sort()

        highestNodeID = allNodes[-1] if allNodes else -1  # names the plot file only

        """

		xP = []
		yP = []
		for p in vertices:
			xP.append(p[0])
			yP.append(p[1])
		pylab.plot(xP,yP, color='r')

		sizes = []
		for path in longPaths:
			sizes.append(len(path))

		bufStr1 = ""
		for dist in juncDists:
			if dist != None:
				bufStr1 += "%1.2f " % dist


		bufStr2 = ""
		for juncAngs in juncAngSet:
			for angs in juncAngs:
				if angs != None:
					bufStr2 += "%1.2f %1.2f " % (angs[0],angs[1])

		pylab.axis("equal")
		pylab.title("Path %d %s %s %s" % (pathID, sizes,bufStr1,bufStr2))
		pylab.savefig("medialOut2_%04u.png" % self.topCount)
		print "saving medialOut2_%04u.png" % self.topCount
		self.topCount += 1
		"""

        # convert the controlPose to coordinates local to the parent frame
        parentPathIDs = mapState.getParentHash()

        # control state of maximum likelihood particle determine's location of shoot frame
        controlPoses = mapState.getControlPoses()
        globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

        for k in pathIDs:
            shootControlPose_G = globalControlPoses_G[k]
            currFrame = Pose(shootControlPose_G)

            for path in mapState.localLeaf2LeafPathJunctions[k]["longPaths"]:
                xP = []
                yP = []
                for p in path:
                    p1 = currFrame.convertLocalToGlobal(p)
                    xP.append(p1[0])
                    yP.append(p1[1])

                ax3.plot(xP, yP, color=self.colors[k], linewidth=4)

            nodeSet = mapState.getNodes(k)

            logger.debug("%s %s %s %s", "drawing pathID", k, "for nodes:", nodeSet)

            xP = []
            yP = []
            for p in mapState.hulls[k]:
                xP.append(p[0])
                yP.append(p[1])

            ax3.plot(xP, yP, color=self.colors[k], linewidth=1)

        for k in pathIDs:
            globJuncPose = mapState.getGlobalJunctionPose(k)
            if globJuncPose is not None:
                ax3.scatter(
                    [
                        globJuncPose[0],
                    ],
                    [
                        globJuncPose[1],
                    ],
                    color="k",
                    zorder=10,
                )

        self.plotEnv(ax1)
        self.plotEnv(ax2)
        self.plotEnv(ax3)
        self.plotEnv(ax4)

        logger.debug("%s %s", "quadPath:", self.pathDrawCount)
        printStack()

        if run_output.plots:
            ax1.set_title("Pose Robot Static Postures")
            ax2.set_title("Pose Alpha Shapes")
            ax3.set_title("Pose Union Medial Axes")
            ax4.set_title("Trimmed Paths")

            fig.suptitle(
                "paths: %s, nodeID: %d"
                % (
                    repr(mapState.getPathIDs()),
                    highestNodeID,
                ),
                fontsize=18,
                y=0.99,
            )
            plt.savefig("quadPath_%04u_%04u.png" % (highestNodeID, mapState.hypothesisID))

        plt.clf()
        plt.close()

        self.pathDrawCount += 1
