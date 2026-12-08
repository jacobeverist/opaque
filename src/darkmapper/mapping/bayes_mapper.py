import json
import logging
import random
import time
from copy import deepcopy
from math import pi

from numpy import matrix

from darkmapper import fallbacks
from darkmapper import output as run_output
from darkmapper.errors import DegenerateInputError, NoSolutionError
from darkmapper.estimation.pose_particles import (
    batchDisplaceParticles,
    localizePoseParticles,
)
from darkmapper.perception.io import to_plain
from darkmapper.viz import debug_plots

from .map_process import addToPaths2
from .map_state import MapState
from .pose_data import SAVED_NAMES, PoseData, freeze, nodeData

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

        self.trimCount = 0
        self.multiDepCount = 0
        self.profCount = 0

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
        p = self.poseData
        p.nodes[nodeID] = nodeData(newNode, frozen=True)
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

            if run_output.plots:
                debug_plots.pose_particles(mapState)
            time2 = time.time()
            logger.debug("%s %s", "TIME displace =", time2 - time1)

        logger.debug("%s %s %s", "nodeID1, nodeID2 =", nodeID1, nodeID2)

        # CHECK FOR A BRANCHING EVENT

        mapState.isNodeBranching[nodeID1] = False
        mapState.isNodeBranching[nodeID2] = False

        time1 = time.time()
        self.shootIDs = addToPaths2(self.shootIDs, mapState, nodeID1, nodeID2)
        if run_output.plots:
            debug_plots.pose_particles(mapState)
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
                    if run_output.plots:
                        debug_plots.pose_particles(mapState)
                    break
            isSubsumed = False
            for val in list(mapState.branchDivergeCount.values()):
                if val >= 2:
                    isSubsumed = True

        if fallbacks.strict():
            mapState.checkInvariants(nodeIDs)

        if run_output.plots:
            debug_plots.path_and_hull(self, mapState)

    def saveState(self):
        """Write ``stateSave_<node>.json`` and ``mapStateSave_<id>_<node>.json`` into the cwd."""
        p = self.poseData
        state = {
            "walls": self.walls,
            "numNodes": p.numNodes,
            "particleIDs": 1,
            **{
                saved: {k: getattr(n, attr) for k, n in p.nodes.items()}
                for attr, saved in SAVED_NAMES.items()
            },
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
