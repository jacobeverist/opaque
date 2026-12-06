"""Legacy pose node interface over darkmapper.perception.

A node is the robot's posture at one stop, with the maps swept while it stayed there. The
mapper reads its hulls, medial axis, features and GPAC frame; all of them are computed by
darkmapper.perception. This class keeps the method names MapUser and BayesMapper call.
"""

import logging
from copy import copy, deepcopy

from darkmapper.errors import DegenerateInputError
from darkmapper.geometry.pose import Pose, legacy_normalize
from darkmapper.perception import io as node_io
from darkmapper.perception.hull import gpac_hull, map_hull, static_hull
from darkmapper.perception.local_maps import Grid, LocalMaps
from darkmapper.perception.posture import gpac_pose, stabilized_root_pose, to_gpac
from darkmapper.perception.skeleton import compute_skeleton, is_featureless, posture_skeleton

logger = logging.getLogger(__name__)


def computeHullAxis(nodeID, node2, tailCutOff=False):
    # Hull and medial axis of a node in its GPAC frame.
    node2.getBestMedialAxis()
    if tailCutOff:
        medial2 = node2.medialTailCuts[0]
    else:
        medial2 = node2.medialLongPaths[0]
    hull2 = node2.getBareHull()
    hull2.append(hull2[0])
    return hull2, medial2


def getLongestPath(node, currSum, currPath, tree, isVisited, nodePath, nodeSum):
    if isVisited[node]:
        return
    isVisited[node] = 1
    nodePath[node] = copy(currPath) + [node]
    if nodeSum[node] < currSum:
        nodeSum[node] = currSum
    for childNode in tree[node]:
        getLongestPath(childNode, currSum + 1, nodePath[node], tree, isVisited, nodePath, nodeSum)
    isVisited[node] = 0


class LocalNode:
    def __init__(
        self,
        body,
        nodeID,
        pixelSize,
        stabilizePose=False,
        faceDir=True,
        travelDir=True,
        useBloom=True,
        useBend=True,
        obs=None,
        truth=None,
    ):
        """With ``obs`` (a ``darkmapper.robot.Observation``) the node takes its poses, posture
        and swept footprints and contacts from it; without, it reads ``body`` and is updated
        while the robot moves (the snake). ``truth`` (a ``darkmapper.robot.GroundTruth``, or None)
        gives the ground-truth poses of a node without ``obs``, for evaluation only."""
        self.truth = truth
        if obs is not None:
            faceDir, travelDir = obs.face, obs.travel_dir
        self.pixelSize = pixelSize
        self.stabilizePose = stabilizePose
        self.body = body
        self.mapSize = body.map_size
        self.faceDir = faceDir
        self.travelDir = travelDir
        self.partnerNodeID = 0
        self.useBloom = useBloom
        self.useBend = useBend
        self.nodeID = nodeID
        self.rootNode = body.root_node
        self.frontProbeError = []
        self.backProbeError = []
        self.dirty = False
        self.saveCount = 0

        if obs is not None:
            self.setEstPose(obs.est_pose)
            self.setGndPose(obs.gnd_pose)
            self.odomPose = obs.odom_pose
        else:
            self.setEstPose(body.est_root_pose())
            self.setGndPose(truth.root_pose() if truth is not None else [0.0, 0.0, 0.0])
            self.odomPose = None  # the snake has no odometry
        # raw odometry root pose (None without odometry), and the displacement MapUser computes
        self.odomDelta = None

        self.grid = Grid(pixelSize, self.mapSize)
        self.maps = LocalMaps(self.grid, body.seg_length, body.seg_width, faceDir)

        self.localPosture = obs.posture if obs is not None else body.posture([0.0, 0.0, 0.0])
        self.correctedPosture = deepcopy(self.localPosture)
        self.localGPACPose = gpac_pose(self.localPosture)
        self.rootPose = [0.0, 0.0, 0.0]
        self.gndRootPose = [0.0, 0.0, 0.0]

        self.isBowtie = False
        self.isFeatureless = None
        self.a_vert = []
        self.c_vert = []
        self.medialPathA = []
        self.medialPathC = []
        self.numLeafs = 0
        self._reset()
        if obs is not None:
            self.add_sweep(obs)

    def add_sweep(self, obs):
        """Queue the footprints and contacts of a sweep made in this node's frame. They are
        queued until synch, so adding them after the sweep gives the same maps as adding them
        while it ran."""
        for occ, sweep in obs.footprints:
            self.maps.add_footprint(occ, sweep)
        for tip in obs.contacts:
            self.maps.add_contact(*tip)
        self.dirty = self.dirty or bool(obs.footprints)
        self._reset()

    def _reset(self):
        # Mark hulls and skeletons stale; isBowtie and isFeatureless persist, as before.
        self.hullAComputed = False
        self.hullCComputed = False
        self.medialAComputed = False
        self.medialCComputed = False
        self._skeletons = {}
        self.longPaths = []
        self.medialLongPaths = []
        self.medialTailCuts = []
        self.longMedialWidths = []
        self.spatialFeatures = []
        self.bowtieValues = []

    # poses and frames

    def setEstPose(self, newPose):
        self.estPose = copy(newPose)
        self._estFrame = Pose(self.estPose)

    def getEstPose(self):
        return copy(self.estPose)

    def setGndPose(self, newPose):
        self.gndPose = copy(newPose)
        self._gndFrame = Pose(self.gndPose)

    def getGndPose(self):
        return copy(self.gndPose)

    def normalizeAngle(self, angle):
        return legacy_normalize(angle)

    def convertLocalOffsetToGlobal(self, offset):
        return self._estFrame.local_offset_to_global(offset)

    def convertGlobalPoseToLocal(self, pose):
        return self._estFrame.global_pose_to_local(pose)

    def convertLocalToGlobal(self, pnt):
        return self._estFrame.local_to_global([pnt[0], pnt[1]]).tolist()

    def convertGlobalToLocal(self, pnt):
        return self._estFrame.global_to_local([pnt[0], pnt[1]]).tolist()

    def getLocalGPACPose(self):
        return list(self.localGPACPose)

    def getGlobalGPACPose(self):
        return self._estFrame.local_offset_to_global(self.localGPACPose)

    def getGndGlobalGPACPose(self):
        return self._gndFrame.local_offset_to_global(self.localGPACPose)

    def setGPACPose(self, newPose):
        offset = Pose(self.getGlobalGPACPose()).global_pose_to_local(self.estPose)
        self.setEstPose(Pose(newPose).local_offset_to_global(offset))

    def getGPACPosture(self):
        return to_gpac(self.localPosture, self.localGPACPose)

    def getStableGPACPosture(self):
        return to_gpac(self.correctedPosture, self.localGPACPose)

    def stabilizeRootPose(self):
        current = self.body.posture([0.0, 0.0, 0.0])
        self.rootPose = stabilized_root_pose(self.localPosture, current)
        self.correctedPosture = self.body.posture(self.rootPose)
        # ground truth, kept for evaluation only
        if self.truth is not None:
            self.gndRootPose = Pose(self.gndPose).global_pose_to_local(self.truth.root_pose())

    def updateCorrectPosture(self):
        self.correctedPosture = self.body.posture(self.rootPose)

    # accessors

    def setPartnerNodeID(self, nodeID):
        self.partnerNodeID = nodeID

    def getNodeID(self):
        return self.nodeID

    def obstCallBack(self, direction):
        self.maps.add_contact(*self.body.tip(direction))

    def update(self):
        if self.stabilizePose:
            self.stabilizeRootPose()
        self.maps.add_footprint(
            self.body.footprint(self.rootPose), self.body.footprint(self.rootPose, self.faceDir)
        )
        self.dirty = True
        self._reset()

    def isDirty(self):
        return self.dirty

    def synch(self):
        self.maps.synch()
        self.dirty = False

    def saveMap(self):
        # Write the node state and maps (``node%04u.json``, ``node%04u_<map>.png``).
        if self.isDirty():
            self.synch()
        self.maps.plot_obstacles()
        state = {
            "nodeID": self.nodeID,
            "rootNode": self.rootNode,
            "localPosture": self.localPosture,
            "correctedPosture": self.correctedPosture,
            "faceDir": self.faceDir,
            "travelDir": self.travelDir,
            "frontProbeError": self.frontProbeError,
            "backProbeError": self.backProbeError,
            "rootPose": self.rootPose,
            "gndRootPose": self.gndRootPose,
            "partnerNodeID": self.partnerNodeID,
            "estPose": self.estPose,
            "gndPose": self.gndPose,
        }
        maps = {"occ": self.maps.occ, "sweep": self.maps.sweep, "obstacle": self.maps.obstacle}
        node_io.save_node(".", self.nodeID, state, maps)
        self.saveCount += 1

    # hulls and medial axis

    def computeAlphaBoundary(self):
        if self.isDirty():
            self.synch()
        if not self.hullAComputed:
            try:
                self.a_vert = map_hull(self.maps.occ, self.grid)
            except DegenerateInputError as err:
                logger.warning(
                    "node %d: occupancy hull failed (%s), using posture hull", self.nodeID, err
                )
                self.computeStaticAlphaBoundary()
                self.a_vert = self.c_vert
            self.hullAComputed = True

    def computeStaticAlphaBoundary(self):
        if not self.hullCComputed:
            self.c_vert = static_hull(
                self.correctedPosture, self.body.seg_length, self.body.seg_width
            )
            self.hullCComputed = True

    def getAlphaBoundary(self, static=False):
        return self.c_vert if static else self.a_vert

    def getBareHull(self):
        # Hull in the GPAC frame, every fourth vertex, not closed (``computeBareHull``).
        if self.isBowtie:
            self.computeStaticAlphaBoundary()
        else:
            self.computeAlphaBoundary()
        return gpac_hull(self.getAlphaBoundary(static=self.isBowtie), self.localGPACPose)[:-1]

    def _skeleton(self, static):
        if static:
            self.computeStaticAlphaBoundary()
        else:
            self.computeAlphaBoundary()
        sk = self._skeletons.get(static)
        if sk is None:
            hull = gpac_hull(self.getAlphaBoundary(static=static), self.localGPACPose)
            try:
                sk = compute_skeleton(
                    hull, self.getStableGPACPosture(), self.nodeID, self.useBloom, self.useBend
                )
            except DegenerateInputError as err:
                logger.warning("node %d: skeleton failed (%s), using the posture", self.nodeID, err)
                sk = posture_skeleton(self.getStableGPACPosture())
            self._skeletons[static] = sk
        self.longPaths = sk.long_paths
        self.medialLongPaths = sk.medial_long_paths
        self.medialTailCuts = sk.medial_tail_cuts
        self.longMedialWidths = sk.medial_widths
        self.spatialFeatures = sk.spatial_features
        self.bowtieValues = sk.bowtie_values
        return sk

    def getBestMedialAxis(self):
        """Medial axis of the occupancy hull, or of the static hull when the occupancy axis has
        a bowtie width profile. Once a node is a bowtie it stays one."""
        if not self.isBowtie and self.medialAComputed:
            return deepcopy(self.medialPathA)
        if self.isBowtie and self.medialCComputed:
            return deepcopy(self.medialPathC)

        sk = self._skeleton(static=False)
        self.numLeafs = sk.num_leafs
        self.medialAComputed = True
        self.medialPathA = sk.medial_long_paths[0]
        if sk.is_bowtie:
            self.isBowtie = True
        else:
            return deepcopy(self.medialPathA)

        sk = self._skeleton(static=True)
        self.numLeafs = len(sk.leaves)
        self.medialCComputed = True
        self.medialPathC = deepcopy(sk.medial_long_paths[0])
        return deepcopy(self.medialPathC)

    def getNumLeafs(self):
        if len(self.longPaths) == 0:
            self.getBestMedialAxis()
        return self.numLeafs

    def getIsFeatureless(self):
        if self.isFeatureless is None:
            hull, medial = computeHullAxis(self.nodeID, self, tailCutOff=False)
            self.isFeatureless = is_featureless(medial)
        return self.isFeatureless
