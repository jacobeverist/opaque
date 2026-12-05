import json
import logging
import random
from copy import copy, deepcopy
from math import sqrt

import pylab

from darkmapper.mapping import junctions as _junctions
from darkmapper.mapping import navigation as _navigation
from darkmapper.mapping import paths as _paths

# from MapProcess import selectLocalCommonOrigin, selectCommonOrigin
from darkmapper.perception.io import to_plain

from .functions import logFunction
from .legacy_pose import Pose
from .skeleton_paths import computeGlobalControlPoses

logger = logging.getLogger(__name__)

# from shoots import *

pylab.ioff()


# 1) probability that a path is the same as another path
# 2) new ID for each new path
# 3) test fitness of being its own path and being the same as other path
# 4) collapse path to old path if pass threshold

"""
Path Data Structure

parentID: int, the parent path ID
branchNodeID: int, the node from which the branching point is computed
localJunctionPose: [float*3], the pose of the branching point in local coordinates of branchNodeID
sameProb: dict of floats for each pathID indicating probability this path is the same as older path

"""

# Likeness Test
# 1) % overlap of two paths via ICP
# 2) successful overlap of member nodes translated to old path
# 2a) maintain separate set of intra-path constraints for each path
# 2b) measure X_theta error for each path hypothesis

# New Path Condition
# 1) any new departure automatically creates a new path
# 2) a new departure that does not overlap correctly creates a new path


# Overlap State
# 1) perform best overlap of each splice
# 2) perform ICP of each splice
# 3) maintain path-state machine to keep track of overlaps and directions and likely configurations
# 4) extract path-state from particle filter motion estimation and subsequent ICP fit on splice


# FIXME:  Branch direction does not seem to be used properly yet.  Only used in
# getOverlapDeparture()

"""

Things that are happening with the data set with branches
-----------

Second branch detection fails because is deemed "similar" in departure angle to path 1.
The difference is about 1.01 radians but is just under the difference threshold.
Paradoxically, this node is not added to the similar path and is instead added to path 0.
This is because the similar path 1 is not part of the orderedOverlap set.

When the next instance of branch detection occurs, it is determined to be successful because of both dist and ang diff.
However, this new branch eventually is constrained to the junction where it actually belongs and on top of the node
with the previous branch detection fail.  The mechanism of how this happens is?   NOTE:  This happened because of a bug in my code
that allowed cross-path constraints between member nodes (node path membership always returned True).  Remarkably, there were no map errors from this permissiveness.

In the event that the first node is successfully branch detected, subsequent branch nodes are added to existing path,
but not properly merged or constrained.

"""

# 1) splice is signified by the paired terminals (t0,t1)
# 2) splice can only change by one terminal.  (t0,t1) -> (t0,t2)
# assume at most 3 paths for possible splice states

# junctions indexed by their pathID
# terminals indexed by pathID+1,  root is 0 and 1
# t%u % (pathID+1) dictionary returns pathID and index
# j%u % (pathID) dictionary returns pathID and index

# 3) splice state for node0 and node1 are same or separate by one terminal delta
# 4) splice state for node2 and node3 are at most one delta away from node0 and node1
# 5) generate possible splice states for node2 given splice state of node0
# 6) apply displacement of node2 from node0's position for every given splice
# 7) compute its fit according to getMultiDeparture(), classifying by matchCount, cost, and
# contiguity (or ICP?) (see selectSplice function)
# 8) select its most likely splice state
# 9) repeat for node1 and node3
# 10) difference of splice state between node2 and node3 is at most 1, but usually zero


# FIXME: branch from set of ordered overlap pathIDs (0,2) selects 2 as the parent, but should
# really be 0
# How did it overlap with 2 in the first place?  It departed from 0, but selected 2 as parent
# since it's the terminating pathID
# 2 was marked positive by overlapCondition since it was parallel to 2 within the minMatchDist of
# 1.0


class MapState:
    def __init__(self, poseData, hypothesisID, args=None):
        # raw sensor data products
        self.poseData = deepcopy(poseData)

        # pose particles for different combinations of poses and branch points
        # self.numPoseParticles = 100
        # self.numPoseParticles = 40

        if args:
            self.numPoseParticles = args.num_particles
        else:
            self.numPoseParticles = 40

        # self.numPoseParticles = 1
        self.poseParticles = {}
        self.poseParticles["numParticles"] = self.numPoseParticles
        self.poseParticles["updateCount"] = 0
        self.poseParticles["snapshots2"] = {0: ()}

        self.parentParticle = None

        # max index of particle
        self.currMaxIndex = 0

        # pose information for each of the spatial map nodes
        self.isNodeBranching = {}
        self.nodeRawPoses = {}
        self.nodePoses = {}
        self.gndPoses = {}
        self.gndRawPoses = {}
        self.origPoses = {}

        # evaluation result of map consistency
        self.utility = 0.0

        # if a branching decision was made, and this is the no-branch state
        self.isNotBranched = False

        # criteria for rejecting this map state
        self.mapOverlapSum = 0.0
        self.isNoLocalize = False

        # unique ID for this MapState instantation
        self.hypothesisID = hypothesisID

        # the alpha hull and maximum length path of shoot skeleton
        self.paths = {0: []}
        self.hulls = {0: []}
        self.localPaths = {0: []}
        self.localHulls = {0: []}
        self.localLandmarks = {0: {}}
        self.branchDiverges = {0: True}
        self.branchDivergeCount = {0: 0}

        # intermediate data structure for computing the shoot skeleton
        self.localLeaf2LeafPathJunctions = {}

        # membership, parent-relationship, branch point, and control point for a shoot
        self.pathClasses = {}
        self.pathClasses[0] = {
            "parentID": None,
            "branchNodeID": None,
            "localJunctionPose": None,
            "tipPoint_L": None,
            "localDivergencePose": None,
            "sameProb": {},
            "nodeSet": [],
            "localNodePoses": {},
            "globalJunctionPose": None,
            "controlPose": [0.0, 0.0, 0.0],
        }

        # number of shoots in the current map state
        self.pathIDs = 1

        # travel destinations on the shoot map
        # self.pathTermsVisited = {-1: False, 0: False}
        self.pathTermsVisited = {}
        self.pathTermsData = {}
        self.pathTerms = {}

        # number of branch hypotheses and spacing between them for a branch point distribution
        self.DIV_LEN = 0.2
        self.NUM_BRANCHES = 5
        # self.DIV_LEN = 0.1
        # self.NUM_BRANCHES = 1

        # the entrance point of the environment
        self.rootPoint = [-3.2, 0.0]

        # data structures for computing splices on the shoot map
        self.allSplices = {}
        self.allSplices2 = {}
        self.isChanged = True

        self.shootIDs = 1

        # plotting colors
        self.colors = []

        self.colors.append([127, 127, 255])
        self.colors.append([127, 255, 127])
        self.colors.append([255, 127, 127])
        self.colors.append([255, 127, 255])
        self.colors.append([255, 255, 127])
        self.colors.append([127, 255, 255])

        for color in self.colors:
            color[0] = float(color[0]) / 256.0
            color[1] = float(color[1]) / 256.0
            color[2] = float(color[2]) / 256.0

        for _i in range(1000):
            self.colors.append((random.random(), random.random(), random.random()))

        # plot counts
        self.alphaPlotCount = 0
        self.medialCount = 0
        self.topCount = 0
        self.spliceCount = 0
        self.multiDepCount = 0
        self.overlapPlotCount = 0
        self.tempCount = 0
        self.pathPlotCount = 0
        self.pathPlotCount2 = 0
        self.overlapPlotCount2 = 0
        self.medialSoupCount = 0
        self.posePlotCount = 0

    def getNodePose(self, nodeID):
        return copy(self.nodePoses[nodeID])

    def getNodeRawPose(self, nodeID):
        return copy(self.nodeRawPoses[nodeID])

    def setNodePose(self, nodeID, newPose):

        logger.debug("%s %s %s %s %s", "setNodePose(", nodeID, ",", newPose, ")")

        oldGPACPose = self.getNodePose(nodeID)

        self.nodePoses[nodeID] = newPose

        gpacProfile = Pose(oldGPACPose)

        localOffset = gpacProfile.convertGlobalPoseToLocal(self.nodeRawPoses[nodeID])

        # go back and convert this from GPAC pose to estPose
        newProfile = Pose(newPose)
        newEstPose = newProfile.convertLocalOffsetToGlobal(localOffset)

        self.nodeRawPoses[nodeID] = newEstPose

        allPathIDs = self.getPathIDs()

        parentPathIDs = self.getParentHash()
        controlPoses = self.getControlPoses()
        globalControlPoses = computeGlobalControlPoses(controlPoses, parentPathIDs)

        particleDist2 = self.poseParticles["snapshots2"][0]

        for pathID in allPathIDs:
            if nodeID in self.pathClasses[pathID]["nodeSet"]:
                if pathID != 0:
                    # convert the controlPose to coordinates local to the parent frame
                    shootControlPose = globalControlPoses[pathID]
                    currFrame = Pose(shootControlPose)
                    localNodePose = currFrame.convertGlobalPoseToLocal(newPose)

                    self.pathClasses[pathID]["localNodePoses"][nodeID] = localNodePose

                    for part in particleDist2:
                        part.junctionData[pathID]["localNodePoses"][nodeID] = localNodePose

                else:
                    self.pathClasses[pathID]["localNodePoses"][nodeID] = newPose

                    for part in particleDist2:
                        part.junctionData[pathID]["localNodePoses"][nodeID] = newPose

    @logFunction
    def updatePoseData(self, poseData):
        self.poseData = deepcopy(poseData)
        logger.debug("%s %s %s", "updated poseData:", poseData.numNodes, self.poseData.numNodes)

    @logFunction
    def copy(self, hypothesisID):

        logger.debug("%s %s", "creating hypothesis", hypothesisID)

        # newObj = deepcopy(self)
        # newObj.hypothesisID = hypothesisID

        # return newObj

        newObj = MapState(self.poseData, hypothesisID)

        newObj.numPoseParticles = deepcopy(self.numPoseParticles)

        newObj.poseParticles = deepcopy(self.poseParticles)

        newObj.poseParticles["updateCount"]
        particleDist2 = deepcopy(newObj.poseParticles["snapshots2"][0])
        for part in particleDist2:
            part.mapStateID = hypothesisID

        newObj.parentParticle = self.hypothesisID

        newObj.pathClasses = deepcopy(self.pathClasses)
        newObj.pathTermsVisited = deepcopy(self.pathTermsVisited)
        newObj.pathTermsData = deepcopy(self.pathTermsData)
        newObj.pathTerms = deepcopy(self.pathTerms)
        newObj.pathIDs = deepcopy(self.pathIDs)
        newObj.paths = deepcopy(self.paths)
        newObj.hulls = deepcopy(self.hulls)
        newObj.nodeRawPoses = deepcopy(self.nodeRawPoses)
        newObj.nodePoses = deepcopy(self.nodePoses)
        newObj.gndPoses = deepcopy(self.gndPoses)
        newObj.gndRawPoses = deepcopy(self.gndRawPoses)
        newObj.origPoses = deepcopy(self.origPoses)
        newObj.utility = deepcopy(self.utility)
        newObj.isNodeBranching = deepcopy(self.isNodeBranching)

        newObj.alphaPlotCount = self.alphaPlotCount
        newObj.medialCount = self.medialCount
        newObj.topCount = self.topCount
        newObj.spliceCount = self.spliceCount
        newObj.multiDepCount = self.multiDepCount
        newObj.overlapPlotCount = self.overlapPlotCount

        newObj.pathPlotCount = self.pathPlotCount
        newObj.pathPlotCount2 = self.pathPlotCount2
        newObj.overlapPlotCount2 = self.overlapPlotCount2
        newObj.medialSoupCount = self.medialSoupCount

        newObj.rootPoint = deepcopy(self.rootPoint)

        newObj.allSplices = deepcopy(self.allSplices)
        newObj.allSplices2 = deepcopy(self.allSplices2)

        # newObj.orderedPathIDs1 = deepcopy(self.orderedPathIDs1)
        # newObj.orderedPathIDs2 = deepcopy(self.orderedPathIDs2)

        # departure events for node 1
        # newObj.departures1 = deepcopy(self.departures1)
        # newObj.interiors1 = deepcopy(self.interiors1)
        # newObj.depPoints1 = deepcopy(self.depPoints1)
        # newObj.distances1 = deepcopy(self.distances1)
        # newObj.depAngles1 = deepcopy(self.depAngles1)
        # newObj.contig1 = deepcopy(self.contig1)

        # departure events for node 2
        # newObj.departures2 = deepcopy(self.departures2)
        # newObj.interiors2 = deepcopy(self.interiors2)
        # newObj.depPoints2 = deepcopy(self.depPoints2)
        # newObj.distances2 = deepcopy(self.distances2)
        # newObj.depAngles2 = deepcopy(self.depAngles2)
        # newObj.contig2 = deepcopy(self.contig2)

        # branching primitive data
        newObj.departureResultSet1 = deepcopy(self.departureResultSet1)
        newObj.departureResultSet2 = deepcopy(self.departureResultSet2)
        newObj.overlapSplice1 = deepcopy(self.overlapSplice1)
        newObj.overlapSplice2 = deepcopy(self.overlapSplice2)
        newObj.memberShootIDs1 = deepcopy(self.memberShootIDs1)
        newObj.memberShootIDs2 = deepcopy(self.memberShootIDs2)

        newObj.localPaths = deepcopy(self.localPaths)
        newObj.localHulls = deepcopy(self.localHulls)
        newObj.localLandmarks = deepcopy(self.localLandmarks)
        newObj.localLeaf2LeafPathJunctions = deepcopy(self.localLeaf2LeafPathJunctions)

        newObj.localLongPaths = deepcopy(self.localLongPaths)
        newObj.globalLongPaths = deepcopy(self.globalLongPaths)
        newObj.localSegments = deepcopy(self.localSegments)
        newObj.globalSegments = deepcopy(self.globalSegments)
        newObj.localTerms = deepcopy(self.localTerms)
        newObj.globalTerms = deepcopy(self.globalTerms)
        newObj.subsumedTerms = deepcopy(self.subsumedTerms)

        newObj.branchDiverges = deepcopy(self.branchDiverges)

        return newObj

    def computeEval(self):
        return _navigation.computeEval(self)

    # state save and restore methods

    @logFunction
    def saveState(self, saveCount):
        state = {
            "pathClasses": self.pathClasses,
            "pathTermsVisited": self.pathTermsVisited,
            "pathIDs": self.pathIDs,
            "paths": self.paths,
            "hulls": self.hulls,
            "nodeRawPoses": self.nodeRawPoses,
            "nodePoses": self.nodePoses,
            "gndPoses": self.gndPoses,
            "gndRawPoses": self.gndRawPoses,
            "hypothesisID": self.hypothesisID,
        }
        with open("mapStateSave_%04u_%04u.json" % (self.hypothesisID, saveCount), "w") as f:
            json.dump(state, f, default=to_plain)

    # member access methods

    @logFunction
    def setLocalTipPoint(self, pathID, tipPoint_L):

        if pathID != 0:
            self.pathClasses[pathID]["tipPoint_L"] = tipPoint_L

            globalControlPoses = computeGlobalControlPoses(
                self.getControlPoses(), self.getParentHash()
            )

            # """ convert the controlPose to coordinates local to the parent frame """
            shootControlPose = globalControlPoses[pathID]
            currFrame = Pose(shootControlPose)
            tipPoint_G = currFrame.convertLocalToGlobal(tipPoint_L)

            logger.debug("%s %s %s", "tipPoint_G =", self.hypothesisID, tipPoint_G)

            # self.pathClasses[pathID]["globalJunctionPose"] = globalJuncPose

    @logFunction
    def setLocalJunctionPose(self, pathID, localJuncPose):

        if pathID != 0:
            self.pathClasses[pathID]["localJunctionPose"] = localJuncPose

            globalControlPoses = computeGlobalControlPoses(
                self.getControlPoses(), self.getParentHash()
            )

            # convert the controlPose to coordinates local to the parent frame
            shootControlPose = globalControlPoses[pathID]
            currFrame = Pose(shootControlPose)
            globalJuncPose = currFrame.convertLocalOffsetToGlobal(localJuncPose)

            self.pathClasses[pathID]["globalJunctionPose"] = globalJuncPose

    @logFunction
    def getGlobalJunctionPose(self, pathID):

        try:
            globJuncPose = self.pathClasses[pathID]["globalJunctionPose"]
        except Exception:
            branchNodeID = self.pathClasses[pathID]["branchNodeID"]

            if branchNodeID is None:
                return None

            localDivergencePose = self.pathClasses[pathID]["localDivergencePose"]

            poseOrigin = Pose(self.nodeRawPoses[branchNodeID])
            globJuncPose = poseOrigin.convertLocalOffsetToGlobal(localDivergencePose)

        return globJuncPose

    @logFunction
    def getNodes(self, pathID):
        return self.pathClasses[pathID]["nodeSet"]

    @logFunction
    def getPathIDs(self):
        allPathIDs = list(self.pathClasses.keys())
        allPathIDs.sort()
        return deepcopy(allPathIDs)

    @logFunction
    def getParentHash(self):

        parentPathIDs = {}
        pathIDs = self.getPathIDs()

        for pathID in pathIDs:
            cPath = self.getPath(pathID)
            parentPathID = cPath["parentID"]
            parentPathIDs[pathID] = parentPathID

        return parentPathIDs

    def getChildHash(self):
        # determine which paths are descendants
        pathIDs = self.getPathIDs()
        childPathIDs = {}
        for k in pathIDs:
            childPathIDs[k] = []

        parentPathIDs = self.getParentHash()

        for childID in pathIDs:
            parentID = parentPathIDs[childID]

            if parentID is not None:
                childPathIDs[parentID].append(childID)

        return childPathIDs

    @logFunction
    def getControlPoses(self):
        controlPoses = {}
        allPathIDs = self.getPathIDs()
        for pathID in allPathIDs:
            controlPoses[pathID] = self.pathClasses[pathID]["controlPose"]

        return controlPoses

    @logFunction
    def getGlobalControlPoses(self):
        parentPathIDs = self.getParentHash()
        controlPoses = self.getControlPoses()
        globalControlPoses = computeGlobalControlPoses(controlPoses, parentPathIDs)
        return globalControlPoses

    @logFunction
    def getPath(self, pathID):
        return self.pathClasses[pathID]

    def getAllSplices2(self, plotIter=False):
        if not self.isChanged:
            logger.debug("returning without computing, not isChanged")
            return self.allSplices2
        else:
            logger.debug("recomputing allSplices")
            _paths.generatePaths(self)
            return self.allSplices2

    def resetBranches(self):
        return _junctions.resetBranches(self)

    def batchPrecomputeBranches(self, jointComboControlSets):
        return _junctions.batchPrecomputeBranches(self, jointComboControlSets=jointComboControlSets)

    # update landmark data structures

    # generate the paths from the node and pose information

    def generatePaths(self):
        return _paths.generatePaths(self)

    def addNode(self, nodeID, pathID):
        return _paths.addNode(self, nodeID=nodeID, pathID=pathID)

    def mergePath(self, pathID):
        return _paths.mergePath(self, pathID=pathID)

        # self.pathTermsData

        # for termUUID, termData in self.pathTermsData.iteritems():
        # 	termShootID = termData["frameID"]

        # controlPoses = self.getControlPoses()
        # globalControlPoses_G = computeGlobalControlPoses(controlPoses, parentPathIDs)

    @logFunction
    def pathTermVisited(self, termID):

        try:
            self.pathTermsVisited[termID]
        except Exception:
            pass
        else:
            self.pathTermsVisited[termID] = True

            self.pathTermsData[termID]["isVisited"] = True

        logger.debug("%s %s %s", "pathTermVisited(", termID, self.pathTermsVisited)

    @logFunction
    def getPathTermsVisited(self):
        return self.pathTermsVisited

    @logFunction
    def resetTerms(self):

        for k, _v in self.pathTermsVisited.items():
            self.pathTermsVisited[k] = False
            self.pathTermsData[k]["isVisited"] = False

    @logFunction
    def getPathTerms(self):
        return self.pathTerms

    def checkUniqueBranch2(self, parentPathID, nodeID1, depAngle, depPoint):
        return _junctions.checkUniqueBranch2(
            self, parentPathID=parentPathID, nodeID1=nodeID1, depAngle=depAngle, depPoint=depPoint
        )

    def determineBranchPair2(
        self,
        nodeID1,
        nodeID2,
        frontExist1,
        frontExist2,
        frontInterior1,
        frontInterior2,
        depAngle1,
        depAngle2,
        depPoint1,
        depPoint2,
        dirFlag,
        isUnique1,
        isUnique2,
        shootIDs,
    ):
        return _junctions.determineBranchPair2(
            self,
            nodeID1=nodeID1,
            nodeID2=nodeID2,
            frontExist1=frontExist1,
            frontExist2=frontExist2,
            frontInterior1=frontInterior1,
            frontInterior2=frontInterior2,
            depAngle1=depAngle1,
            depAngle2=depAngle2,
            depPoint1=depPoint1,
            depPoint2=depPoint2,
            dirFlag=dirFlag,
            isUnique1=isUnique1,
            isUnique2=isUnique2,
            shootIDs=shootIDs,
        )

    @logFunction
    def getNearestPathPoint(self, originPoint):
        # find closest point out of all the global segments

        pathIDs = self.getPathIDs()
        minP = None
        minDist = 1e100
        for pathID in pathIDs:
            segs1 = self.globalSegments[pathID]

            for seg in segs1:
                for p in seg:
                    dist = sqrt((originPoint[0] - p[0]) ** 2 + (originPoint[1] - p[1]) ** 2)

                    if dist < minDist:
                        minDist = dist
                        minP = p

        return minP

    def computeNavigationPath(self, startPose, endPose):
        return _navigation.computeNavigationPath(self, startPose=startPose, endPose=endPose)
        # pathSpline = SplineFit(path)
        # newPath = pathSpline.getUniformSamples()
        # return newPath
