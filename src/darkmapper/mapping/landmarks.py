#!/usr/bin/python
from math import sqrt

from .constants import BEND_THRESH, LANDMARK_THRESH
from .legacy_pose import Pose
from .skeleton_paths import computeGlobalControlPoses


def nodeToGlobalLandmarks(
    controlPoses, pathIDs, parentHash, nodeLandmarks, pathClasses, exemptNodes=None
):

    # print "nodeLandmarks:", nodeLandmarks

    if exemptNodes is None:
        exemptNodes = []
    controlPoses_G = computeGlobalControlPoses(controlPoses, parentHash)

    # collect landmarks that we can localize against
    landmarks_G = []
    for pathID in pathIDs:
        nodeSet = pathClasses[pathID]["nodeSet"]
        Pose(controlPoses[pathID])

        for nodeID in nodeSet:
            if nodeLandmarks[pathID][nodeID] is not None:
                landmarkPoint_N, threshN, landName = nodeLandmarks[pathID][nodeID]

                currFrame_G = Pose(controlPoses_G[pathID])
                nodePose_L = pathClasses[pathID]["localNodePoses"][nodeID]
                poseFrame_L = Pose(nodePose_L)

                # print "landmark_N:", nodeID, landmarkPoint_N, nodePose_L

                if nodeID not in exemptNodes:
                    # nodeID != nodeID0 and nodeID != nodeID1:
                    landmarkPoint_L = poseFrame_L.convertLocalToGlobal(landmarkPoint_N)
                    # print "landmark_L:", nodeID, landmarkPoint_L, controlPoses_G[pathID]
                    landmarkPoint_G = (
                        currFrame_G.convertLocalToGlobal(landmarkPoint_L),
                        threshN,
                        landName,
                    )
                    # print "landmark_G:", nodeID, landmarkPoint_G[0]
                    landmarks_G.append(landmarkPoint_G)

    return landmarks_G


def getNodeLandmark(nodeID, poseData):

    ARCH_THRESH = 0.3
    BLOOM_THRESH = 0.3

    targetNodeLandmark_N = None
    spatialFeature = poseData.spatialFeatures[nodeID][0]

    if spatialFeature["bloomPoint"] is not None:
        landmarkPoint_N = spatialFeature["bloomPoint"]
        targetNodeLandmark_N = (landmarkPoint_N, BLOOM_THRESH, "bloomPoint")

    elif spatialFeature["archPoint"] is not None:
        landmarkPoint_N = spatialFeature["archPoint"]
        targetNodeLandmark_N = (landmarkPoint_N, ARCH_THRESH, "archPoint")

    elif spatialFeature["inflectionPoint"] is not None:
        landmarkPoint_N = spatialFeature["inflectionPoint"]
        targetNodeLandmark_N = (landmarkPoint_N, BEND_THRESH, "bendPoint")

    return targetNodeLandmark_N


def computeConsistency(landmarks_G):

    poseSum = 0.0

    for i in range(len(landmarks_G)):
        p1 = landmarks_G[i][0]
        thresh1 = landmarks_G[i][1]

        for j in range(i + 1, len(landmarks_G)):
            p2 = landmarks_G[j][0]
            thresh2 = landmarks_G[j][1]

            if thresh2 > thresh1:
                pass

            dist0 = sqrt((p1[0] - p2[0]) ** 2 + (p1[1] - p2[1]) ** 2)

            if dist0 < LANDMARK_THRESH:
                # square of the distance
                # poseSum += sqrt(dist0*dist0/(maxThresh*maxThresh))

                poseSum += sqrt(dist0 * dist0 / (thresh1 * thresh1 + thresh2 * thresh2))

                # if dist0 > maxThresh:
                # 	poseSum += 10.0*dist0*dist0
                # else:
                # 	poseSum += dist0*dist0

    return poseSum
