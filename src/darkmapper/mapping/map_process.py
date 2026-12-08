import logging
from math import fabs
from operator import itemgetter

from darkmapper import output as run_output
from darkmapper.errors import InvariantError
from darkmapper.estimation.pose_particles import initializePoseParticles

from .functions import diffAngle
from .legacy_pose import Pose
from .splices import getMultiDeparturePoint, orientPathLean
from .spline_fit import SplineFit

logger = logging.getLogger(__name__)


def addToPaths2(shootIDs, mapState, nodeID1, nodeID2):
    """Add the stop's nodes to the paths; returns the next shoot ID."""

    # IF THIS IS THE FIRST NODES IN THE FIRST PATH, JUST ADD THEM AS DEFAULT, DO NOTHING
    if len(mapState.paths[0]) == 0:
        logger.debug("this is first nodes, just add them already!")
        mapState.addNode(nodeID1, 0)
        mapState.addNode(nodeID2, 0)

        mapState.generatePaths()

        initializePoseParticles(mapState)

        return shootIDs

    mapState.generatePaths()

    # check branching of local spline from member path
    computeLocalDivergence2(mapState, nodeID1, nodeID2)

    mapState.isNotBranched = True
    mapState.isSplit = False

    # check for branching conditions from path
    shootIDs = checkBranch2(mapState, nodeID1, nodeID2, shootIDs, True)

    shootIDs = checkBranch2(mapState, nodeID1, nodeID2, shootIDs, False)

    addNodesToShoot(mapState, nodeID1, nodeID2)

    # if map is not branching, don't regenerate the maps with the new poses yet:
    # keep them exactly how they were with two less poses
    if not mapState.isNotBranched:
        mapState.generatePaths()

    return shootIDs


def addNodesToShoot(mapState, nodeID1, nodeID2):

    medialAxis1 = mapState.poseData.nodes[nodeID1].medialAxis
    medialSpline1 = SplineFit(medialAxis1)
    medial1_vec = medialSpline1.getUniformSamples()
    estPose1 = mapState.getNodePose(nodeID1)
    poseFrame1 = Pose(estPose1)
    globalMedial1 = []
    for p in medial1_vec:
        globalMedial1.append(poseFrame1.convertLocalOffsetToGlobal(p))

    medialAxis2 = mapState.poseData.nodes[nodeID2].medialAxis
    medialSpline2 = SplineFit(medialAxis2)
    medial2_vec = medialSpline2.getUniformSamples()
    estPose2 = mapState.getNodePose(nodeID2)
    poseFrame2 = Pose(estPose2)
    globalMedial2 = []

    for p in medial2_vec:
        globalMedial2.append(poseFrame2.convertLocalOffsetToGlobal(p))

    # GET THE ORDERED LIST OF OVERLAPPING PATHS FOR EACH NODE

    memberShootIDs1 = mapState.memberShootIDs1
    logger.debug("%s %s", "memberShootIDs1:", memberShootIDs1)

    isNewID = False
    for shootID in memberShootIDs1:
        if shootID not in list(mapState.globalLongPaths.keys()):
            isNewID = True
            mapState.addNode(nodeID1, shootID)

    if not isNewID:
        resultSet1 = []

        for shootID in memberShootIDs1:
            shootLongSplices = mapState.globalLongPaths[shootID]

            for longSplice in shootLongSplices:
                orientedSplice = orientPathLean(longSplice, globalMedial1)

                resultArgs1 = getMultiDeparturePoint(
                    orientedSplice,
                    medial1_vec,
                    estPose1,
                    estPose1,
                    [shootID],
                    nodeID1,
                    pathPlotCount=0,
                    hypID=mapState.hypothesisID,
                    plotIter=False,
                )

                resultSet1.append(resultArgs1 + (shootID,))

        # overlapSum secondary, contigFrac primary
        resultSet1 = sorted(resultSet1, key=itemgetter(13), reverse=False)
        resultSet1 = sorted(resultSet1, key=itemgetter(12), reverse=True)

        isAdded1 = False
        for result in resultSet1:
            shootID = result[15]
            isInterior1 = result[2]
            isInterior2 = result[8]

            if not isInterior1 and not isInterior2:
                # add nodeID1 to this shoot
                mapState.addNode(nodeID1, shootID)
                isAdded1 = True
                break

        if not isAdded1:
            shootID = resultSet1[0][15]
            mapState.addNode(nodeID1, shootID)

    memberShootIDs2 = mapState.memberShootIDs2
    logger.debug("%s %s", "memberShootIDs2:", memberShootIDs2)

    isNewID = False
    for shootID in memberShootIDs2:
        if shootID not in list(mapState.globalLongPaths.keys()):
            isNewID = True
            mapState.addNode(nodeID2, shootID)

    if not isNewID:
        resultSet2 = []

        for shootID in memberShootIDs2:
            shootLongSplices = mapState.globalLongPaths[shootID]

            for longSplice in shootLongSplices:
                orientedSplice = orientPathLean(longSplice, globalMedial2)

                resultArgs2 = getMultiDeparturePoint(
                    orientedSplice,
                    medial2_vec,
                    estPose2,
                    estPose2,
                    [shootID],
                    nodeID2,
                    pathPlotCount=0,
                    hypID=mapState.hypothesisID,
                    plotIter=False,
                )

                resultSet2.append(resultArgs2 + (shootID,))

        # overlapSum secondary, contigFrac primary
        resultSet2 = sorted(resultSet2, key=itemgetter(13), reverse=False)
        resultSet2 = sorted(resultSet2, key=itemgetter(12), reverse=True)

        isAdded2 = False
        for result in resultSet2:
            shootID = result[15]
            isInterior1 = result[2]
            isInterior2 = result[8]

            if not isInterior1 and not isInterior2:
                # add nodeID2 to this shoot
                mapState.addNode(nodeID2, shootID)
                isAdded2 = True
                break

        if not isAdded2:
            shootID = resultSet2[0][15]
            mapState.addNode(nodeID2, shootID)

    # if isAdded1 or isAdded2:
    # 	print isAdded1, isAdded2, "node not found non-diverging shoot splice"
    # 	#raise


def computeLocalDivergence2(mapState, nodeID1, nodeID2):

    medialAxis1 = mapState.poseData.nodes[nodeID1].medialAxis
    medialSpline1 = SplineFit(medialAxis1)
    medial1_vec = medialSpline1.getUniformSamples()
    estPose1 = mapState.getNodePose(nodeID1)
    poseFrame1 = Pose(estPose1)
    globalMedial1 = []
    for p in medial1_vec:
        globalMedial1.append(poseFrame1.convertLocalOffsetToGlobal(p))

    medialAxis2 = mapState.poseData.nodes[nodeID2].medialAxis
    medialSpline2 = SplineFit(medialAxis2)
    medial2_vec = medialSpline2.getUniformSamples()
    estPose2 = mapState.getNodePose(nodeID2)
    poseFrame2 = Pose(estPose2)
    globalMedial2 = []

    for p in medial2_vec:
        globalMedial2.append(poseFrame2.convertLocalOffsetToGlobal(p))

    # GET THE ORDERED LIST OF OVERLAPPING PATHS FOR EACH NODE

    allSplices = mapState.getAllSplices2()
    resultSet1 = []
    resultSet2 = []

    for k in range(len(allSplices)):
        sPath = allSplices[k]
        path = sPath["skelPath"]
        memberShootIDs = sPath["memberShootIDs"]

        orientedSplice = orientPathLean(path, globalMedial1)

        resultArgs1 = getMultiDeparturePoint(
            orientedSplice,
            medial1_vec,
            estPose1,
            estPose1,
            memberShootIDs,
            nodeID1,
            pathPlotCount=k,
            hypID=mapState.hypothesisID,
            plotIter=run_output.plots,
        )

        resultArgs2 = getMultiDeparturePoint(
            orientedSplice,
            medial2_vec,
            estPose2,
            estPose2,
            memberShootIDs,
            nodeID2,
            pathPlotCount=k,
            hypID=mapState.hypothesisID,
            plotIter=run_output.plots,
        )

        (
            departurePoint1,
            depAngle1,
            isInterior1,
            isExist1,
            discDist1,
            maxFront,
            departurePoint2,
            depAngle2,
            isInterior2,
            isExist2,
            discDist2,
            maxBack,
            contigFrac,
            overlapSum,
            angDiff2,
        ) = resultArgs2

        resultSet1.append(resultArgs1 + (k,))
        resultSet2.append(resultArgs2 + (k,))

        # departurePoint1, angle1, isInterior1, isExist1, dist1, maxFront,
        # departurePoint2, angle2, isInterior2, isExist2, dist2, maxBack,
        # contigFrac, overlapSum, angDiff2

    # overlapSum secondary, contigFrac primary
    resultSet1 = sorted(resultSet1, key=itemgetter(13), reverse=False)
    resultSet1 = sorted(resultSet1, key=itemgetter(12), reverse=True)
    resultSet2 = sorted(resultSet2, key=itemgetter(13), reverse=False)
    resultSet2 = sorted(resultSet2, key=itemgetter(12), reverse=True)

    # FIXME:  temporary forced result
    if len(resultSet1) > 1:
        contigFrac0 = resultSet1[0][12]
        contigFrac1 = resultSet1[1][12]
        index0 = resultSet1[0][15]
        index1 = resultSet1[1][15]

        sPath0 = allSplices[index0]
        sPath1 = allSplices[index1]
        memberShootIDs0 = sPath0["memberShootIDs"]
        memberShootIDs1 = sPath1["memberShootIDs"]

        diff = fabs(contigFrac0 - contigFrac1)

        if diff < 0.05:
            if len(memberShootIDs0) < len(memberShootIDs1):
                result = resultSet1[0]
            else:
                result = resultSet1[1]
        else:
            result = resultSet1[0]

    else:
        result = resultSet1[0]

    result1 = result
    spliceIndex1 = result1[15]
    sPath1 = allSplices[spliceIndex1]

    mapState.departureResultSet1 = result1
    mapState.overlapSplice1 = sPath1
    mapState.memberShootIDs1 = sPath1["memberShootIDs"]

    if len(resultSet2) > 1:
        contigFrac0 = resultSet2[0][12]
        contigFrac1 = resultSet2[1][12]
        index0 = resultSet2[0][15]
        index1 = resultSet2[1][15]

        sPath0 = allSplices[index0]
        sPath1 = allSplices[index1]
        memberShootIDs0 = sPath0["memberShootIDs"]
        memberShootIDs1 = sPath1["memberShootIDs"]

        diff = fabs(contigFrac0 - contigFrac1)

        if diff < 0.05:
            if len(memberShootIDs0) < len(memberShootIDs1):
                result = resultSet2[0]
            else:
                result = resultSet2[1]
        else:
            result = resultSet2[0]

    else:
        result = resultSet2[0]

    result2 = result
    spliceIndex2 = result2[15]
    sPath2 = allSplices[spliceIndex2]

    mapState.departureResultSet2 = result2
    mapState.overlapSplice2 = sPath2
    mapState.memberShootIDs2 = sPath2["memberShootIDs"]


def checkBranch2(mapState, nodeID1, nodeID2, shootIDs, fore):
    # fore: check the front tips (departure index 0), else the back tips (index 1)
    side = 0 if fore else 1
    label = "F node" if fore else "B node"
    # 60 degree threshold
    ANG_THRESH = 1.047

    poseData = mapState.poseData

    (
        departurePoint1,
        depAngle1,
        isInterior1,
        isExist1,
        discDist1,
        maxFront,
        departurePoint2,
        depAngle2,
        isInterior2,
        isExist2,
        discDist2,
        maxBack,
        contigFrac,
        overlapSum,
        angDiff2,
        spliceIndex,
    ) = mapState.departureResultSet1

    departures1 = [isExist1, isExist2]
    interiors1 = [isInterior1, isInterior2]
    depPoints1 = [departurePoint1, departurePoint2]
    distances1 = [discDist1, discDist2]
    depAngles1 = [depAngle1, depAngle2]
    contig1 = (contigFrac, overlapSum)

    (
        departurePoint1,
        depAngle1,
        isInterior1,
        isExist1,
        discDist1,
        maxFront,
        departurePoint2,
        depAngle2,
        isInterior2,
        isExist2,
        discDist2,
        maxBack,
        contigFrac,
        overlapSum,
        angDiff2,
        spliceIndex,
    ) = mapState.departureResultSet2

    departures2 = [isExist1, isExist2]
    interiors2 = [isInterior1, isInterior2]
    depPoints2 = [departurePoint1, departurePoint2]
    distances2 = [discDist1, discDist2]
    depAngles2 = [depAngle1, depAngle2]
    contig2 = (contigFrac, overlapSum)

    logger.debug("%s %s %s %s", label + " departures", nodeID1, ":", departures1)
    logger.debug("%s %s %s %s", label + " departures", nodeID2, ":", departures2)
    logger.debug("%s %s %s %s", label + "  interiors", nodeID1, ":", interiors1)
    logger.debug("%s %s %s %s", label + "  interiors", nodeID2, ":", interiors2)
    logger.debug("%s %s %s %s", label + " contiguity", nodeID1, ":", contig1)
    logger.debug("%s %s %s %s", label + " contiguity", nodeID2, ":", contig2)
    logger.debug("%s %s %s %s", label + " depPoints", nodeID1, ":", depPoints1)
    logger.debug("%s %s %s %s", label + " depPoints", nodeID2, ":", depPoints2)
    logger.debug("%s %s %s %s", label + " distances", nodeID1, ":", distances1)
    logger.debug("%s %s %s %s", label + " distances", nodeID2, ":", distances2)
    logger.debug("%s %s %s %s", label + " depAngles", nodeID1, ":", depAngles1)
    logger.debug("%s %s %s %s", label + " depAngles", nodeID2, ":", depAngles2)
    logger.debug("%s %s %s %s", label + " contig", nodeID1, ":", contig1)
    logger.debug("%s %s %s %s", label + " contig", nodeID2, ":", contig2)

    # new junction finding logic
    # if terminal departures for each medial axis are None or exterior, than we stay
    # on existing paths
    # if a terminal departure exists that is internal, than we have a new junction

    # NODE1: CHECK FRONT AND BACK FOR BRANCHING EVENTS
    exist1 = departures1[side]
    interior1 = interiors1[side]
    term1 = exist1 and interior1

    # DISCREPANCY BETWEEN TIP-CLOSEST and DEPARTURE-CLOSEST POINT ON PATH

    # NODE2: CHECK FRONT AND BACK FOR BRANCHING EVENTS
    exist2 = departures2[side]
    interior2 = interiors2[side]
    term2 = exist2 and interior2

    depPoint1 = depPoints1[side]
    depPoint2 = depPoints2[side]

    depAngle1 = depAngles1[side]
    depAngle2 = depAngles2[side]

    angDiff = diffAngle(depAngle1, depAngle2)

    isFront1 = poseData.nodes[nodeID1].faceDir
    isFront2 = poseData.nodes[nodeID2].faceDir
    if isFront1 and not isFront2:
        dirFlag = side
    elif not isFront1 and isFront2:
        dirFlag = 1 - side
    else:
        logger.debug("%s %s", isFront1, isFront2)
        raise InvariantError("checkBranch2: not (not isFront1 and isFront2)")

    sF1 = poseData.nodes[nodeID1].spatialFeatures[0]
    sF2 = poseData.nodes[nodeID2].spatialFeatures[0]

    hasLandmark1 = True
    hasLandmark2 = True

    if sF1["bloomPoint"] is None and sF1["archPoint"] is None and sF1["inflectionPoint"] is None:
        hasLandmark1 = False

    if sF2["bloomPoint"] is None and sF2["archPoint"] is None and sF2["inflectionPoint"] is None:
        hasLandmark2 = False

    if hasLandmark1 or hasLandmark2:
        hasSpatialFeature = True
        logger.debug(
            "%s %s %s %s %s %s",
            "current pair",
            nodeID1,
            nodeID2,
            "has spatial landmark feature(s)",
            depPoint1,
            depPoint2,
        )
    else:
        hasSpatialFeature = False
        logger.debug(
            "%s %s %s %s %s %s",
            "current pair",
            nodeID1,
            nodeID2,
            "has no spatial landmark feature and cannot branch",
            depPoint1,
            depPoint2,
        )

        # print "REJECT, diverging pose has no spatial landmark feature", nodeID1,

    # depAngle refers to tip angle, which is not necessarily what we want
    # depPoint[2] is now inverted for forward angle
    parentPathID1 = 0
    parentPathID2 = 0
    if depPoint1 is not None:
        isUnique1, duplicatePathID1 = mapState.checkUniqueBranch2(
            parentPathID1, nodeID1, depPoint1[2], depPoint1
        )
    else:
        isUnique1 = False
        duplicatePathID1 = -1

    if depPoint2 is not None:
        isUnique2, duplicatePathID2 = mapState.checkUniqueBranch2(
            parentPathID2, nodeID2, depPoint2[2], depPoint2
        )
    else:
        isUnique2 = False
        duplicatePathID2 = -1

    # temporarily disable this branch requirement
    hasSpatialFeature = True

    if isUnique1 and duplicatePathID1 != -1:
        if not hasSpatialFeature:
            isUnique1 = False
            duplicatePathID1 = parentPathID1

    if isUnique2 and duplicatePathID2 != -1:
        if not hasSpatialFeature:
            isUnique2 = False
            duplicatePathID2 = parentPathID2

    isBranched = False
    if term1 and term2:
        if fabs(angDiff) < ANG_THRESH:
            if isUnique1 and isUnique2:
                isBranched = True
            if isUnique1 and not isUnique2:
                if dirFlag == 0:
                    isBranched = True
            if not isUnique1 and isUnique2:
                if dirFlag == 1:
                    isBranched = True
        else:
            if isUnique1 and isUnique2:
                if dirFlag == 0:
                    isBranched = True
                if dirFlag == 1:
                    isBranched = True
            if isUnique1 and not isUnique2:
                if dirFlag == 0:
                    isBranched = True
            if not isUnique1 and isUnique2:
                if dirFlag == 1:
                    isBranched = True
    elif term1 and not term2:
        if isUnique1:
            if exist2 and fabs(angDiff) < ANG_THRESH:
                isBranched = True
            else:
                if dirFlag == 0:
                    isBranched = True
    elif term2 and not term1:
        if isUnique2:
            if exist1 and fabs(angDiff) < ANG_THRESH:
                isBranched = True
            else:
                if dirFlag == 1:
                    isBranched = True

    if isBranched:
        mapState.isNodeBranching[nodeID1] = True
        mapState.isNodeBranching[nodeID2] = True

        # regenerate the topology when branching
        mapState.isNotBranched = False

    shootIDs, pathBranchIDs = mapState.determineBranchPair2(
        nodeID1,
        nodeID2,
        exist1,
        exist2,
        interior1,
        interior2,
        depAngle1,
        depAngle2,
        depPoint1,
        depPoint2,
        dirFlag,
        isUnique1,
        isUnique2,
        shootIDs,
    )

    if pathBranchIDs[0] is not None:
        mapState.memberShootIDs1.append(pathBranchIDs[0])

    if pathBranchIDs[1] is not None:
        mapState.memberShootIDs2.append(pathBranchIDs[1])

    return shootIDs
