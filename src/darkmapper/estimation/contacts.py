# from RefNode import RefNode
import cProfile
import logging
from copy import copy
from math import acos, asin, cos, fabs, pi, sin, sqrt

from darkmapper import output as run_output

# from ValueStability import ValueStability
from darkmapper.perception.stability import JointStability

from .ref_node import RefErrors, RefNode

logger = logging.getLogger(__name__)


class AverageContacts:
    def __init__(self, probe, insertionPose):
        # pose of joint 19 in the map frame when the probe was placed; the estimator's frame.
        # References are only ever computed from joint angles relative to this pose and to
        # earlier references, never from the simulator's actual poses.
        self.insertionPose = list(insertionPose)

        self.timeInc = 1
        self.count = 0

        self.prof = cProfile.Profile()

        # for drawing into the engine the points
        self.markers = []

        # details of probe
        self.probe = probe
        self.numJoints = self.probe.getNumJoints()

        # data output of angles over time
        # self.angle_output = open("frame/angle_output.txt", "w")

        # contact parameter arrays
        num = self.numJoints

        self.errorTime = [0 for i in range(num)]
        self.maskTime = [0 for i in range(num)]
        self.avgErr = [0.0 for i in range(num)]
        self.mask = [False for i in range(num)]
        self.maxErrorReached = [False for i in range(num)]

        # reference node ids
        self.originNode = 0
        self.lastNodes = []

        # active reference nodes
        self.numActiveRef = 0

        self.activeRef = [False for i in range(num)]
        self.activeRefPtr = [0 for i in range(num)]
        self.refErrors = RefErrors(num)
        self.lastActive = 0

        # proposed reference points
        self.numRef = 0
        self.refPoints = []

        # ref point constraints

        # tunable constants
        self.errorThresh = 0.15
        self.maskThresh = 0.98
        # self.timeThresh = 50.0
        # self.timeThresh = 5.0
        self.timeThresh = 1.0

        # variance threshold for determining joint stability
        # self.varThresh = 0.001
        # self.varThresh = 0.005
        self.varThresh = 0.1

        # forgetting factor of error average
        self.K = 0.05

        # number of data constructs we produce
        self.graphCount = 0
        self.poseCount = 0

        # variance estimator for determining stability
        # window variance per joint; the C++ ValueStability ignored its sample size and used 20
        self.jointVar = JointStability(self.numJoints, self.varThresh)

        self.L_saddlePoses = []
        self.R_saddlePoses = []
        self.inflectionPoses = []

        self.poses = []
        self.offsets = []
        self.destinationReached = False
        self.tipPoint = [0, 0, 0]

        # self.resetPose()

        # self._allRefNodes = []
        # self._allRefEnt = []

        # self.createNewNode(19)

    def isStable(self):
        stable = True

        for i in range(self.numJoints):
            if self.initMask[i] >= self.maskThresh:
                if not self.activeRef[i]:
                    stable = False
                    break

        # if not stable:
        # print "not stable"
        return stable

    def setCautious(self, isCautious=False):
        logger.debug("%s %s", "setCautious:", isCautious)
        if isCautious:
            self.varThresh = 0.001
            self.jointVar = JointStability(self.numJoints, self.varThresh)

            # self.timeThresh = 50.0
            self.setTimeThresh(50.0)
        else:
            self.varThresh = 0.1
            self.jointVar = JointStability(self.numJoints, self.varThresh)

            # self.timeThresh = 1.0
            self.setTimeThresh(1.0)

        # self.varThresh = varThresh

    def setTimerAliasing(self, timeInc):
        self.timeInc = timeInc

    def isStep(self):
        if self.count % self.timeInc == 0:
            return True

        return False

    def getAverageSegPose(self, targetSegment):

        if targetSegment == 0:
            pose = self.getAveragePose(0)

            pose[2] = pose[2] + self.probe.getServo(0)
            pose[2] = self.normalizeAngle(pose[2])
            pose[0] = pose[0] - self.probe.segLength * cos(pose[2])
            pose[1] = pose[1] - self.probe.segLength * sin(pose[2])

            return pose

        pose = self.getAveragePose(targetSegment - 1)

        # adding constant offset so that we are on the joint
        pose[0] = pose[0] + (self.probe.segLength / 2) * cos(pose[2])
        pose[1] = pose[1] + (self.probe.segLength / 2) * sin(pose[2])

        return pose

    def recoverPose(self, targetJoint):
        """
        Recover the pose when all reference nodes are deactivated

        previously we were using the last created reference
        instead, we are now using the last active reference
        this guarantees that the data is more up-to-date and
        reduces the chance of wildly inaccurate re-estimation
        from very stale and unstable old reference nodes
        """

        lastNodeIndex = 1
        success = False

        while lastNodeIndex <= len(self.lastNodes):
            jointErrors = []

            lastNode = self.lastNodes[-lastNodeIndex]
            allJoints = lastNode[2]

            # compute the error in the 5 closest joints
            if targetJoint >= self.numJoints - 3:
                for i in range(self.numJoints - 5, self.numJoints):
                    jointErrors.append(allJoints[i] - self.probe.getServo(i))

            elif targetJoint <= 2:
                for i in range(0, 5):
                    jointErrors.append(allJoints[i] - self.probe.getServo(i))

            else:
                for i in range(targetJoint - 2, targetJoint + 2 + 1):
                    jointErrors.append(allJoints[i] - self.probe.getServo(i))

            # check maximum error, go to next lastNode if too great
            tooGreat = False
            for i in range(len(jointErrors)):
                if fabs(jointErrors[i]) > 0.3:
                    tooGreat = True

            if tooGreat:
                lastNodeIndex += 1
            else:
                success = True
                break

        if success:
            # print "recovered with the " + str(lastNodeIndex) + "th last node out of
            # " + str(len(self.lastNodes)) + " total nodes"

            recentNode = self.lastNodes[-lastNodeIndex][0]

            # refX, refZ, refP = recentNode.getRefPose()
            refX = recentNode.getRefPoseX()
            refZ = recentNode.getRefPoseZ()
            refP = recentNode.getRefPoseP()
            initPose = [refX, refZ, refP]

            jointID = recentNode.getJointID()
            pose = self.probe.getJointWRTJointPose(initPose, jointID, targetJoint)

            return pose

        else:
            # print "recovered with the last active node.  Unable to find stable
            # reference out of " + str(len(self.lastNodes)) + " total nodes"
            recentNode = self.activeRefPtr[self.lastActive]

            # refX, refZ, refP = recentNode.getRefPose()
            refX = recentNode.getRefPoseX()
            refZ = recentNode.getRefPoseZ()
            refP = recentNode.getRefPoseP()

            initPose = [refX, refZ, refP]

            jointID = recentNode.getJointID()
            pose = self.probe.getJointWRTJointPose(initPose, jointID, targetJoint)

            return pose

    def deactivateNode(self, i):
        self.refErrors.sync(i)
        self.activeRef[i] = False
        self.lastActive = i
        self.numActiveRef -= 1
        self.jointVar.reset(i)

        # record the joints at this time step to determine what has moved in the future
        allJoints = []
        for j in range(self.numJoints):
            allJoints.append(self.probe.getServo(j))

        self.lastNodes.append([self.activeRefPtr[i], self.count, allJoints])

        # only keep the last 10 in memory
        if len(self.lastNodes) > 10:
            self.lastNodes = self.lastNodes[1:]

    def getAveragePose(self, targetJoint):

        # find the first active reference from which to determine the new node's position in space
        refExists = False
        # refNumber = 0
        # isNewRoot = False
        # refCount = 0

        # search for the largest consecutive section of stable reference nodes
        nodes = list(range(0, self.numJoints - 1))

        prevActive = False
        currStart = 0
        currSize = 0
        maxConsec = 0
        maxSize = 0

        # select the largest contiguous set of reference points to compute the average pose
        for i in nodes:
            if self.activeRef[i]:
                currStart = i
                if prevActive:
                    currSize += 1

                    if currSize > maxSize:
                        maxSize = currSize
                        maxConsec = currStart
                else:
                    prevActive = True
                    currSize = 1
            else:
                currSize = 0
                currStart = 0
                prevActive = False

        if maxSize > 0:
            refExists = True
            # refNumber = maxConsec

        # record this as new reference point
        pose = [0.0, 0.0, 0.0]

        nodes = list(range(maxConsec - maxSize + 1, maxConsec + 1))

        # refCount = maxSize
        refCount = 0

        if refExists:
            sumX = 0.0
            sumY = 0.0
            sumPx = 0.0
            sumPy = 0.0

            for j in nodes:
                if self.activeRef[j]:
                    # print "ref ", j
                    # with an existing reference point, we determine the new
                    # node's position with respect to it
                    # refX, refZ, refP = self.activeRefPtr[j].getRefPose()

                    refX = self.activeRefPtr[j].getRefPoseX()
                    refZ = self.activeRefPtr[j].getRefPoseZ()
                    refP = self.activeRefPtr[j].getRefPoseP()

                    initPose = [refX, refZ, refP]
                    jointID = self.activeRefPtr[j].getJointID()
                    pose = self.probe.getJointWRTJointPose(initPose, jointID, targetJoint)
                    sumX += pose[0]
                    sumY += pose[1]
                    sumPx += cos(pose[2])
                    sumPy += sin(pose[2])

                    refCount += 1

            sumX /= refCount
            sumY /= refCount
            mag = sqrt(sumPx**2 + sumPy**2)
            sumPx /= mag
            sumPy /= mag

            vecAng = acos(sumPx)
            if asin(sumPy) < 0:
                vecAng = -vecAng

            pose = [sumX, sumY, vecAng]

        # this is the first node, so reference from 0,0
        elif self.numRef == 0:
            logger.debug("ERROR: getAveragePose() with no references!")
            pose = self.probe.getJointWRTJointPose(self.insertionPose, 19, targetJoint)

        else:
            # no active node exists and not the first,
            pose = self.recoverPose(targetJoint)

        return pose

    def getClosestPose(self, targetJoint):
        # find the first active reference from which to determine the new node's position in space
        refExists = False
        refNumber = 0
        # isNewRoot = False

        if targetJoint == -1:
            midJoint = 0
        elif targetJoint == self.numJoints:
            midJoint = self.numJoints - 1
        else:
            midJoint = targetJoint

            if self.activeRef[midJoint]:
                # refX, refZ, refP = self.activeRefPtr[midJoint].getRefPose()

                refX = self.activeRefPtr[midJoint].getRefPoseX()
                refZ = self.activeRefPtr[midJoint].getRefPoseZ()
                refP = self.activeRefPtr[midJoint].getRefPoseP()

                return [refX, refZ, refP]

        # FIXME: find the *closest* recent node, not the *first*
        nodes = list(range(0, targetJoint - 1))
        nodes.reverse()

        for j in nodes:
            if self.activeRef[j]:
                refExists = True
                refNumber = j
                break

        if not refExists:
            nodes = list(range(0, self.numJoints - 1))
            nodes.reverse()
            for j in nodes:
                if self.activeRef[j]:
                    refExists = True
                    refNumber = j
                    break

        # record this as new reference point
        pose = [0.0, 0.0, 0.0]

        if refExists:
            # with an existing reference point, we determine the new node's position
            # with respect to it
            # refX, refZ, refP = self.activeRefPtr[refNumber].getRefPose()

            refX = self.activeRefPtr[refNumber].getRefPoseX()
            refZ = self.activeRefPtr[refNumber].getRefPoseZ()
            refP = self.activeRefPtr[refNumber].getRefPoseP()

            initPose = [refX, refZ, refP]
            jointID = self.activeRefPtr[refNumber].getJointID()
            pose = self.probe.getJointWRTJointPose(initPose, jointID, targetJoint)
            return pose

        else:
            # no active node exists and not the first,
            pose = self.recoverPose(targetJoint)
            return pose

    def resetPose(self, estPose=None):

        # self.errorTime[i] = 0
        # self.maskTime[i] = 0
        # self.avgErr[i] = (1.0 - self.K) * (self.avgErr[i]) + self.K * self.probe.getError(i)
        # self.jointVar[i].addData(self.probe.getServo(i))

        # not self.activeRef[i]
        # not self.maxErrorReached[i]
        # (self.avgErr[i] > self.errorThresh)
        # (self.mask[i] > self.maskThresh)
        # (self.maskTime[i] > self.timeThresh)

        # contact parameter arrays
        if estPose is None:
            estPose = []
        num = self.numJoints

        # reference node ids
        self.originNode = 0

        # active reference nodes
        self.numActiveRef = 0

        self.activeRef = [False for i in range(num)]
        self.activeRefPtr = [0 for i in range(num)]
        self.refErrors = RefErrors(num)

        # deference the child nodes now
        # for child in self._allRefNodes:
        # 	self.probe._mgr.destroySceneNode(child)

        # self._allRefNodes = []

        # for child in self._allRefEnt:
        # 	self.probe._mgr.destroyEntity(child)

        # for i in range(self.numJoints):
        # 	self._allRefEnt[i].setVisible(False)

        # proposed reference points
        self.numRef = 0
        self.refPoints = []

        # ref point constraints

        # number of data constructs we produce
        self.graphCount = 0
        self.poseCount = 0

        self.L_saddlePoses = []
        self.R_saddlePoses = []
        self.inflectionPoses = []

        self.poses = []
        self.offsets = []
        self.destinationReached = False
        self.tipPoint = [0, 0, 0]

        startJoint = 0
        endJoint = self.numJoints

        if estPose != []:
            # print "creating forced pose reference node", 19, "with estPose =", estPose
            self.createNewNode(19, forcePose=estPose)
            ##self.createEdges(newNode)

        # print "self.activeRef =", self.activeRef
        # print "startJoint, endJoint =", startJoint, endJoint

        for i in range(startJoint, endJoint):
            # if not self.activeRef[i] and not self.maxErrorReached[i] and
            # (self.avgErr[i] > self.errorThresh) and (self.mask[i] > self.maskThresh)
            # and (self.maskTime[i] > self.timeThresh):
            if not self.activeRef[i]:
                # print "creating reference node", i

                # create a new reference node
                self.createNewNode(i)

                # create position constraints between all the current active reference nodes
                ##self.createEdges(newNode)

                # print "self.activeRef =", self.activeRef

    def setMask(self, mask):
        self.initMask = copy(mask)
        # print "setting mask:", self.initMask

    def step(self, probeState):
        self.count += 1
        if not self.isStep():
            return

        if True:
            # amplitude max
            for i in range(self.numJoints):
                self.mask[i] = self.initMask[i]

            # update error timers
            # for i in range(self.numJoints):
            # 	if self.probe.getError(i) > self.errorThresh:
            # 		self.errorTime[i] += 1
            # 	else:
            # 		self.errorTime[i] = 0

            # update mask timers
            for i in range(self.numJoints):
                if self.mask[i] >= 1.0:
                    self.maskTime[i] += 1
                else:
                    self.maskTime[i] = 0

            # compute the position of each joint with a moving average

            for i in range(self.numJoints):
                self.avgErr[i] = (1.0 - self.K) * (self.avgErr[i]) + self.K * self.probe.errors[i]

            # joint variance computation for stability checking
            self.jointVar.add([self.probe.getServo(i) for i in range(self.numJoints)])

            # include all joints for node creation
            startJoint = 0
            endJoint = self.numJoints

            # 1. compute the stability of a length between contact points
            # 2. deactive the whole length
            # 3. hypothesize the slip mode
            # 4. reactivate the nodes when things become stable again

            # stability error of every active reference node, one call for all joints; nodes
            # activated or deactivated in the loop below only change their own joint
            self.refErrors.update(self.probe.getProbeState()["joints"], self.activeRef)
            refReached = self.refErrors.reached

            for i in range(startJoint, endJoint):
                if self.activeRef[i]:
                    if refReached[i]:
                        # print "maxErrorReached for", i, "because
                        # maxError =",
                        # self.activeRefPtr[i].getMaxStabilityError(),
                        # "and currError =",
                        # self.activeRefPtr[i].getStabilityError()
                        self.deactivateNode(i)

                        self.maxErrorReached[i] = True
                        # print "caseA", i

                        # if self.numActiveRef == 0:
                        # print "WARNING: all active reference nodes lost!
                        # Last is node", i, "due to maxError"

                        # reset variance calculation
                        self.jointVar.reset(i)

                if self.mask[i] < 1.0 and self.maxErrorReached[i]:
                    self.maxErrorReached[i] = False

                # add new node from joint if it crosses threshold
                # only check error threshold on joints that are taut, maxed Gaussian
                if (
                    not self.activeRef[i]
                    and not self.maxErrorReached[i]
                    and (self.avgErr[i] > self.errorThresh)
                    and (self.mask[i] > self.maskThresh)
                    and (self.maskTime[i] > self.timeThresh)
                ):
                    # create a new reference node
                    self.createNewNode(i)

                    # create position constraints between all the current active reference nodes
                    # self.createEdges(newNode)

                elif self.activeRef[i] and self.mask[i] < 1.0:
                    # print "deactivating", i, "because mask =", self.mask[i]
                    self.deactivateNode(i)

                    # if self.numActiveRef == 0:
                    # print "WARNING: all active reference nodes lost!  Last
                    # is node", i, "due to mask"

                    # reset variance calculation
                    self.jointVar.reset(i)

            jointStable = self.jointVar.is_stable()
            for i in range(startJoint, endJoint):
                if not self.activeRef[i]:
                    isStable = True

                    low = i - 4
                    high = i + 4

                    if low < 0:
                        low = 0
                    if high >= self.numJoints:
                        high = self.numJoints

                    if not jointStable[low:high].all():
                        isStable = False

                    # the neighborhood has stabled, now lets reactivate the reference
                    if (
                        isStable
                        and self.mask[i] > self.maskThresh
                        and self.maskTime[i] > self.timeThresh
                    ):
                        # create a new reference node
                        self.createNewNode(i)

                        # create position constraints between all the current active reference nodes
                        # self.createEdges(newNode)

        # save the gray map every 5 frames
        if self.count % 100 == 0:
            pass
            # mapping.saveMap()

    def setTimeThresh(self, thresh):
        self.timeThresh = thresh

    def draw(self):
        if not run_output.plots:
            return
        pass

    def createNewNode(self, newJointID, forcePose=None):

        # find the first active reference from which to determine the new node's position in space
        if forcePose is None:
            forcePose = []
        refExists = False
        refNumber = 0
        isNewRoot = False

        # FIXME: find the *closest* recent node, not the *first*

        nodes = list(range(0, newJointID - 1))
        nodes.reverse()

        for j in nodes:
            if self.activeRef[j]:
                refExists = True
                refNumber = j
                break

        if not refExists:
            nodes = list(range(0, self.numJoints - 1))
            nodes.reverse()
            for j in nodes:
                if self.activeRef[j]:
                    refExists = True
                    refNumber = j
                    break

        # set the current node as active
        self.activeRef[newJointID] = True
        self.numActiveRef += 1

        # record this as new reference point
        pose = [0.0, 0.0, 0.0]

        if refExists:
            # with an existing reference point, we determine the new node's position
            # with respect to it
            # refX, refZ, refP = self.activeRefPtr[refNumber].getRefPose()

            refX = self.activeRefPtr[refNumber].getRefPoseX()
            refZ = self.activeRefPtr[refNumber].getRefPoseZ()
            refP = self.activeRefPtr[refNumber].getRefPoseP()

            initPose = [refX, refZ, refP]
            jointID = self.activeRefPtr[refNumber].getJointID()
            pose = self.probe.getJointWRTJointPose(initPose, jointID, newJointID)

        # this is the first node, so reference from 0,0
        elif self.numRef == 0:
            if forcePose != []:
                origin = forcePose
                logger.debug("%s %s", "createNewNode() taking forced pose of", forcePose)
            else:
                # initialize the first reference node with its position in global coordinates
                origin = self.probe.getJointWRTJointPose(self.insertionPose, 19, newJointID)
                logger.debug("%s %s", "initial pose at joint", newJointID)

            # initialize the first reference node with its position in global coordinates
            # origin[0] += 2.0
            # print "initial pose at joint", newJointID

            # origin[2] = self.normalizeAngle(origin[2]+math.pi)

            probeState = self.probe.getProbeState()
            joints = probeState["joints"]

            # originNode = RefNode(-1,newJointID,origin[0],origin[1],origin[2], self.probe)
            originNode = RefNode(
                -1, newJointID, origin[0], origin[1], origin[2], len(joints), joints
            )

            # refX, refZ, refP = originNode.getRefPose()

            refX = originNode.getRefPoseX()
            refZ = originNode.getRefPoseZ()
            refP = originNode.getRefPoseP()

            initPose = [refX, refZ, refP]
            logger.debug("%s %s", "initPose =", initPose)

            jointID = originNode.getJointID()

            logger.debug("%s %s %s %s", "jointID =", jointID, "newJointID =", newJointID)

            pose = self.probe.getJointWRTJointPose(initPose, jointID, newJointID)

            logger.debug("%s %s", "finalPose =", pose)
            # print initPose,pose

        else:
            # no active node exists and not the first,
            pose = self.recoverPose(newJointID)
            isNewRoot = True

        # create the new node
        nodeID = self.numRef
        # newNode = RefNode(nodeID, newJointID, pose[0], pose[1], pose[2], self.probe)

        probeState = self.probe.getProbeState()
        joints = probeState["joints"]
        newNode = RefNode(nodeID, newJointID, pose[0], pose[1], pose[2], len(joints), joints)

        newNode.setNewRoot(isNewRoot)

        self.activeRefPtr[newJointID] = newNode
        self.refErrors.attach(newJointID, newNode)

        # record it to the array so we can access it later
        self.refPoints.append(newNode)
        self.numRef += 1

        return newNode

        # record the root nodes or orphan nodes, the breaks in the graph
        # rootNodes = open(fileName4, 'w')
        # for i in range(self.numRef):
        # 	if self.refPoints[i].isNewRoot():
        # 		nodeID = self.refPoints[i].getNodeID()
        # 		rootNodes.write(str(nodeID) + " " + str(self.refPoints[i].getGuideNode()) + "\n")

        # rootNodes.close()

        # return copy(self.activeRefPtr[jointID].getRefPose())

    def normalizeAngle(self, angle):
        while angle > pi:
            angle = angle - 2 * pi

        while angle <= -pi:
            angle = angle + 2 * pi

        return angle
