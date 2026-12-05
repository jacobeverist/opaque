"""Python version of the C++ RefNode (formerly the Cython ``reference`` module)."""


class RefNode:
	"""Reference node at a joint; tracks how far the joints around it move from their angles
	when the node was created. The window spans the saddle joints (multiples of 4) around
	``jointID``."""

	__slots__ = ("refX", "refZ", "refP", "gndX", "gndZ", "gndP", "nodeID", "jointID", "numJoints",
		"nom", "full", "low", "high", "maxError", "activeTime", "errSum", "currError", "maxErrorReached",
		"newRoot")

	def __init__(self, nid, jid, x, z, p, numJoints, joints):
		self.refX = self.gndX = x
		self.refZ = self.gndZ = z
		self.refP = self.gndP = p
		self.nodeID = nid
		self.jointID = jid
		self.numJoints = numJoints

		interval = jid % 4
		low = jid - interval
		high = low + 4
		if low < 0:
			low = 0
		if high >= numJoints:
			high = numJoints - 1
		self.low = low
		self.high = high
		self.nom = tuple(float(joints[i]) for i in range(low, high + 1))
		self.full = len(self.nom) == 5

		self.maxError = 0.0
		self.activeTime = 0
		self.errSum = 0.0
		self.currError = 0.0
		self.maxErrorReached = 0
		self.newRoot = 0

	def getRefPoseX(self):
		return self.refX

	def getRefPoseZ(self):
		return self.refZ

	def getRefPoseP(self):
		return self.refP

	def getNodeID(self):
		return self.nodeID

	def getJointID(self):
		return self.jointID

	def setGroundTruthPose(self, x, z, p):
		self.gndX = x
		self.gndZ = z
		self.gndP = p

	def getGroundTruthPoseX(self):
		return self.gndX

	def getGroundTruthPoseZ(self):
		return self.gndZ

	def getGroundTruthPoseP(self):
		return self.gndP

	def computeStabilityError(self, joints):
		l = self.low
		if self.full:
			# unrolled 5-joint window; same summation order as the C++ loop
			a, b, c, d, e = self.nom
			error = abs(a - joints[l]) + abs(b - joints[l + 1]) + abs(c - joints[l + 2]) + abs(d - joints[l + 3]) + abs(e - joints[l + 4])
		else:
			error = 0.0
			for a, b in zip(self.nom, joints[l:self.high + 1]):
				error += abs(a - b)
		if error > self.maxError:
			self.maxError = error
		self.currError = error
		self.errSum += error
		if error > 0.1:
			self.maxErrorReached = 1
		return error

	def getStabilityError(self):
		return self.currError

	def getMaxStabilityError(self):
		return self.maxError

	def getAvgStabilityError(self):
		# the C++ divided by zero here (inf or nan) when updateTime was never called
		if self.activeTime == 0:
			return float("inf") if self.errSum else float("nan")
		return self.errSum / self.activeTime

	def isMaxErrorReached(self):
		return self.maxErrorReached

	def updateTime(self):
		self.activeTime += 1

	def setNewRoot(self, isRoot):
		self.newRoot = isRoot

	def isNewRoot(self):
		return self.newRoot


import numpy
from numba import njit


@njit(cache=True)
def _update(nom, low, width, active, joints, curr, errSum, maxErr, reached):
	for i in range(active.shape[0]):
		if active[i]:
			e = 0.0
			l = low[i]
			for k in range(width[i]):
				e += abs(nom[i, k] - joints[l + k])
			curr[i] = e
			errSum[i] += e
			if e > maxErr[i]:
				maxErr[i] = e
			if e > 0.1:
				reached[i] = True


class RefErrors:
	""" stability error of the active RefNode at each joint, all joints in one compiled call per
	frame; same arithmetic as RefNode.computeStabilityError. The node's own error fields are
	written back by sync(), when it is deactivated """

	def __init__(self, numJoints):
		self.nom = numpy.zeros((numJoints, 5))
		self.low = numpy.zeros(numJoints, dtype=numpy.int64)
		self.width = numpy.zeros(numJoints, dtype=numpy.int64)
		self.curr = numpy.zeros(numJoints)
		self.errSum = numpy.zeros(numJoints)
		self.maxErr = numpy.zeros(numJoints)
		self.reached = numpy.zeros(numJoints, dtype=numpy.bool_)
		self.nodes = [None] * numJoints

	def attach(self, i, node):
		self.sync(i)
		n = len(node.nom)
		self.nom[i, :n] = node.nom
		self.low[i] = node.low
		self.width[i] = n
		self.curr[i] = node.currError
		self.errSum[i] = node.errSum
		self.maxErr[i] = node.maxError
		self.reached[i] = bool(node.maxErrorReached)
		self.nodes[i] = node

	def update(self, joints, activeRef):
		_update(self.nom, self.low, self.width, numpy.asarray(activeRef, dtype=numpy.bool_),
			numpy.asarray(joints, dtype=float), self.curr, self.errSum, self.maxErr, self.reached)

	def sync(self, i):
		node = self.nodes[i]
		if node is not None:
			node.currError = float(self.curr[i])
			node.errSum = float(self.errSum[i])
			node.maxError = float(self.maxErr[i])
			node.maxErrorReached = int(self.reached[i])
