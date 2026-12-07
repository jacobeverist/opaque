"""
SHARED POSE DATA BETWEEN ALL MAP HYPOTHESES

"""

from copy import copy


class PoseData:
    def __init__(self):

        self.numNodes = 0
        # node IDs of each stop, in sweep order; the first is the stop's anchor
        self.stops: list[list[int]] = []

        self.medialAxes = {}
        self.aHulls = {}
        self.isBowties = {}
        self.faceDirs = {}
        self.travelDirs = {}
        self.medialLongPaths = {}
        self.numLeafs = {}
        self.correctedPostures = {}
        self.isNodeFeatureless = {}
        self.frontProbeError = {}
        self.backProbeError = {}
        self.spatialFeatures = {}
        # stops placed by odometry: per forward node, its odometry displacement from the previous
        # forward node in that node's GPAC frame (None for the first). A node in it marks the
        # stop as placed by odometry; empty for the snake
        self.odomDeltas = {}
        self.odomNoise = 0.0

    def snapshot(self) -> "PoseData":
        """A copy for a map hypothesis: new dicts and stop list over the same per-node values.

        Each node's entries are written once, when the node is loaded, and are not changed
        afterwards, so they are shared rather than deep-copied (deep copies made the cost of a
        node grow with the number of nodes). Code that changes an entry in place must copy it.
        """
        new = copy(self)
        for name, value in vars(self).items():
            if isinstance(value, (dict, list)):
                setattr(new, name, copy(value))
        return new
