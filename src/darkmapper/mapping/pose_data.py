"""
SHARED POSE DATA BETWEEN ALL MAP HYPOTHESES

"""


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
