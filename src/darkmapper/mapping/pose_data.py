"""
SHARED POSE DATA BETWEEN ALL MAP HYPOTHESES

"""


class PoseData:
    def __init__(self):

        self.numNodes = 0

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
        # robots with odometry: per forward node, its odometry displacement from the previous
        # forward node in that node's GPAC frame (None for the first); empty for the snake
        self.odomDeltas = {}
        # True when the two nodes of a pair were taken without moving: they share one pose
        self.hasOdometry = False
        self.odomNoise = 0.0
