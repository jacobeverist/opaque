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
