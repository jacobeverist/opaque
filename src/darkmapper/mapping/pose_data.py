"""
SHARED POSE DATA BETWEEN ALL MAP HYPOTHESES

Each node's entries are frozen when the node is loaded (``freeze``): every map hypothesis shares
them, so a change in place would change them for all. A frozen list or dict raises
``FrozenError`` on a change in place; ``copy`` and ``deepcopy`` of one give a plain mutable
container, which belongs to the caller.
"""

from copy import copy, deepcopy
from dataclasses import dataclass
from typing import Any

import numpy as np

from .local_node import computeHullAxis


class FrozenError(TypeError):
    """A frozen PoseData entry was changed in place: copy it first."""


def _refuse(self, *args, **kwargs):
    raise FrozenError(f"{type(self).__name__} is shared PoseData; copy it before changing it")


class FrozenList(list):
    """A list that cannot be changed in place. Compares, adds, slices, iterates, pickles and
    encodes to JSON as the list it was made from."""

    __setitem__ = __delitem__ = __iadd__ = __imul__ = _refuse
    append = extend = insert = pop = remove = clear = sort = reverse = _refuse

    def __reduce__(self):
        return (FrozenList, (list(self),))

    def __copy__(self):
        return list(self)

    def __deepcopy__(self, memo):
        return [deepcopy(v, memo) for v in self]


class FrozenDict(dict):
    """A dict that cannot be changed in place; otherwise a dict."""

    __setitem__ = __delitem__ = __ior__ = _refuse
    update = pop = popitem = clear = setdefault = _refuse

    def __reduce__(self):
        return (FrozenDict, (dict(self),))

    def __copy__(self):
        return dict(self)

    def __deepcopy__(self, memo):
        return {deepcopy(k, memo): deepcopy(v, memo) for k, v in self.items()}


def freeze(value: Any) -> Any:
    """A frozen copy of ``value``: lists and dicts become FrozenList and FrozenDict, numpy arrays
    read-only copies, all the way down. The original stays the caller's."""
    if isinstance(value, list):
        return FrozenList(freeze(v) for v in value)
    if isinstance(value, dict):
        return FrozenDict((k, freeze(v)) for k, v in value.items())
    if isinstance(value, tuple):
        return tuple(freeze(v) for v in value)
    if isinstance(value, np.ndarray):
        a = value.copy()
        a.flags.writeable = False
        return a
    return value


@dataclass(frozen=True)
class NodeData:
    """What the mapper reads of one node: its hull and medial axis (GPAC frame), posture, probe
    errors and features. A record is never changed after it is made; a node's data is replaced by
    a new record. ``nodeData(node, frozen=True)`` makes the entries read-only (``freeze``)."""

    aHull: Any
    medialAxis: Any
    numLeafs: int
    faceDir: bool
    isBowtie: bool
    medialLongPaths: Any
    correctedPosture: Any
    isFeatureless: bool
    frontProbeError: Any
    backProbeError: Any
    travelDir: Any
    spatialFeatures: Any


# NodeData field -> its key in the saved state files
SAVED_NAMES = {
    "medialAxis": "medialAxes",
    "aHull": "aHulls",
    "isBowtie": "isBowties",
    "faceDir": "faceDirs",
    "medialLongPaths": "medialLongPaths",
    "numLeafs": "numLeafs",
    "correctedPosture": "correctedPostures",
    "isFeatureless": "isNodeFeatureless",
    "frontProbeError": "frontProbeError",
    "backProbeError": "backProbeError",
    "travelDir": "travelDirs",
    "spatialFeatures": "spatialFeatures",
}


def nodeData(node, frozen: bool = False) -> NodeData:
    """The record of a LocalNode. With ``frozen`` the entries are frozen copies, for data shared
    by every snapshot; without, they are the node's own objects."""
    hull, medial = computeHullAxis(node.nodeID, node, tailCutOff=False)
    f = freeze if frozen else (lambda v: v)
    return NodeData(
        aHull=f(hull),
        medialAxis=f(medial),
        numLeafs=node.getNumLeafs(),
        faceDir=node.faceDir,
        isBowtie=node.isBowtie,
        medialLongPaths=f(node.medialLongPaths),
        correctedPosture=f(node.getStableGPACPosture()),
        isFeatureless=node.getIsFeatureless(),
        frontProbeError=f(node.frontProbeError),
        backProbeError=f(node.backProbeError),
        travelDir=node.travelDir,
        spatialFeatures=f(node.spatialFeatures),
    )


class PoseData:
    def __init__(self):

        self.numNodes = 0
        # node IDs of each stop, in sweep order; the first is the stop's anchor
        self.stops: list[list[int]] = []

        self.nodes: dict[int, NodeData] = {}
        # stops placed by odometry: per forward node, its odometry displacement from the previous
        # forward node in that node's frame (None for the first). Only some nodes have an
        # entry and a node in it marks the stop as placed by odometry, so it is not a NodeData
        # field; empty for the snake
        self.odomDeltas = {}
        self.odomNoise = 0.0
        # the body has a rigid base (Body.stable_base): a node's frame is the base and a stop's
        # nodes share its pose, which placing a path again does not move
        # (pose_particles.updateMaxParticle)
        self.stableBase = False

    def snapshot(self) -> "PoseData":
        """A copy for a map hypothesis: new dicts and stop list over the same frozen per-node
        entries, which are shared rather than deep-copied (deep copies made the cost of a node
        grow with the number of nodes)."""
        new = copy(self)
        for name, value in vars(self).items():
            if isinstance(value, (dict, list)):
                setattr(new, name, copy(value))
        return new

    def subset(self, nodeIDs) -> "PoseData":
        """A snapshot with only the entries of ``nodeIDs``, for a job that reads only those
        nodes: a job is pickled to a worker process, and the whole map would grow with it."""
        new = self.snapshot()
        keep = set(nodeIDs)
        for name, value in vars(new).items():
            if isinstance(value, dict):
                setattr(new, name, {k: v for k, v in value.items() if k in keep})
        return new
