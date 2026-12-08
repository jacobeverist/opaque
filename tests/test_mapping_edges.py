"""Degenerate inputs to mapping helpers end in a defined result or DegenerateInputError."""

import json
import math
import pickle
from copy import deepcopy
from dataclasses import FrozenInstanceError

import numpy as np
import pytest

from darkmapper.errors import DegenerateInputError, InvariantError
from darkmapper.estimation.particle_filter import _displace_job
from darkmapper.mapping import icp_geometry, paths
from darkmapper.mapping.bayes_mapper import BayesMapper
from darkmapper.mapping.icp_compat import _pairs, pairArray
from darkmapper.mapping.legacy_pose import Pose as LegacyPose
from darkmapper.mapping.pose_data import FrozenError, FrozenList, NodeData, PoseData, freeze
from darkmapper.mapping.skeleton_paths import computeGlobalControlPoses
from darkmapper.mapping.skeletons import computeSkeletonFromImage
from darkmapper.mapping.spline_fit import SplineFit
from darkmapper.perception.io import to_plain


def test_no_point_within_angle_is_rejected_by_distance():
    p, i, dist = icp_geometry.findClosestPointWithAngle([[0.0, 0.0, 0.0]], [0.1, 0.0, 1.5], 0.3)
    assert p is None and i == 0 and dist == math.inf


def test_closest_point_of_nothing_raises():
    with pytest.raises(DegenerateInputError):
        icp_geometry.findClosestPointInA([], [0.0, 0.0])


def test_collinear_medial_points_raise_instead_of_retrying_forever():
    with pytest.raises(DegenerateInputError):
        computeSkeletonFromImage([[0.0, 0.0], [0.5, 0.0], [1.0, 0.0]])


def test_job_with_a_misnamed_field_fails_at_the_call():
    with pytest.raises(TypeError):
        _displace_job({"particleIndex": 0, "nodeID": 3})


def _node(**fields):
    values = dict(
        aHull=[],
        medialAxis=[],
        numLeafs=0,
        faceDir=True,
        isBowtie=False,
        medialLongPaths=[],
        correctedPosture=[],
        isFeatureless=False,
        frontProbeError=[],
        backProbeError=[],
        travelDir=True,
        spatialFeatures=[],
    )
    return NodeData(**{**values, **fields})


def test_pose_data_snapshot_shares_entries_but_not_containers():
    p = PoseData()
    p.nodes[0] = _node(medialAxis=[[0.0, 0.0], [1.0, 0.0]])
    p.stops.append([0, 1])
    s = p.snapshot()
    assert s.nodes[0] is p.nodes[0]
    s.nodes[1] = _node(medialAxis=[[2.0, 0.0]])
    s.stops.append([2, 3])
    assert 1 not in p.nodes and p.stops == [[0, 1]]


def test_save_state_writes_what_json_dump_wrote(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    b = BayesMapper([[[0.0, 0.0], [1.0, 0.0]]])
    p = b.poseData
    for n in range(3):
        p.numNodes += 1
        p.nodes[n] = _node(
            medialAxis=[[float(n), np.float64(0.5)], [1.0, 2.0]],
            aHull=np.array([[0.0, 1.0], [2.0, 3.0]]),
            faceDir=n % 2 == 0,
            spatialFeatures=[{"bloomPoint": None, "inflectionPoint": [1.0, 2.0]}],
        )
        b.saveState()
        state = {
            "walls": b.walls,
            "numNodes": p.numNodes,
            "particleIDs": 1,
            "medialAxes": {k: v.medialAxis for k, v in p.nodes.items()},
            "aHulls": {k: v.aHull for k, v in p.nodes.items()},
            "isBowties": {k: v.isBowtie for k, v in p.nodes.items()},
            "faceDirs": {k: v.faceDir for k, v in p.nodes.items()},
            "medialLongPaths": {k: v.medialLongPaths for k, v in p.nodes.items()},
            "numLeafs": {k: v.numLeafs for k, v in p.nodes.items()},
            "correctedPostures": {k: v.correctedPosture for k, v in p.nodes.items()},
            "isNodeFeatureless": {k: v.isFeatureless for k, v in p.nodes.items()},
            "frontProbeError": {k: v.frontProbeError for k, v in p.nodes.items()},
            "backProbeError": {k: v.backProbeError for k, v in p.nodes.items()},
            "travelDirs": {k: v.travelDir for k, v in p.nodes.items()},
            "spatialFeatures": {k: v.spatialFeatures for k, v in p.nodes.items()},
            "mapHypIDs": [0],
        }
        written = (tmp_path / f"stateSave_{n:04d}.json").read_text()
        assert written == json.dumps(state, default=to_plain)


def test_frozen_entries_refuse_changes_and_copy_to_plain_containers():
    p = PoseData()
    p.nodes[0] = _node(
        medialAxis=freeze([[0.0, 1.0], [2.0, 3.0]]),
        spatialFeatures=freeze([{"bloomPoint": [1.0, 2.0]}]),
    )
    medial = p.nodes[0].medialAxis
    with pytest.raises(FrozenError):
        medial.append([4.0, 5.0])
    with pytest.raises(FrozenError):
        medial[0][1] = 9.0
    with pytest.raises(FrozenError):
        p.nodes[0].spatialFeatures[0]["bloomPoint"] = None
    with pytest.raises(FrozenInstanceError):
        p.nodes[0].medialAxis = []  # pyright: ignore[reportAttributeAccessIssue]
    assert medial == [[0.0, 1.0], [2.0, 3.0]] and medial + [[4.0]] == [
        [0.0, 1.0],
        [2.0, 3.0],
        [4.0],
    ]
    mine = deepcopy(medial)
    mine[0][1] = 9.0  # a deep copy is the caller's
    assert type(mine) is list and type(mine[0]) is list and medial[0][1] == 1.0
    restored = pickle.loads(pickle.dumps(medial))
    assert restored == medial and type(restored[0]) is FrozenList
    assert json.dumps(p.nodes[0].spatialFeatures) == json.dumps([{"bloomPoint": [1.0, 2.0]}])
    sub = p.subset([0])
    assert sub.nodes[0].medialAxis is medial and p.subset([1]).nodes == {}


def test_batched_local_offsets_match_the_per_point_conversion(close):
    rng = np.random.default_rng(0)
    for _ in range(200):
        frame = LegacyPose(rng.uniform(-7.0, 7.0, 3).tolist())
        offsets = rng.uniform(-4.0, 4.0, (15, 3)).tolist()
        batch = frame.convertLocalOffsetsToGlobal(offsets)
        assert close(batch, [frame.convertLocalOffsetToGlobal(o) for o in offsets])
    assert LegacyPose([1.0, 2.0, 0.5]).convertLocalOffsetsToGlobal([]) == []


def test_closest_points_with_angle_match_the_per_point_search():
    rng = np.random.default_rng(3)
    for t in range(300):
        # coarse coordinates in every third case make equal distances (first index wins)
        scale = 0.25 if t % 3 == 0 else None
        xy1 = rng.uniform(-3.0, 3.0, (rng.integers(0, 40), 2))
        xy2 = rng.uniform(-3.0, 3.0, (rng.integers(1, 40), 2))
        if scale:
            xy1, xy2 = np.round(xy1 / scale) * scale, np.round(xy2 / scale) * scale
        a = np.column_stack([xy1, rng.uniform(-9.0, 9.0, len(xy1))]).tolist()
        b = np.column_stack([xy2, rng.uniform(-9.0, 9.0, len(xy2))]).tolist()
        idx, dist = icp_geometry.closestPointsWithAngle(a, b, math.pi / 8)
        for k, p in enumerate(b):
            _, i, d = icp_geometry.findClosestPointWithAngle(a, p, math.pi / 8)
            assert (idx[k], dist[k]) == (i, d)


def test_pair_array_is_taken_as_the_flat_pair_list():
    pairs = [
        [[1.0, 2.0], [3.0, 4.0], [[0.1, 0.2], [0.3, 0.4]], [[0.5, 0.6], [0.7, 0.8]]],
        [[5.0, 6.0], [7.0, 8.0], [[1.1, 1.2], [1.3, 1.4]], [[1.5, 1.6], [1.7, 1.8]]],
    ]
    flat = [v for a, b, ca, cb in pairs for v in (*a, *ca[0], *ca[1], *b, *cb[0], *cb[1])]
    assert np.array_equal(_pairs(pairArray(pairs), 2), _pairs(flat, 2))


class _Paths:
    """The path bookkeeping ``paths.delEmptyPaths`` reads, without a whole map hypothesis."""

    def __init__(self, parents, nodes):
        self.pathClasses = {
            k: {"parentID": parent, "nodeSet": list(nodes.get(k, []))}
            for k, parent in parents.items()
        }

    def getPathIDs(self):
        return sorted(self.pathClasses)

    def getParentHash(self):
        return {k: c["parentID"] for k, c in self.pathClasses.items()}


def test_merging_deletes_the_sibling_paths_it_empties(monkeypatch):
    # short_junction seed 1: paths 6 and 7 shared nodes 46 and 47; merging 6 moved them to
    # path 0 and emptied 7, and generatePaths failed on 7's empty node set
    def delPath(mapState, pathID, mergeTargetID):
        del mapState.pathClasses[pathID]
        for c in mapState.pathClasses.values():
            if c["parentID"] == pathID:
                c["parentID"] = mergeTargetID

    monkeypatch.setattr(paths, "delPath", delPath)
    m = _Paths({0: None, 6: 0, 7: 6, 8: 7, 9: 0}, {0: [0, 1], 8: [5], 9: []})
    m.pathClasses[0]["nodeSet"] = []  # an empty root path stays
    paths.delEmptyPaths(m)
    assert m.getParentHash() == {0: None, 8: 0}


def test_spline_batch_lookups_match_the_per_point_ones() -> None:
    rng = np.random.default_rng(3)
    for _ in range(20):
        t = np.linspace(0.0, 2.0, 40)
        bend = rng.normal() * 0.5
        path = [[float(x), float(bend * x * x), 0.0] for x in t]
        spline = SplineFit(path, smooth=0.1)
        pts = (rng.normal(size=(30, 2)) * 0.3 + [1.0, bend]).tolist() + path[:3]
        us = spline.findUSet(pts)
        assert us == [spline.findU(p) for p in pts]
        us += [0.0, 0.995, 1.0]
        assert spline.getUVectorSet(us) == [list(spline.getUVector(u)) for u in us]


def test_spline_fits_of_one_input_share_their_samples() -> None:
    """A repeated fit gives the first fit's samples, and a caller's change to them stays its own."""
    pts = [[0.1 * i, 0.02 * i * i] for i in range(20)]
    first = SplineFit(pts).getUniformSamples()
    expected = deepcopy(first)
    first[0][0] = 99.0
    assert SplineFit([list(p) for p in pts]).getUniformSamples() == expected


def test_map_invariants_catch_a_corrupted_map():
    hyp = BayesMapper([[[0.0, 0.0], [1.0, 0.0]]]).mapState
    root = hyp.pathClasses[0]
    root["nodeSet"].append(0)
    root["localNodePoses"][0] = [0.0, 0.0, 0.0]
    hyp.nodePoses[0] = [0.0, 0.0, 0.0]
    hyp.checkInvariants([0])
    for corrupt in (
        lambda h: h.pathClasses[0]["nodeSet"].append(0),  # repeated node
        lambda h: h.pathClasses[0]["localNodePoses"].pop(0),  # pose table out of step
        lambda h: h.pathClasses.__setitem__(1, deepcopy(h.pathClasses[0]) | {"parentID": 7}),
        lambda h: h.pathClasses.__setitem__(
            1, deepcopy(h.pathClasses[0]) | {"parentID": 0, "nodeSet": [], "localNodePoses": {}}
        ),  # empty branch, bug 2 of doc/failure-audit.md
        lambda h: h.nodePoses.pop(0),
    ):
        h = deepcopy(hyp)
        corrupt(h)
        with pytest.raises(InvariantError):
            h.checkInvariants([0])
    with pytest.raises(InvariantError):
        hyp.checkInvariants([0, 1])  # node 1 in no path


def test_deleting_a_parent_keeps_its_childs_control_terms_in_place():
    # path 2 branches from path 1, which branches from path 0; deleting path 1 reparents path 2
    # to path 0, and its control terms must name the same global points as before
    hyp = BayesMapper([[[0.0, 0.0], [1.0, 0.0]]]).mapState
    root = hyp.pathClasses[0]
    hyp.pathClasses[1] = deepcopy(root) | {"parentID": 0, "controlPose": [1.0, 0.5, 0.7]}
    hyp.pathClasses[2] = deepcopy(root) | {
        "parentID": 1,
        "controlPose": [0.3, -0.2, -0.4],
        "controlTerm1_P": [0.1, 0.2],
        "controlTerm2_P": [0.6, -0.3],
    }
    hyp.localLeaf2LeafPathJunctions[1] = {}

    def terms_G(h):
        frames = computeGlobalControlPoses(h.getControlPoses(), h.getParentHash())
        parent = LegacyPose(frames[h.pathClasses[2]["parentID"]])
        return [
            parent.convertLocalToGlobal(h.pathClasses[2][k])
            for k in ("controlTerm1_P", "controlTerm2_P")
        ]

    before = terms_G(hyp)
    paths.delPath(hyp, 1, 0)
    assert hyp.pathClasses[2]["parentID"] == 0
    assert np.allclose(terms_G(hyp), before)
