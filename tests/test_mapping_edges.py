"""Degenerate inputs to mapping helpers end in a defined result or DegenerateInputError."""

import json
import math

import numpy as np
import pytest

from darkmapper.errors import DegenerateInputError
from darkmapper.estimation.particle_filter import _displace_job
from darkmapper.mapping import icp_geometry
from darkmapper.mapping.bayes_mapper import BayesMapper
from darkmapper.mapping.pose_data import PoseData
from darkmapper.mapping.skeletons import computeSkeletonFromImage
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


def test_pose_data_snapshot_shares_entries_but_not_containers():
    p = PoseData()
    p.medialAxes[0] = [[0.0, 0.0], [1.0, 0.0]]
    p.stops.append([0, 1])
    s = p.snapshot()
    assert s.medialAxes[0] is p.medialAxes[0]
    s.medialAxes[1] = [[2.0, 0.0]]
    s.stops.append([2, 3])
    assert 1 not in p.medialAxes and p.stops == [[0, 1]]


def test_save_state_writes_what_json_dump_wrote(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    b = BayesMapper([[[0.0, 0.0], [1.0, 0.0]]])
    p = b.poseData
    for n in range(3):
        p.numNodes += 1
        p.medialAxes[n] = [[float(n), np.float64(0.5)], [1.0, 2.0]]
        p.aHulls[n] = np.array([[0.0, 1.0], [2.0, 3.0]])
        p.faceDirs[n] = n % 2 == 0
        p.spatialFeatures[n] = [{"bloomPoint": None, "inflectionPoint": [1.0, 2.0]}]
        b.saveState()
        state = {
            "walls": b.walls,
            "numNodes": p.numNodes,
            "particleIDs": b.particleIDs,
            "medialAxes": p.medialAxes,
            "aHulls": p.aHulls,
            "isBowties": p.isBowties,
            "faceDirs": p.faceDirs,
            "medialLongPaths": p.medialLongPaths,
            "numLeafs": p.numLeafs,
            "correctedPostures": p.correctedPostures,
            "isNodeFeatureless": p.isNodeFeatureless,
            "frontProbeError": p.frontProbeError,
            "backProbeError": p.backProbeError,
            "travelDirs": p.travelDirs,
            "spatialFeatures": p.spatialFeatures,
            "mapHypIDs": list(b.mapHyps.keys()),
        }
        written = (tmp_path / f"stateSave_{n:04d}.json").read_text()
        assert written == json.dumps(state, default=to_plain)
