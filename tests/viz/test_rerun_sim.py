"""The 3D scene for rerun: geom poses from MjData."""

import numpy as np
import rerun as rr

from darkmapper import cli, config
from darkmapper.viz.rerun_sim import BOX, CYLINDER, SimScene


def test_arm_scene_has_its_geoms_at_their_world_poses() -> None:
    rr.init("test_rerun_sim")
    rr.memory_recording()
    cfg = config.RunConfig(map_file=str(config.DEFAULT_MAP), robot_type="arm")
    sim = cli.build(cfg).sim
    scene = SimScene(sim.model, sim.data)
    m = sim.model
    # the arm: 12 link boxes and the base cylinder move; the walls do not
    assert len(scene.moving[BOX]) == 12 and len(scene.moving[CYLINDER]) == 1
    q = scene._quats(scene.moving[BOX])
    assert np.allclose(np.linalg.norm(q, axis=1), 1)
    # a geom's quaternion (xyzw) turns its local x axis into the first column of geom_xmat
    g = scene.moving[BOX][3]
    x, y, z, w = q[3]
    first = [1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)]
    assert np.allclose(first, sim.data.geom_xmat[g].reshape(3, 3)[:, 0])
    assert m.geom_type[g] == BOX
    scene.log()
