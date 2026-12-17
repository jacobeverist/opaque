"""Contact methods on a target-end record (``darkmapper.robots.arm.contacts.end_contacts``)."""

import numpy as np

from darkmapper.perception.local_maps import UNKNOWN, Grid
from darkmapper.robots.arm import contacts as C
from darkmapper.sim.mujoco_arm import ArmParams


def _event(params: ArmParams, link: int, s: float, force: float) -> tuple[dict, np.ndarray]:
    """An end record of the front arm, bent, with one wall contact at ``s`` m along the left
    side of ``link``: the effort reading is minus the torque the contact applies."""
    n = params.num_links
    angles = np.zeros(2 * n)
    angles[:n] = 0.4
    joints = C.links(C.arm_geometry(params), angles, True)
    x, y, h = joints[link]
    d, nrm = np.array([np.cos(h), np.sin(h)]), np.array([-np.sin(h), np.cos(h)])
    p = np.array([x, y]) + s * d + params.link_width / 2 * nrm
    tau = force * C.point_torques(joints, link, p[None], nrm[None])[0]
    efforts = np.zeros(2 * n)
    efforts[:n] = -tau
    return {"outcome": "contact", "angles": angles, "efforts": efforts}, p


def test_end_contacts_detects_isolates_and_places_one_contact() -> None:
    params = ArmParams()
    grid = Grid(0.05, 3.0)
    occ = grid.blank(UNKNOWN)
    ev, p = _event(params, 3, 0.08, 2.0)
    out = C.end_contacts(ev, True, params, C.ContactParams(), occ, grid)
    assert out.detected and out.link == 3
    assert len(out.single) and np.linalg.norm(out.single - p, axis=1).min() < 0.01
    assert len(out.wall) and not len(out.pair)
    quiet = C.end_contacts(
        _event(params, 3, 0.08, 0.1)[0], True, params, C.ContactParams(), occ, grid
    )
    assert not quiet.detected and quiet.link is None and not len(quiet.single)
