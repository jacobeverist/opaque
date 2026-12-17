"""Contact methods on a target-end record (``darkmapper.robots.arm.contacts.end_contacts``)."""

import numpy as np

from darkmapper.perception.local_maps import UNKNOWN, Grid
from darkmapper.robots.arm import contacts as C
from darkmapper.sim.mujoco_arm import ArmParams

GRID = Grid(0.05, 3.0)
OCC = GRID.blank(UNKNOWN)  # nothing swept: every point is outside the free space


def free(pts: np.ndarray) -> np.ndarray:
    return C.outside_free(pts, OCC, GRID)


def _event(params: ArmParams, link: int, s: float, force: float) -> tuple[dict, np.ndarray]:
    """An end record of the front arm, bent, with one wall contact at ``s`` m along the left
    side of ``link``: the effort reading is minus the torque the contact applies, and the mount
    force reading (base frame) is the wall force on the arm."""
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
    # root frame to base frame: both components change sign
    mount = np.concatenate([force * nrm, np.zeros(2)])
    return {"outcome": "contact", "angles": angles, "efforts": efforts, "mount_force": mount}, p


def test_end_contacts_detects_isolates_and_places_one_contact() -> None:
    params = ArmParams()
    ev, p = _event(params, 3, 0.08, 2.0)
    ev.pop("mount_force")
    out = C.end_contacts(ev, True, params, C.ContactParams(), free)
    assert out.detected and out.link == 3
    assert len(out.single) and np.linalg.norm(out.single - p, axis=1).min() < 0.01
    assert len(out.wall) and not len(out.pair) and not out.with_force
    quiet = C.end_contacts(_event(params, 3, 0.08, 0.1)[0], True, params, C.ContactParams(), free)
    assert not quiet.detected and quiet.link is None and not len(quiet.single)


def test_mount_force_places_a_link0_contact_the_torques_cannot() -> None:
    """One loaded joint gives one torque for two unknowns: the torques leave the whole of link 0;
    the mount force's two rows place it."""
    params = ArmParams(num_links=2, link_length=0.45, link_width=0.05)
    ev, p = _event(params, 0, 0.3, 3.0)
    alone = dict(ev, mount_force=None)
    without = C.end_contacts(alone, True, params, C.ContactParams(), free)
    spread = np.ptp(without.single, axis=0).max()
    assert without.link == 0 and spread > 0.3
    out = C.end_contacts(ev, True, params, C.ContactParams(), free)
    assert out.with_force and len(out.single)
    d = np.linalg.norm(out.single - p, axis=1)
    assert d.min() < 0.01 and d.max() < 0.05
