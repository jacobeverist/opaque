"""The base + two-arm robot as a ``darkmapper.robot.Robot``: a sweep of an arm is an
observation, a drive of ``STEP`` metres a move. ``darkmapper.explore`` runs the exploration.

``frames`` runs the control up to each simulator step, steps the simulator and yields the joint
errors; ``darkmapper.cli.run`` iterates it. The behaviors only set commands and read sensors.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Generator, Iterator
from typing import Any

import numpy as np

from darkmapper.explore import explore
from darkmapper.geometry.pose import Pose
from darkmapper.robot import GroundTruth, MoveResult, Observation
from darkmapper.robots.arm import contacts, skills
from darkmapper.robots.arm.behaviors import fan
from darkmapper.robots.arm.body import ArmBody, ArmGroundTruth
from darkmapper.robots.arm.io import ArmIO, SimArm
from darkmapper.robots.arm.probes import KINDS, choose
from darkmapper.skills import Outcome, run

logger = logging.getLogger(__name__)

STEP = 0.3  # m of travel between stops


def point_along(path: np.ndarray, start: np.ndarray, dist: float) -> tuple[np.ndarray, float]:
    """The point ``dist`` along ``path`` from its point nearest ``start``, toward the path's
    end, and the path heading there. Past the end it continues along the last segment: the end
    of an arm map path is the edge of what the arm has swept, not of the tube."""
    i = int(np.argmin(np.hypot(*(path - start).T)))
    left = dist
    for j in range(i, len(path) - 1):
        seg = path[j + 1] - path[j]
        n = float(np.hypot(*seg))
        if n > 0 and left <= n:
            return path[j] + seg * (left / n), math.atan2(seg[1], seg[0])
        left -= n
    seg = path[-1] - path[max(len(path) - 2, 0)]
    a = math.atan2(seg[1], seg[0])
    return path[-1] + max(left, 0.0) * np.array([math.cos(a), math.sin(a)]), a


def observe(
    arm: ArmIO,
    body: ArmBody,
    truth: GroundTruth,
    face: bool,
    travel_dir: bool,
    probes: list[str] | None = None,
    cp: contacts.ContactParams | None = None,
    ends: list[dict[str, Any]] | None = None,
) -> Generator[None, None, Observation]:
    """Sweep the front (``face`` True) or back arm, one frame per yield. Returns the
    ``Observation``: the state at the start, a footprint every few frames and one at the end,
    the tip at each contact and a record per target end (``Observation.events``, with the mount
    force reading when the robot has the sensor). With ``probes`` (``probes.KINDS``), a target
    end whose contact answer (``contacts.end_contacts`` with ``cp``, M4 on the footprints
    sampled so far) is wide runs the probe ``probes.choose`` picks before the next target; its
    result is the record's ``probe``. ``ends`` gets an entry per target end as it happens (for
    ``darkmapper.viz``): ``ev`` (the record), ``face``, ``root`` (the estimated root pose then)
    and ``free`` (M4 on the footprints sampled so far)."""
    zero = [0.0, 0.0, 0.0]
    obs = Observation(
        face=face,
        travel_dir=travel_dir,
        est_pose=body.est_root_pose(),
        posture=body.posture(zero),
        corrected_posture=body.axis_posture(zero),
        odom_pose=body.odometry_root(),
        gnd_pose=truth.root_pose(),
    )

    n = arm.params.num_links

    start = body.odometry_root()
    swept: list[np.ndarray] = []  # footprint quads placed by odometry in the sweep's start frame

    def moved() -> list[float]:
        """The root pose now in the sweep's start root frame, by odometry."""
        return list(Pose(start).global_pose_to_local(body.odometry_root()))

    def sample() -> None:
        obs.footprints.append((body.footprint(zero), body.footprint(zero, face)))
        if probes and cp is not None:
            swept.extend(pc.quad for pc in body.footprint(moved()))

    def contact() -> None:
        obs.contacts.append(body.tip(face))

    home = arm.odometry()  # the base pose probes return to

    def free(pts: np.ndarray) -> np.ndarray:
        """M4 for root-frame points of the current pose. Each footprint is placed by the
        odometry of its frame, as in the study (CONTACT_METHODS.md, "M4 on exact footprints
        placed by odometry"): the base turns up to 0.02 rad during a sweep, which moves a
        footprint at full reach by more than the margin, so a footprint drawn at the current pose
        covers wall contacts."""
        if len(pts) == 0:
            return np.zeros(0, bool)
        here = Pose(moved()).local_points_to_global(np.asarray(pts, float).tolist())
        return contacts.outside_swept(np.asarray(here), swept, cp.m4_margin if cp else 0.01)

    def end(outcome: Outcome) -> Iterator[None] | None:
        ev = dict(
            time=arm.time,
            outcome=outcome.value,
            angles=arm.arm_angles().copy(),
            targets=arm.arm_targets().copy(),
            efforts=arm.arm_efforts().copy(),
        )
        mount = arm.mount_force()
        if mount is not None:
            ev["mount_force"] = mount
        obs.events.append(ev)
        if ends is not None:
            ends.append(dict(ev=ev, face=face, root=body.est_root_pose(), free=free))
        if not probes or cp is None:
            return None
        e = contacts.end_contacts(ev, face, arm.params, cp, free)
        kind = choose(e, probes)
        if kind is None:
            return None
        return run(skills.probe(arm, kind, ev, e, cp, free, home))

    skill = skills.sweep(
        arm,
        fan(face, num_links=n),
        sample,
        contact,
        name="sweep front" if face else "sweep back",
        on_end=end,
    )
    yield from run(skill)
    logger.debug("sweep %s: targets %s", "front" if face else "back", dict(skill.motion.ends))
    sample()
    return obs


class ArmNavigator:
    """``darkmapper.robot.Robot`` for the base + two-arm robot. ``arm_cfg`` is its
    ``ArmConfig`` (default ``cfg.arm``; ``cfg.longarm`` for the long-link robot)."""

    def __init__(self, arm: SimArm, walls: list, cfg: Any, arm_cfg: Any = None):
        self.arm = arm
        self.sim = arm  # the MuJoCo model the viewer and recorder show
        self.camera_body = 0  # the base
        self.body = ArmBody(arm)
        self.truth = ArmGroundTruth(arm, self.body, walls)
        self.cfg = cfg
        self.arm_cfg = cfg.arm if arm_cfg is None else arm_cfg
        self.faces = list(self.arm_cfg.faces)
        self.probes = list(self.arm_cfg.probes)
        unknown = set(self.probes) - set(KINDS)
        if unknown:
            raise ValueError(f"arm.probes {sorted(unknown)}: each one of {KINDS}")
        self.contact_params = contacts.contact_params(self.arm_cfg)
        self.ends: list[dict[str, Any]] = []  # every sweep target end (``observe``)
        self.mapGraph: Any = None
        self.tree: Any = None

    def frames(self) -> Iterator[np.ndarray]:
        """One simulator step per item: the control up to the step, the step, then the joint
        errors. Ends with ``RunFinished``."""
        for _ in explore(self, self.cfg):
            self.arm.step()
            yield self.arm.arm_errors()

    def start(self) -> Iterator[None]:
        """The odometry starts at zero; nothing to settle."""
        yield from ()

    def observe(self, face: bool, travel_dir: bool) -> Generator[None, None, Observation]:
        return (
            yield from observe(
                self.arm,
                self.body,
                self.truth,
                face,
                travel_dir,
                self.probes,
                self.contact_params,
                self.ends,
            )
        )

    def reset_pose(self, pose: list[float]) -> None:
        self.body.reset_pose(pose)

    def move_along(self, path: list | None, dest: list | None) -> Generator[None, None, MoveResult]:
        """Drive ``STEP`` metres ahead (``path`` None), or ``STEP`` metres along ``path`` toward
        ``dest``, facing along the path or against it, whichever is the smaller turn. Blocked
        when the base stalls."""
        x, y, yaw = self.body.est_base_pose()
        if path is None or dest is None:
            goal = (x + STEP * math.cos(yaw), y + STEP * math.sin(yaw))
            drive = skills.drive_to(self.arm, goal, self.body.est_base_pose)
        else:
            pts = np.asarray(path, dtype=float)[:, :2]
            if np.hypot(*(pts[0] - dest[:2])) < np.hypot(*(pts[-1] - dest[:2])):
                pts = pts[::-1]  # walk toward the destination
            point, tangent = point_along(pts, np.array([x, y]), STEP)
            back = (tangent + math.pi + math.pi) % (2 * math.pi) - math.pi
            heading = min(
                (tangent, back), key=lambda h: abs((h - yaw + math.pi) % (2 * math.pi) - math.pi)
            )
            goal = (float(point[0]), float(point[1]))
            drive = skills.drive_to(self.arm, goal, self.body.est_base_pose, heading=heading)
        yield from run(drive)
        assert drive.outcome is not None
        logger.info("drive to %s: %s", goal, drive.outcome.value)
        return MoveResult(blocked=drive.outcome is not Outcome.REACHED, travel_dir=True)
