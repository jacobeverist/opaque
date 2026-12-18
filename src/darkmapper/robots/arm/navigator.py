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

from darkmapper import fallbacks
from darkmapper.evidence import Evidence
from darkmapper.explore import explore
from darkmapper.geometry.pose import Pose
from darkmapper.robot import MoveResult, Observation
from darkmapper.robots.arm import contacts, skills
from darkmapper.robots.arm.behaviors import fan
from darkmapper.robots.arm.body import ArmBody, ArmGroundTruth
from darkmapper.robots.arm.io import ArmIO, ArmTruth, SimArm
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
    truth: ArmGroundTruth,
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
    result is the record's ``probe``. With ``cp``, every end is analysed once
    (``contacts.end_contacts``), and ``Observation.evidence`` gets the methods' points and an end
    row per target end, in the node frame by odometry, when the sweep ends. ``ends`` gets an
    entry per target end as it happens (for ``darkmapper.viz``): ``ev`` (the record), ``end``
    (its ``EndContacts``, None without ``cp``), ``face``, ``root`` (the estimated root pose then)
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
    out = obs.evidence
    out.add_sweep(obs)
    gt = obs.truth  # the same rows from the simulator, for evaluation (``evidence.Truth``)
    sim: ArmTruth = truth.arm
    gt.add("sweeps", root_world=truth.root_pose())

    def true_state(table: str) -> int:
        """Add a ``samples`` or ``ends`` row of the true state and its wall contacts."""
        links = sim.link_poses()
        contacts_now = sim.wall_contacts()
        touching = np.zeros(len(links), bool)
        touching[[int(k) for k in contacts_now[:, 0] if k >= 0]] = True
        k = gt.add(
            table, sweep=0, root_world=truth.root_pose(), links_world=links, touching=touching
        )
        ref = np.full(len(contacts_now), k)
        none = np.full(len(contacts_now), -1)
        gt.add_rows(
            "contacts",
            len(contacts_now),
            xy_world=contacts_now[:, 1:],
            link=contacts_now[:, 0].astype(int),
            sample=ref if table == "samples" else none,
            end=ref if table == "ends" else none,
        )
        return k

    start = body.odometry_root()
    # footprint quads placed by odometry in the sweep's start frame, for M4 at every end
    swept = contacts.SweptIndex(cp.m4_margin if cp else 0.01)

    def moved() -> list[float]:
        """The root pose now in the sweep's start root frame, by odometry."""
        return list(Pose(start).global_pose_to_local(body.odometry_root()))

    def sample() -> None:
        obs.footprints.append((body.footprint(zero), body.footprint(zero, face)))
        rel = moved()
        pieces = body.footprint(rel)
        quads = np.array([pc.quad for pc in pieces], float)
        swept.add(quads)
        out.add_sample(pieces, time=arm.time, root_node=rel, **readings(arm))
        k = true_state("samples")
        true_quads = [pc.quad for pc in truth.footprint()]
        gt.add_rows(
            "footprints",
            len(true_quads),
            sample=np.full(len(true_quads), k),
            quad_world=true_quads,
        )

    def contact() -> None:
        tip = body.tip(face)
        obs.contacts.append(tip)
        out.add_points("m0", _place(moved(), [tip[1:]]))

    home = arm.odometry()  # the base pose probes return to
    # record, answer (None without ``cp``), root pose in the sweep's start frame
    analysed: list[tuple[dict, contacts.EndContacts | None, list[float]]] = []

    def free(pts: np.ndarray) -> np.ndarray:
        """M4 for root-frame points of the current pose. Each footprint is placed by the
        odometry of its frame, as in the study (CONTACT_METHODS.md, "M4 on exact footprints
        placed by odometry"): the base turns up to 0.02 rad during a sweep, which moves a
        footprint at full reach by more than the margin, so a footprint drawn at the current pose
        covers wall contacts."""
        if len(pts) == 0:
            return np.zeros(0, bool)
        here = Pose(moved()).local_points_to_global(np.asarray(pts, float).tolist())
        return swept.outside(np.asarray(here))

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
        true_state("ends")  # the same order as the evidence's ends rows (``_record``)
        e = None if cp is None else contacts.end_contacts(ev, face, arm.params, cp, free)
        analysed.append((ev, e, moved()))
        if ends is not None:
            ends.append(dict(ev=ev, end=e, face=face, root=body.est_root_pose(), free=free))
        if not probes or e is None:
            return None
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
    for ev, e, rel in analysed:  # after the sweep, so each end's probe has finished
        _record(out, ev, face, e, rel)
    return obs


def _place(pose: list[float], pts: Any) -> np.ndarray:
    """Points (n, 2) of the frame at ``pose`` in the frame ``pose`` is given in."""
    x, y, a = pose
    c, s = np.cos(a), np.sin(a)
    p = np.asarray(pts, float).reshape(-1, 2)
    return np.column_stack([x + c * p[:, 0] - s * p[:, 1], y + s * p[:, 0] + c * p[:, 1]])


def readings(arm: ArmIO) -> dict[str, Any]:
    """The joint and force readings for an ``evidence`` row."""
    return dict(
        angles=arm.arm_angles(),
        targets=arm.arm_targets(),
        efforts=arm.arm_efforts(),
        mount_force_base=arm.mount_force(),
    )


def _record(
    out: Evidence, ev: dict, face: bool, e: contacts.EndContacts | None, rel: list[float]
) -> None:
    """Add a target end, its readings and its methods' points, placed from the end's root frame
    (at ``rel`` in the sweep's start frame, the node frame) into the node frame. The
    candidates of the end's own fit go to the torque methods (``m2``, ``m2p``) or, when the
    mount force was used, to the force methods (``m2_force``, ``m2p_force``)."""
    pr = ev.get("probe") or {}
    row: dict[str, Any] = dict(
        sweep=0,
        time=ev["time"],
        face=face,
        outcome=ev["outcome"],
        root_node=rel,
        angles=ev["angles"],
        targets=ev["targets"],
        efforts=ev["efforts"],
        mount_force_base=ev.get("mount_force"),
        probe=pr.get("kind", ""),
        probe_used=bool(pr.get("used", False)),
        probe_frames=pr.get("frames", 0),
        probe_angles=pr.get("angles"),
        probe_root_end=pr.get("rel"),
    )
    if e is not None:
        row |= dict(
            torque=e.torque,
            detected=e.detected,
            link=-1 if e.link is None else e.link,
            force_end=e.force,
            with_force=e.with_force,
        )
    k = out.add("ends", **row)
    if e is None:
        return
    fit = "_force" if e.with_force else ""
    for method, pts in (
        ("m1_wall", e.wall),
        (f"m2{fit}", e.single),
        (f"m2p{fit}", e.pair),
        ("m4_dropped", e.dropped),
    ):
        out.add_points(method, _place(rel, pts), k)
    if pr.get("used") and pr.get("points") is not None:
        out.add_points(f"probe_{pr['kind']}", _place(rel, pr["points"]), k)


MOVED_SHIFT = 0.01  # m; a stop that moved the base further is recorded (base_moved_in_stop)
MOVED_TURN = 0.02  # rad; or turned it more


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
        self.cortex: Any = None
        self.tree: Any = None
        self._sweeps = 0  # sweeps so far; a stop is len(faces) of them
        self._stop_odom = [0.0, 0.0, 0.0]  # odometry root pose at the stop's first sweep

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
        if self._sweeps % len(self.faces) == 0:
            self._stop_odom = self.body.odometry_root()
        self._sweeps += 1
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
        """Make the estimate ``pose``, the map's pose of the stop, moved by the odometry since
        the stop's first sweep: an arm braced against walls can push or turn the force-limited
        base during a sweep (1.1 rad in one sweep of an 80-pose short_junction run)."""
        moved = Pose(self._stop_odom).global_pose_to_local(self.body.odometry_root())
        if math.hypot(moved[0], moved[1]) > MOVED_SHIFT or abs(moved[2]) > MOVED_TURN:
            # the mapper places every sweep of the stop at the first sweep's pose
            detail = f"moved {math.hypot(moved[0], moved[1]):.3f} m, turned {moved[2]:.3f} rad"
            fallbacks.event("base_moved_in_stop", detail=detail)
        self.body.reset_pose(Pose(pose).local_offset_to_global(moved))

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
