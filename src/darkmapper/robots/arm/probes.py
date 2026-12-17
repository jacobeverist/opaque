"""Probes after a sweep target end whose contact answer is wide: a second configuration that
narrows it, ported from ``tools/analysis/contact_methods/probe.py`` (``--mode dispatch`` and
``--mode geometric``; CONTACT_METHODS.md, "The toy's probes in the simulator" and "Link first,
then a localization sub-task per link"). Opt-in: ``[arm] probes``.

- ``shift`` (T4): a single-contact answer on link 0, which one loaded joint cannot place. Joint
  0 backs off RELEASE rad, the base moves SHIFT m away from the wall by odometry, joint 0 is
  commanded RETOUCH rad past its end angle to touch again, then both return. The link touches
  the same wall point from both base poses (Lee & Park, "An active sensing strategy for contact
  location without tactile sensors using robot geometry and kinematics", Autonomous Robots 36,
  2014), so an end candidate is kept when the probe configuration has a candidate within MATCH
  of it, in the end's root frame by odometry.
- ``bend`` (T3): a single-contact answer on link 1 or beyond near a straight posture, where the
  loaded joints' torques are nearly proportional. The contacted link's joint is commanded BEND
  rad into the contact; a candidate is kept at the same wall point or the same link surface
  sample (a link corner sliding on a flat wall).
- ``pair_shift``: a two-contact answer with fewer than 4 loaded joints. With the arm held, the
  base moves SHIFT m sideways, the ended target touches again, and an end pair is kept when the
  same two surface samples form a kept pair at the probe and each still lies on its wall line.
  Pang, Umenberger & Tedrake (ICRA 2021) use such active tests to remove hypotheses.

A probe is not used when it moves no joint (a joint at its torque limit) or when it loads a joint
beyond the contacted link, or changes M1 (another link touched): the robot sees that in its
torques. In the study the shift kept the contact in every event on the ideal long-link plant and
in 0.53 of them on the PID plant, the bend in few events, and the pair shift lost one of the two
contacts in 0.12 (ideal) to 0.36 (PID) of events; a mount force sensor (``contacts.place``)
places link-0 contacts and pairs without moving.
"""

from __future__ import annotations

from collections.abc import Callable, Generator
from typing import Any

import numpy as np

from darkmapper.robots.arm import contacts as C
from darkmapper.robots.arm.detectors import frames_at
from darkmapper.robots.arm.io import ArmIO
from darkmapper.skills import Outcome

KINDS = ("shift", "bend", "pair_shift")
EXTENT_MIN = 0.05  # m: an answer wider than this is probed
BEND = 0.2  # T3: rad the contacted link's joint is commanded into the contact
RELEASE = 0.15  # T4: rad joint 0 backs off the wall before the base moves
SHIFT = 0.05  # m the base moves
BASE_SPEED = 0.1  # m/s
RETOUCH = 0.4  # T4: rad joint 0 is commanded past its end angle toward the wall
MATCH, MATCH_ANGLE = 0.015, 0.15  # same wall point (m); same wall line (m, rad)
PAIR_SHIFT_DIR = np.array([0.0, -1.0])  # base frame, for the front arm: sideways
RETURN_TOL = 0.0005  # m: the base is back at the end pose
SETTLE_FRAMES = 90  # at most, per motion, at 60 Hz
SETTLE_SPEED = 0.12  # rad/s: the swept arm's joints are still below this (D1's rest speed)


def choose(e: C.EndContacts, enabled: list[str]) -> str | None:
    """The probe for an end (``contacts.end_contacts``), or None: its answer is narrow, M1
    found no link, the mount force placed it (``contacts.place``: the probes refit the torques
    alone, which on two loaded joints widens the force's answer), or the probe it needs is not
    ``enabled``."""
    if e.link is None or e.with_force:
        return None
    single = len(e.single) > 0
    cands = e.single if single else e.pair
    if len(cands) < 2 or np.ptp(cands, axis=0).max() <= EXTENT_MIN:
        return None
    if single:
        kind = "shift" if e.link == 0 else "bend"
    elif e.link + 1 < 4:
        kind = "pair_shift"
    else:
        return None
    return kind if kind in enabled else None


def change(odom: np.ndarray, end_odom: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(R, t) taking the root frame at odometry ``odom`` to the root frame at ``end_odom``
    (root yaw = base yaw + pi)."""

    def rot(a: float) -> np.ndarray:
        return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])

    a0, a1 = odom[2] + np.pi, end_odom[2] + np.pi
    return rot(a1).T @ rot(a0), rot(a1).T @ (np.asarray(odom[:2]) - np.asarray(end_odom[:2]))


def normals(joints: list, params: Any) -> np.ndarray:
    """Outward normals of ``contacts.surface``'s samples, in the order the fits return them."""
    return np.vstack([n for _, _, n in C.surface(joints, params.link_length, params.link_width)])


def pair_keep(pair: tuple, keep: float, floor: float, free: np.ndarray) -> np.ndarray:
    """Kept pairs of a configuration as a boolean (m, m) matrix: ``pair_candidates``' rule,
    with both samples in ``free``."""
    _, _, res, valid = pair
    valid = valid & free[:, None] & free[None, :]
    if not valid.any():
        return valid
    return valid & (res <= res[valid].min() + keep) & (res <= floor)


def pair_on_lines(P, N, E, Q, NQ, B) -> np.ndarray:
    """End pairs E kept when the same two surface samples form a kept probe pair B and each
    sample, in the end frame (Q, NQ), still lies on the wall line through its end position with
    its end normal (P, N): a link corner pressing a flat wall."""
    on = (np.abs(((Q - P) * N).sum(1)) < MATCH) & ((NQ * N).sum(1) > np.cos(MATCH_ANGLE))
    return E & B & on[:, None] & on[None, :]


def _settle(arm: ArmIO, sl: slice, frames: int) -> Generator[None, None, None]:
    """Step until the swept arm's joints are still for 5 frames, or ``frames`` pass."""
    q_prev, still = arm.arm_angles(), 0
    for _ in range(frames):
        yield
        q = arm.arm_angles()
        speed = np.abs((q - q_prev)[sl]).max() / arm.dt
        q_prev = q
        still = still + 1 if speed < SETTLE_SPEED else 0
        if still >= 5:
            return


def _move_base(
    arm: ArmIO, direction: np.ndarray, sl: slice, frames: int
) -> Generator[None, None, None]:
    """Drive the base SHIFT m along ``direction`` (unit, base frame) by odometry, stop and let
    the arm settle."""
    start = arm.odometry()[:2]
    arm.set_base_velocity(BASE_SPEED * direction[0], BASE_SPEED * direction[1], 0.0)
    for _ in range(4 * frames):
        if np.linalg.norm(arm.odometry()[:2] - start) >= SHIFT:
            break
        yield
    arm.set_base_velocity(0.0, 0.0, 0.0)
    yield from _settle(arm, sl, frames)


def _return_base(
    arm: ArmIO, goal: np.ndarray, sl: slice, frames: int
) -> Generator[None, None, None]:
    """Drive the base back to odometry position ``goal`` (x, y), within RETURN_TOL, slowing over
    the last 2 cm, then let the arm settle. The goal is the sweep's start, the pose the base held
    before the probe: a zero base command holds the pose where the base stopped, and the arm
    pressing a wall pushes the base a little off it, so returning to the pose at the target's
    end would hold the base there and move every later target of the sweep by that push. Driving
    back the same distance instead also leaves up to a centimetre, from the arm dragging."""
    for _ in range(4 * frames):
        x, y, yaw = arm.odometry()
        dx, dy = goal[0] - x, goal[1] - y
        dist = float(np.hypot(dx, dy))
        if dist < RETURN_TOL:
            break
        speed = BASE_SPEED * min(1.0, dist / 0.02) / dist
        c, s = np.cos(yaw), np.sin(yaw)  # world to base frame
        arm.set_base_velocity(speed * (c * dx + s * dy), speed * (-s * dx + c * dy), 0.0)
        yield
    arm.set_base_velocity(0.0, 0.0, 0.0)
    yield from _settle(arm, sl, frames)


def probe(
    arm: ArmIO,
    kind: str,
    ev: dict[str, Any],
    e: C.EndContacts,
    cp: C.ContactParams,
    free: Callable[[np.ndarray], np.ndarray],
    home: np.ndarray,
) -> Generator[None, None, Outcome]:
    """Run probe ``kind`` from the end ``ev`` (its record) with answer ``e``, one control step
    per yield, and add the result to the record as ``ev["probe"]``. A probe that moves the base
    drives it back to ``home``, the odometry at the sweep's start. The result: ``kind``, ``used`` (the
    probe configuration was used), ``points`` (the narrowed candidates in the end's root frame,
    None when not used), ``angles`` and ``rel`` (the probe configuration's joint angles and its
    root pose in the end's root frame) and ``frames``."""
    p = arm.params
    n = p.num_links
    face = e.face
    sl = slice(0, n) if face else slice(n, 2 * n)
    j0 = sl.start
    length, width = p.link_length, p.link_width
    keep, top = cp.m2_keep, C.floor(p, cp)
    frames = frames_at(SETTLE_FRAMES, arm.dt)
    q_end = np.asarray(ev["angles"], float)
    end_odom = arm.odometry()
    t0 = e.torque
    k = e.link if e.link is not None else 0
    press = -np.sign(t0[k])  # the servo pushes against the external torque
    count = [0]

    def steps(gen: Generator[None, None, None]) -> Generator[None, None, None]:
        for _ in gen:
            count[0] += 1
            yield

    def configuration() -> tuple[np.ndarray, np.ndarray, list, np.ndarray, np.ndarray]:
        qk = arm.arm_angles()
        R, t = change(arm.odometry(), end_odom)
        return qk, -arm.arm_efforts()[sl], C.links(C.arm_geometry(p), qk, face), R, t

    result: dict[str, Any] = dict(kind=kind, used=False, points=None)
    if kind in ("shift", "bend"):
        pts, lks, res, lam = C.fit_contact(t0, e.joints, length, width)
        res = np.where(free(pts), res, np.inf)
        m0 = (res <= res.min() + keep) & (res <= top) & (lam >= cp.m2_force)
        if not m0.any():  # M4 left no candidate of the torques' own fit
            return Outcome.DONE
        cmd = q_end.copy()
        away = np.zeros(2)
        if kind == "bend":
            cmd[j0 + k] += press * BEND
            arm.set_arm_targets(cmd.tolist())
            yield from steps(_settle(arm, sl, frames))
        else:
            nbar = normals(e.joints, p)[m0].mean(0)  # toward the wall, root frame
            away = nbar / np.linalg.norm(nbar)  # away from it in the base frame (root turned by pi)
            cmd[j0] -= press * RELEASE
            arm.set_arm_targets(cmd.tolist())
            yield from steps(_settle(arm, sl, frames))
            yield from steps(_move_base(arm, away, sl, frames))
            cmd[j0] = q_end[j0] + press * RETOUCH
            arm.set_arm_targets(cmd.tolist())
            yield from steps(_settle(arm, sl, frames))
        qk, tk, jk, R, t = configuration()
        moved = kind == "shift" or np.abs(qk[sl] - q_end[sl]).max() >= 0.01
        new = (C.residual_link(tk, cp.d1_torque) or 0) > k
        if moved and not new and np.abs(tk).max() > cp.d1_torque:
            s = C.fit_contact(tk, jk, length, width)
            mk = (s[2] <= s[2].min() + keep) & (s[2] <= top) & (s[3] >= cp.m2_force)
            Q = s[0][mk] @ R.T + t
            hit = np.zeros(len(pts), bool)
            if len(Q):
                hit = (np.linalg.norm(pts[:, None] - Q[None], axis=2) < MATCH).any(1)
            if kind == "bend":
                hit |= mk  # the same link surface sample: a corner sliding on a flat wall
            result.update(used=True, points=pts[m0 & hit])
        result.update(new_contact=bool(new))
        if kind == "shift":
            cmd[j0] = q_end[j0] - press * RELEASE
            arm.set_arm_targets(cmd.tolist())
            yield from steps(_settle(arm, sl, frames))
            yield from steps(_return_base(arm, home, sl, frames))
    else:  # pair_shift
        pair = C.pair_residuals(t0, e.joints, length, width, cp.m2_force)
        P = pair[0]
        E0 = pair_keep(pair, keep, top, free(P))
        away = PAIR_SHIFT_DIR * (1.0 if face else -1.0)
        arm.set_arm_targets(q_end.tolist())
        yield from steps(_move_base(arm, away, sl, frames))
        arm.set_arm_targets(np.asarray(ev["targets"], float).tolist())
        yield from steps(_settle(arm, sl, frames))
        qk, tk, jk, R, t = configuration()
        same = C.residual_link(tk, cp.m1_torque) == e.link
        if same:
            prk = C.pair_residuals(tk, jk, length, width, cp.m2_force)
            Bk = pair_keep(prk, keep, top, np.ones(len(prk[0]), bool))
            E1 = pair_on_lines(
                P, normals(e.joints, p), E0, prk[0] @ R.T + t, normals(jk, p) @ R.T, Bk | Bk.T
            )
            i, j = np.nonzero(E1)
            result.update(used=True, points=P[np.unique(np.concatenate([i, j]))])
        result.update(new_contact=not same)
        arm.set_arm_targets(q_end.tolist())
        yield from steps(_settle(arm, sl, frames))
        yield from steps(_return_base(arm, home, sl, frames))
    if result["used"] and len(result["points"]) == 0:
        # the probe kept none of the candidates: the end's own answer stands
        result.update(used=False, points=None)
    result.update(angles=qk, rel=[float(t[0]), float(t[1]), float(np.arctan2(R[1, 0], R[0, 0]))])
    result["frames"] = count[0]
    ev["probe"] = result
    return Outcome.DONE
