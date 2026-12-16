"""Active probing of detected contacts (stage B of the servo/probing plan).

After each target end that D1 declares a contact and no single contact explains, the arm is
commanded to a few small offsets from its measured angles, then the sweep continues. The contact fit (M2, Popov et al.
2021, eq. 4) and the two-contact fit (M2p) are combined over the configurations that still
touch: with a wall that does not move, a contact keeps its point on the link while the arm moves
a little (Lee & Park, "An active sensing strategy for contact location without tactile sensors
using robot geometry and kinematics", Autonomous Robots 36, 2014), so each link surface sample
(``methods.surface``, same order in every configuration) keeps its identity, and its residual
is the RMS over the configurations. Pang, Umenberger & Tedrake (ICRA 2021) use active tests the
same way to remove hypotheses, and assume no new contacts during the test; probes that make one
are counted (truth, evaluation only).

``--mode geometric`` runs instead the two probes of ``toy_probe.py`` on single-contact answers
wider than EXTENT_MIN: the loaded link is the last joint whose torque exceeds D1 (M1); a contact
on link 1 or beyond gets T3, its joint commanded BEND rad into the contact; a contact on link 0
gets T4, joint 0 backed off, the base moved SHIFT m away from the wall by odometry, joint 0
commanded past its end angle to re-touch, then both returned. An end candidate is kept when the
probe configuration has a candidate at the same wall point (end frame, by odometry), for T3 also
at the same link surface sample; a probe that does not move a joint, or that loads a joint
beyond the contacted link (a new contact), is not used.

The torque is the effort reading (``arm_efforts``, the M2e track), so the script runs on any
plant, including the PID servo with its current reading. Inference reads only the robot's own
sensors; truth (contact points and links) is read after inference, to score.

    .venv/bin/python tools/analysis/contact_methods/probe.py --robot longarm \\
        --cases tools/analysis/contact_methods/cases_geometry.json --calibrate RUN_DIR --out OUT
"""

from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path

import mujoco
import numpy as np

import evaluate as E
import methods as M
import record as R
from contact_localization import SensorOnly, inverse, read_contacts

from darkmapper import config
from darkmapper.config import RunConfig
from darkmapper.robots.arm import make_arm
from darkmapper.robots.arm.behaviors import Sweep, fan
from darkmapper.robots.arm.detectors import frames_at

HERE = Path(__file__).resolve().parent
PROBES = ((0, 0.1), (0, -0.1), (-1, 0.1), (-1, -0.1))  # (joint of the swept arm, offset rad) from the target
SETTLE_FRAMES = 90  # per probe, at 60 Hz
# geometric mode (toy_probe.py cases T3 and T4)
PAIR_SAME_SAMPLE = False
PAIR_SHIFT_DIR = np.array([0.0, -1.0])  # pair_shift: base-frame direction for the front arm (sideways: along the tube is a symmetry of flat walls)
PAIR_MODEL = "lines"  # pair_shift: "lines" (corner on a flat wall) or "points" (fixed wall points)  # pair_shift: a contact may also keep its link surface sample
M1_TORQUE = 0.05  # dispatch: M1 threshold (N m), link_isolation.py's choice on dev
EXTENT_MIN = 0.05  # a single-contact answer wider than this (m) is probed
BEND = 0.2  # T3: rad the contacted link's joint is commanded into the contact
RELEASE = 0.15  # T4: rad joint 0 backs off the wall before the base moves
SHIFT = 0.05  # T4: m the base moves away from the wall
BASE_SPEED = 0.1  # T4: m/s
RETOUCH = 0.4  # T4: rad joint 0 is commanded past its end angle toward the wall
MATCH, MATCH_ANGLE = 0.015, 0.15  # same wall point (m), or same wall line (m, rad)
LINE_MATCH = False  # also accept the same wall line (--line-match)
COVER, FALSE = E.COVER, E.FALSE


def static_torque(effort, vel, damping):
    """External torque from the effort reading at rest (``methods.servo_torque`` effort track)."""
    return -(effort - damping * vel)


def settle(sim, sl, speed: float, frames: int) -> tuple[int, np.ndarray, np.ndarray]:
    """Step until the swept arm's joints stop (all speeds under ``speed`` for 5 frames) or
    ``frames`` pass; returns (frames, angles, effort)."""
    q_prev = sim.arm_angles()
    still = 0
    for f in range(1, frames + 1):
        sim.step()
        q = sim.arm_angles()
        v = (q - q_prev) / sim.dt
        q_prev = q
        still = still + 1 if np.abs(v[sl]).max() < speed else 0
        if still >= 5:
            break
    return f, q, sim.arm_efforts()


def fits(tau, joints, p, keep, floor, force):
    single = M.fit_contact(tau, joints, p.link_length, p.link_width)
    pair = M.pair_residuals(tau, joints, p.link_length, p.link_width, force)
    return single, pair


def link_rects(joints, length, width):
    """(origin, direction, normal) of each link rectangle."""
    out = []
    for x, y, h in joints:
        d = np.array([np.cos(h), np.sin(h)])
        out.append((np.array([x, y]), d, np.array([-d[1], d[0]])))
    return out


def change(odom, end_odom):
    """(R, t) taking the root frame at ``odom`` to the root frame at ``end_odom`` (root yaw =
    base yaw + pi), by odometry."""
    def rot(a):
        return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    a0, a1 = odom[2] + np.pi, end_odom[2] + np.pi
    return rot(a1).T @ rot(a0), rot(a1).T @ (np.asarray(odom[:2]) - np.asarray(end_odom[:2]))


def placed(rects, odom, end_odom):
    """Rectangles in the root frame at ``odom`` re-expressed in the root frame at ``end_odom``."""
    R, t = change(odom, end_odom)
    return [(R @ o + t, R @ d, R @ n) for o, d, n in rects]


def normals(joints, p):
    """Outward normals of ``methods.surface``'s samples, in the order ``fit_contact`` returns."""
    return np.vstack([n for _, _, n in M.surface(joints, p.link_length, p.link_width)])


def matched(P, N, Q, NQ):
    """End candidates (points P, normals N) that a probe configuration's candidates (Q, NQ, in
    the end frame) explain: the same wall point (a link side on a wall corner, the contact of
    toy_probe.py) or the same wall line (a link corner sliding on a flat wall)."""
    if not len(Q):
        return np.zeros(len(P), bool)
    d = P[:, None] - Q[None]
    point = np.linalg.norm(d, axis=2) < MATCH
    if not LINE_MATCH:
        return point.any(1)
    line = (np.abs(np.einsum("ijk,ik->ij", d, N)) < MATCH) & (N @ NQ.T > np.cos(MATCH_ANGLE))
    return (point | line).any(1)


def move_base(sim, sensor, direction, dist, sl, speed, frames):
    """Drive the base ``dist`` m along ``direction`` (unit, base frame) by odometry, stop and
    let the arm settle; returns frames used."""
    o0 = sim.odometry()[:2]
    sensor.set_base_velocity(BASE_SPEED * direction[0], BASE_SPEED * direction[1], 0.0)
    f = 0
    while np.linalg.norm(sim.odometry()[:2] - o0) < dist and f < 4 * frames:
        sim.step()
        f += 1
    sensor.set_base_velocity(0.0, 0.0, 0.0)
    return f + settle(sim, sl, speed, frames)[0]


def outside(points, rects, length, width, margin):
    """True for points not inside any link rectangle shrunk by ``margin``: a link occupied that
    space, so no wall is there (M4's rule, Everist 2015 sec. 2.2; with the probes' poses, Lee &
    Park 2014's use of the robot's geometry)."""
    ok = np.ones(len(points), bool)
    w = width / 2 - margin
    for o, d, nrm in rects:
        r = points - o
        a, b = r @ d, r @ nrm
        ok &= ~((a > margin) & (a < length - margin) & (np.abs(b) < w))
    return ok


def single_mask(fit, keep, floor, force, free):
    """Samples of ``methods.candidates`` for one configuration, as a mask; occupied samples out."""
    _, _, res, lam = fit
    res = np.where(free, res, np.inf)
    return (res <= res.min() + keep) & (res <= floor) & (lam >= force)


def answer(singles, pairs, keep, floor, force, free, outer=None):
    """Candidates at the target end, samples in occupied space removed (``free``: True where no
    link rectangle covered the sample's position at the end). The single fit of the end when it
    has an answer; else the end's pairs, and when a probe configuration has a single answer
    (the probe released all but one contact: Pang et al. 2021's active test), only pairs with
    a sample in a probe's single answer. ``outer``: the links the outermost contact may be on
    (dispatch mode, from M1): single candidates on them only, pairs whose outer link is one of
    them. Returns (points, links, kind)."""
    pts, lks = singles[0][0], singles[0][1]
    on_outer = np.ones(len(lks), bool) if outer is None else np.isin(lks, outer)
    m0 = single_mask(singles[0], keep, floor, force, free & on_outer)
    if m0.any():
        return pts[m0], lks[m0], "single"
    P, L, pres, valid = pairs[0]
    if outer is not None:
        valid = valid & np.isin(np.maximum(L[:, None], L[None, :]), outer)
    valid = valid & free[:, None] & free[None, :]
    isolated = np.zeros(len(P), bool)
    for s in singles[1:]:
        isolated |= single_mask(s, keep, floor, force, free)
    kind = "pair"
    if isolated.any():
        narrowed = valid & (isolated[:, None] | isolated[None, :])
        if narrowed.any():
            valid, kind = narrowed, "pair_probed"
    cp, cl = M.pair_candidates(P, L, pres, valid, keep, floor)
    return cp, cl, kind if len(cp) else "none"


def pair_keep(pair, keep, floor, free, outer=None):
    """Kept pairs of a configuration as a boolean (m, m) matrix: ``pair_candidates``' rule, with
    both samples in ``free`` and, given ``outer``, the pair's outer link in it."""
    P, L, res, valid = pair
    valid = valid & free[:, None] & free[None, :]
    if outer is not None:
        valid = valid & np.isin(np.maximum(L[:, None], L[None, :]), outer)
    if not valid.any():
        return valid
    return valid & (res <= res[valid].min() + keep) & (res <= floor)


def pair_on_lines(P, N, E, Q, NQ, B):
    """End pairs E kept when the same two surface samples form a kept probe pair B and each
    sample, in the end frame, still lies on the wall line through its end position with its end
    normal (a link corner pressing a flat wall: the point is fixed on the link, the wall line in
    the world)."""
    on = (np.abs(((Q - P) * N).sum(1)) < MATCH) & ((NQ * N).sum(1) > np.cos(MATCH_ANGLE))
    return E & B & on[:, None] & on[None, :]


def pair_matched(P, E, Q, B, same_sample=False):
    """End pairs E (over end samples P) that a probe configuration's kept pairs B (over its
    samples Q, in the end frame) explain: both contacts at the same wall points, in either
    order (toy_probe.py's fixed-point model for two contacts); with ``same_sample`` a contact
    may instead keep its surface sample (``Q`` in the same sample order as ``P``)."""
    near = np.linalg.norm(P[:, None] - Q[None], axis=2) < MATCH
    if same_sample:
        near |= np.eye(len(P), dtype=bool)  # a link corner sliding on a flat wall
    near = near.astype(float)
    C = near @ B.astype(float) @ near.T
    return E & ((C + C.T) > 0)


def probe_singles(singles, keep, floor, force, free):
    """Union of the probe configurations' single-contact answers, at the samples' end positions;
    empty when no probe isolated a contact."""
    pts, lks = singles[0][0], singles[0][1]
    m = np.zeros(len(pts), bool)
    for s in singles[1:]:
        m |= single_mask(s, keep, floor, force, free)
    return pts[m], lks[m]


def score(cp, cl, truth_xy, truth_links):
    """covered: a candidate within COVER of a truth point; all: every contacting link has one;
    false: share of candidates farther than FALSE from every truth point; extent: largest
    distance between candidates."""
    if len(cp) == 0 or len(truth_xy) == 0:
        return dict(covered=False, covered_all=False, false=np.nan, extent=np.nan)
    d = np.linalg.norm(cp[:, None] - truth_xy[None], axis=2)
    near = d.min(0)
    covered_all = all((near[truth_links == k] <= COVER).any() for k in set(truth_links.tolist()))
    ext = float(np.linalg.norm(cp[:, None] - cp[None], axis=2).max())
    return dict(covered=bool(d.min() <= COVER), covered_all=bool(covered_all),
                false=float((d.min(1) > FALSE).mean()), extent=ext)


def truth_now(sim, face, n):
    """Swept-arm contact points in the root frame of the true base pose, and their links."""
    mujoco.mj_forward(sim.model, sim.data)
    rows = [r for r in read_contacts(sim, 0, 0, 0)
            if r["link"] >= 0 and (r["link"] < n) == face]
    if not rows:
        return np.zeros((0, 2)), np.zeros(0, int)
    base = sim.base_pose()
    xy = inverse([(r["x_m"], r["y_m"]) for r in rows], [base[0], base[1], base[2] + np.pi])
    return np.asarray(xy), np.array([r["link"] % n for r in rows])


def probe_case(cfg: RunConfig, case: dict, prm: dict, d1: float,
               mode: str = "offsets") -> tuple[list[dict], dict]:
    geometric = mode in ("geometric", "dispatch")
    dispatch = mode == "dispatch"
    cfg = copy.deepcopy(cfg)
    name = case["map"] or "short_dead_end.txt"
    cfg.map_file = str(R.MAPS / name if (R.MAPS / name).exists() else R.DATA / name)
    cfg.start_offset = 0.0
    cfg.arm.start = list(case["start"])
    sim, _ = make_arm(cfg)
    sensor = SensorOnly(sim)
    p = sim.params
    n = p.num_links
    body = M.arm_geometry(p)
    servo = dict(effort_noise=p.effort_noise, frictionloss=p.frictionloss,
                 torque_constant=p.torque_constant, current_quantum=p.current_quantum,
                 kp=p.kp, encoder_counts=p.encoder_counts)
    keep, floor = E.m2_limits(prm, servo, n, True)
    force = prm["m2_force"]
    settle_frames = frames_at(SETTLE_FRAMES, sim.dt)
    rows, frames = [], dict(sweep=0, probe=0)
    for face in (True, False):
        sl = slice(0, n) if face else slice(n, 2 * n)
        targets = fan(face, n)
        motion = Sweep(sensor, targets, lambda: None, lambda: None)
        gen = motion.run()
        next(gen)
        hist_q, hist_e = [], []
        swept = []  # (odometry, angles) every 4th frame: the swept arm's footprints
        done = False
        while not done:
            target = motion.index
            sim.step()
            frames["sweep"] += 1
            hist_q.append(sim.arm_angles())
            hist_e.append(sim.arm_efforts())
            if frames["sweep"] % 4 == 0:
                swept.append((sim.odometry(), hist_q[-1]))
            try:
                next(gen)
            except StopIteration:
                done = True
            if motion.index == target:
                continue
            # a target ended: detect at rest from the last WINDOW frames (D1 on the effort)
            q = np.array(hist_q[-E.WINDOW - 1:])
            vel = np.diff(q, axis=0) / sim.dt
            tau = static_torque(np.array(hist_e[-E.WINDOW:]), vel, p.joint_damping)
            hist_q, hist_e = hist_q[-1:], hist_e[-1:]
            if np.abs(vel[:, sl]).max() >= prm["d1_speed"] or np.abs(tau[:, sl]).min(0).max() <= d1:
                continue
            outcome = motion.last_end.value
            q_end = q[-1]
            t0 = tau[-1][sl]
            # M1 on each joint's smallest torque over the rest window, with the last frame's sign
            # (link_isolation.py: the effort track's choice on dev)
            m1 = M.residual_link(np.abs(tau[:, sl]).min(0) * np.sign(t0), M1_TORQUE)
            outer = None  # M1 routes and guards; restricting candidates to its link lost coverage
            truth_xy, truth_links = truth_now(sim, face, n)  # evaluation only
            singles, pairs = [], []
            s, pr = fits(t0, M.links(body, q_end, face), p, keep, floor, force)
            singles.append(s)
            pairs.append(pr)
            samples = s[0]
            margin = prm["m4_margin"]
            end_odom = sim.odometry()
            rects = [r for od, qq in swept for r in
                     placed(link_rects(M.links(body, qq, face), p.link_length, p.link_width),
                            od, end_odom)]
            free = outside(samples, rects, p.link_length, p.link_width, margin)
            base_cp, base_cl, base_kind = answer(singles, pairs, keep, floor, force, free, outer)
            # probes from the ended target, then the sweep's next target again
            nxt = sim.arm_targets().copy()
            used, new_contact, pframes, probe = 1, False, 0, ""
            # dispatch: probe only where the count of loaded joints (m = M1 + 1) cannot place the
            # contacts statically, N m >= 2 C: a single contact on link 0 (T4 shift; the bend lost
            # coverage in the simulator), a pair with m < 4 (pair shift)
            wide = len(base_cp) > 1 and \
                np.linalg.norm(base_cp[:, None] - base_cp[None], axis=2).max() > EXTENT_MIN
            if geometric and base_kind == "single" and wide and \
                    (not dispatch or (m1 is not None and m1 == 0)):
                m0 = single_mask(singles[0], keep, floor, force,
                                 free if outer is None else free & np.isin(singles[0][1], outer))
                N0 = normals(M.links(body, q_end, face), p)
                # the loaded link by the torques (M1, Haddadin et al. 2017, eq. 58): candidates
                # at the proximal end of link 1 also explain a link-0 load
                k = m1 if dispatch else (M.residual_link(t0, d1) or 0)
                press = -np.sign(t0[k])  # the servo pushes against the external torque
                j0 = sl.start
                cmd = q_end.copy()
                if k >= 1:  # T3: bend the contacted link's joint into the contact
                    probe = "bend"
                    cmd[j0 + k] += press * BEND
                    sensor.set_arm_targets(cmd)
                    f, qk, ek = settle(sim, sl, prm["d1_speed"], settle_frames)
                    pframes += f
                else:  # T4: back off, move the base away from the wall, re-touch, return
                    probe = "shift"
                    nbar = N0[m0].mean(0)  # toward the wall, root frame
                    away = nbar / np.linalg.norm(nbar)  # base frame is the root frame turned by pi
                    cmd[j0] -= press * RELEASE
                    sensor.set_arm_targets(cmd)
                    pframes += settle(sim, sl, prm["d1_speed"], settle_frames)[0]
                    pframes += move_base(sim, sensor, away, SHIFT, sl, prm["d1_speed"], settle_frames)
                    cmd[j0] = q_end[j0] + press * RETOUCH
                    sensor.set_arm_targets(cmd)
                    f, qk, ek = settle(sim, sl, prm["d1_speed"], settle_frames)
                    pframes += f
            elif dispatch and base_kind == "pair" and wide and m1 is not None and m1 + 1 < 4:
                # two contacts: N m >= 2 C needs a second configuration in which both links move,
                # so the base backs off along its axis, the ended target re-touches, and the end's
                # pairs are kept where the probe's pairs sit at the same two wall points
                probe = "pair_shift"
                E0 = pair_keep(pairs[0], keep, floor, free, outer)
                N_end = normals(M.links(body, q_end, face), p)
                away = PAIR_SHIFT_DIR * (1.0 if face else -1.0)  # base frame
                sensor.set_arm_targets(q_end)
                pframes += move_base(sim, sensor, away, SHIFT, sl, prm["d1_speed"], settle_frames)
                sensor.set_arm_targets(targets[target])
                f, qk, ek = settle(sim, sl, prm["d1_speed"], settle_frames)
                pframes += f
                tk = static_torque(ek, np.zeros_like(qk), p.joint_damping)[sl]
                jk = M.links(body, qk, face)
                odk = sim.odometry()
                _, lk = truth_now(sim, face, n)
                new_contact = bool(set(lk.tolist()) - set(truth_links.tolist()))
                mk1 = M.residual_link(tk, M1_TORQUE)
                if mk1 != m1:
                    probe += "_new"  # the outer link changed: another contact, not used
                else:
                    prk = M.pair_residuals(tk, jk, p.link_length, p.link_width, force)
                    Bk = pair_keep(prk, keep, floor, np.ones(len(prk[0]), bool), outer)
                    Rk, tt = change(odk, end_odom)
                    if PAIR_MODEL == "lines":
                        E1 = pair_on_lines(samples, N_end, E0, prk[0] @ Rk.T + tt,
                                           normals(jk, p) @ Rk.T, Bk | Bk.T)
                    else:
                        E1 = pair_matched(samples, E0, prk[0] @ Rk.T + tt, Bk, PAIR_SAME_SAMPLE)
                    used += 1
                    if E1.any():
                        i, j = np.nonzero(E1)
                        sel = np.unique(np.concatenate([i, j]))
                        base_pts_pair = (samples[sel], singles[0][1][sel])
                    else:
                        base_pts_pair = (np.zeros((0, 2)), np.zeros(0, int))
                sensor.set_arm_targets(q_end)
                pframes += settle(sim, sl, prm["d1_speed"], settle_frames)[0]
                pframes += move_base(sim, sensor, -away, SHIFT, sl, prm["d1_speed"], settle_frames)
            if probe.startswith("bend") or probe.startswith("shift"):
                tk = static_torque(ek, np.zeros_like(qk), p.joint_damping)[sl]
                jk = M.links(body, qk, face)
                odk = sim.odometry()
                free &= outside(samples, placed(link_rects(jk, p.link_length, p.link_width),
                                                odk, end_odom), p.link_length, p.link_width, margin)
                _, lk = truth_now(sim, face, n)
                new_contact = bool(set(lk.tolist()) - set(truth_links.tolist()))
                moved = probe == "shift" or np.abs(qk[sl] - q_end[sl]).max() >= 0.01
                if not moved:
                    probe = "bend_blocked"  # at the torque limit: the same configuration again
                # a joint beyond the contacted link loaded: the probe touched another link
                # (Pang et al. 2021 assume it does not), so its configuration is not used
                seen_new = moved and (M.residual_link(tk, d1) or 0) > k
                if seen_new:
                    probe += "_new"
                if moved and not seen_new and np.abs(tk).max() > d1:
                    s = M.fit_contact(tk, jk, p.link_length, p.link_width)
                    mk = single_mask(s, keep, floor, force, np.ones(len(s[0]), bool))
                    Rk, tt = change(odk, end_odom)
                    Q, NQ = s[0][mk] @ Rk.T + tt, normals(jk, p)[mk] @ Rk.T
                    hit = matched(samples, N0, Q, NQ)
                    if probe == "bend":
                        # a link corner sliding on a flat wall keeps its point on the link: the
                        # same surface sample (same order at every configuration) also explains it
                        hit |= mk
                    m0 &= hit
                    used += 1
                m0 &= free
                base_pts, base_lks = singles[0][0], singles[0][1]
                if probe.startswith("shift"):
                    cmd[j0] = q_end[j0] - press * RELEASE
                    sensor.set_arm_targets(cmd)
                    pframes += settle(sim, sl, prm["d1_speed"], settle_frames)[0]
                    pframes += move_base(sim, sensor, -away, SHIFT, sl, prm["d1_speed"], settle_frames)
            for j, d in PROBES if (base_kind != "single" and not geometric) else ():
                # from the measured angles: a target past the wall would still press it
                cmd = q_end.copy()
                cmd[sl.start + (j % n)] += d
                sensor.set_arm_targets(cmd)
                f, qk, ek = settle(sim, sl, prm["d1_speed"], settle_frames)
                pframes += f
                tk = static_torque(ek, np.zeros_like(qk), p.joint_damping)[sl]
                free &= outside(samples, placed(link_rects(M.links(body, qk, face), p.link_length,
                                                           p.link_width), sim.odometry(), end_odom),
                                p.link_length, p.link_width, margin)
                _, lk = truth_now(sim, face, n)
                new_contact |= bool(set(lk.tolist()) - set(truth_links.tolist()))
                if np.abs(tk).max() <= d1:
                    continue  # the probe released the contact: no information on its point
                s, pr = fits(tk, M.links(body, qk, face), p, keep, floor, force)
                singles.append(s)
                pairs.append(pr)
                used += 1
            sensor.set_arm_targets(nxt)
            frames["probe"] += pframes
            if probe == "pair_shift":
                (cp, cl), kind = base_pts_pair, probe
            elif probe.startswith("pair_shift"):
                cp, cl, kind = base_cp, base_cl, probe  # not used: the end's own pairs
            elif probe:
                cp, cl, kind = base_pts[m0], base_lks[m0], "single_" + probe
            else:
                cp, cl, kind = answer(singles, pairs, keep, floor, force, free, outer)
            row = dict(case=case["name"], face=face, target=int(target), outcome=outcome, probe=probe,
                       m1=m1, truth_outer=int(truth_links.max()) if len(truth_links) else -1,
                       links=len(set(truth_links.tolist())), configs=used,
                       truth_extent=float(np.linalg.norm(truth_xy[:, None] - truth_xy[None], axis=2).max())
                       if len(truth_xy) else np.nan,
                       probe_frames=pframes, new_contact=new_contact,
                       base_kind=base_kind, kind=kind)
            row |= {"base_" + k: v for k, v in score(base_cp, base_cl, truth_xy, truth_links).items()}
            row |= score(cp, cl, truth_xy, truth_links)
            up, ul = probe_singles(singles, keep, floor, force, free)
            row |= {"iso_" + k: v for k, v in score(up, ul, truth_xy, truth_links).items()}
            row["iso_resolved"] = bool(len(up))
            rows.append(row)
    return rows, frames


def summary(df, frames) -> str:
    out = ["| events | links | base single | base single covered | base any covered (all) | "
           "base false | base extent 90th | "
           "probe single | probe single covered | probe any covered (all) | false (probe) | "
           "extent 90th (probe) | configs used | new contact | probe frames / sweep frames |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for links, g in [("all", df), ("1", df[df.links == 1]), ("2+", df[df.links >= 2])]:
        if not len(g):
            continue
        out.append(
            f"| {len(g)} | {links} | {(g.base_kind == 'single').mean():.3f} | "
            f"{g.base_covered[g.base_kind == 'single'].mean():.3f} | "
            f"{g.base_covered.mean():.3f} ({g.base_covered_all.mean():.3f}) | "
            f"{g.base_false.mean():.3f} | {g.base_extent.quantile(0.9):.3f} | "
            f"{g.kind.str.startswith('single').mean():.3f} | "
            f"{g.covered[g.kind.str.startswith('single')].mean():.3f} | "
            f"{g.covered.mean():.3f} ({g.covered_all.mean():.3f}) | {g.false.mean():.3f} | "
            f"{g.extent.quantile(0.9):.3f} | {g.configs.mean():.2f} | {g.new_contact.mean():.3f} | "
            f"{frames['probe'] / frames['sweep']:.3f} |")
    if "m1" in df and df.m1.notna().any():
        out += ["", "Per sub-task (the end's kind after probing):", "",
                "| sub-task | events | M1 exact | covered | covered (all links) | false | extent median | extent 90th | probe frames |",
                "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for name, g in df.groupby("kind"):
            out.append(f"| {name} | {len(g)} | {(g.m1 == g.truth_outer).mean():.3f} | "
                       f"{g.covered.mean():.3f} | {g.covered_all.mean():.3f} | {g.false.mean():.3f} | "
                       f"{g.extent.median():.3f} | {g.extent.quantile(0.9):.3f} | {g.probe_frames.mean():.0f} |")
        out += ["", "Per outermost truth link:", "",
                "| link | events | M1 exact | covered | covered (all links) | false | extent median | extent 90th |",
                "|---|---:|---:|---:|---:|---:|---:|---:|"]
        for name, g in df.groupby("truth_outer"):
            out.append(f"| {name} | {len(g)} | {(g.m1 == g.truth_outer).mean():.3f} | "
                       f"{g.covered.mean():.3f} | {g.covered_all.mean():.3f} | {g.false.mean():.3f} | "
                       f"{g.extent.median():.3f} | {g.extent.quantile(0.9):.3f} |")
    probed = df[df.probe.fillna("") != ""]
    if len(probed):
        out += ["", "Probed events (geometric mode), before and after the probe:", "",
                "| probe | events | covered | false | extent median | extent 90th | configs with contact | new contact | frames per probe |",
                "|---|---:|---|---|---|---|---:|---:|---:|"]
        for name, g in probed.groupby("probe"):
            out.append(
                f"| {name} | {len(g)} | {g.base_covered.mean():.3f} → {g.covered.mean():.3f} | "
                f"{g.base_false.mean():.3f} → {g.false.mean():.3f} | "
                f"{g.base_extent.median():.3f} → {g.extent.median():.3f} | "
                f"{g.base_extent.quantile(0.9):.3f} → {g.extent.quantile(0.9):.3f} | "
                f"{(g.configs > 1).mean():.3f} | {g.new_contact.mean():.3f} | {g.probe_frames.mean():.0f} |")
    return "\n".join(out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cases", type=Path, default=HERE / "cases_geometry.json")
    ap.add_argument("--config", type=Path)
    ap.add_argument("--robot", choices=["arm", "longarm"], default="arm")
    ap.add_argument("--calibrate", type=Path, required=True,
                    help="a record.py recording of the same robot and plant: D1's threshold "
                         "from its no-wall runs (evaluate.d1_threshold)")
    ap.add_argument("--params", type=Path, default=HERE / "params.json")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--line-match", action="store_true",
                    help="geometric mode: a probe candidate on the same wall line also keeps an "
                         "end candidate (a link corner sliding on a flat wall)")
    ap.add_argument("--mode", choices=["offsets", "geometric", "dispatch"], default="offsets",
                    help="offsets: four joint offsets on two-contact ends; geometric: toy_probe.py's "
                         "T3 bend (contact on link 1 or beyond) and T4 base shift and re-touch "
                         "(link 0) on single-contact answers wider than EXTENT_MIN; dispatch: "
                         "geometric with the link from M1 (effort, rest window), candidates and "
                         "pairs restricted to its outermost link or the next")
    args = ap.parse_args()
    import pandas as pd

    cfg = config.load(str(args.config)) if args.config else RunConfig()
    if args.robot == "longarm":
        cfg.arm = cfg.longarm
    prm = json.loads(args.params.read_text())
    man = json.loads((args.calibrate / "manifest.json").read_text())
    sens = dict(np.load(args.calibrate / "sensors.npz"))
    d1 = E.d1_threshold(sens, man, prm)
    global LINE_MATCH
    LINE_MATCH = args.line_match
    cases = [c for c in json.loads(args.cases.read_text()) if c["map"]]
    rows, frames = [], dict(sweep=0, probe=0)
    for c in cases:
        r, f = probe_case(cfg, c, prm, d1, args.mode)
        rows += r
        frames = {k: frames[k] + f[k] for k in frames}
        print(c["name"], len(r), "events", flush=True)
    df = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out / "probe.csv", index=False)
    text = (f"# probing ({args.mode}), {args.robot}, config {args.config}, D1 {d1} N m\n\n"
            f"keep/floor from params.json with the effort track\n\n" + summary(df, frames) + "\n")
    (args.out / "summary.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
