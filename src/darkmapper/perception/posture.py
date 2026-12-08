"""GPAC frame of a posture (port of ``GPACurve(posture, rotated=True).getPose`` and
``LocalNode.getGPACPosture``/``getStableGPACPosture``).

The GPAC pose is the arc-length midpoint of a smoothing spline through the posture, fitted after
rotating the posture onto its principal axis, with the heading of the curve at that point.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
import scipy.interpolate

from darkmapper.errors import DegenerateInputError
from darkmapper.geometry.pca import principal_axes
from darkmapper.geometry.pose import Pose

Posture = list[list[float]]


def unit_angle(vx: float, vy: float) -> float:
    """Angle of a unit vector by acos/asin, as the legacy code computes headings."""
    angle = math.acos(max(-1.0, min(1.0, vx)))
    return -angle if vy < 0 else angle


def _heading(vx: float, vy: float) -> float:
    mag = math.sqrt(vx**2 + vy**2)
    if not mag > 0.0:
        raise DegenerateInputError("zero-length heading")
    return unit_angle(vx / mag, vy / mag)


def horizontal_frame(posture: Sequence[Sequence[float]], tip_first: bool = False) -> Pose:
    """Frame rotated by the heading of the posture's highest-variance axis. With ``tip_first``
    the axis is reversed when the first pose would get a smaller x than the last
    (``StableCurve.horizontalizePosture``)."""
    pts = np.asarray(posture, dtype=float)
    axis = principal_axes(np.cov(pts[:, 0], pts[:, 1]))[0]
    frame = Pose([0.0, 0.0, unit_angle(axis[0], axis[1])])
    if tip_first:
        ends = frame.global_to_local(pts[[0, -1], :2])
        if ends[0, 0] < ends[1, 0]:
            frame = Pose([0.0, 0.0, unit_angle(-axis[0], -axis[1])])
    return frame


def gpac_pose(
    posture: Sequence[Sequence[float]], smooth: float = 0.5, kp: int = 2, step: float = 0.0001
) -> list[float]:
    """[x, y, heading] of the GPAC frame in the posture's frame."""
    frame = horizontal_frame(posture)
    pts = frame.global_to_local(np.asarray(posture, dtype=float)[:, :2])
    try:
        tck, _ = scipy.interpolate.splprep([pts[:, 0].tolist(), pts[:, 1].tolist()], s=smooth, k=kp)
    except (ValueError, TypeError) as err:
        raise DegenerateInputError(f"GPAC spline fit failed: {err}") from err
    x, y = np.asarray(scipy.interpolate.splev(np.arange(0.0, 1.0 + step, step), tck))
    seg = np.sqrt((x[1:] - x[:-1]) ** 2 + (y[1:] - y[:-1]) ** 2)
    # cumsum adds left to right like the legacy loop, so the totals are bitwise equal
    cum = np.cumsum(seg)
    if not (np.isfinite(cum[-1]) and cum[-1] > 0.0):
        raise DegenerateInputError("GPAC curve has no length")
    half = cum[-1] / 2.0
    i = min(int(np.argmax(cum >= half)) + 1, len(x) - 2)
    m1, m2 = frame.local_to_global([[x[i], y[i]], [x[i + 1], y[i + 1]]]).tolist()
    return [m1[0], m1[1], _heading(m2[0] - m1[0], m2[1] - m1[1])]


def to_gpac(posture: Sequence[Sequence[float]], gpac: Sequence[float]) -> Posture:
    """Posture poses in the GPAC frame ``gpac``."""
    return Pose(gpac).global_poses_to_local(posture)


def stabilized_root_pose(
    origin: Sequence[Sequence[float]],
    current: Sequence[Sequence[float]],
) -> list[float]:
    """Root pose that keeps the better-matching half of the body where it was
    (``LocalNode.stabilizeRootPose``).

    ``origin`` is the node's reference posture and ``current`` the posture now, both relative to
    the root joint. Each posture is expressed in the frames of its front and back ``StableCurve``
    poses; the half whose shape changed less keeps its frame (front half first: the snake's
    joints 0-19, back half 20-38).
    """
    from darkmapper.perception.curves import StableCurve

    o_fore, o_back = (Pose(p) for p in StableCurve(origin).poses())
    c_fore, c_back = (Pose(p) for p in StableCurve(current).poses())

    o_xy = np.asarray(origin, dtype=float)[:, :2]
    c_xy = np.asarray(current, dtype=float)[:, :2]

    def cost(a: Pose, b: Pose, lo: int, hi: int) -> float:
        d = b.global_to_local(c_xy[lo:hi]) - a.global_to_local(o_xy[lo:hi])
        total = 0.0
        # summed left to right, as the legacy loop did
        for v in np.sqrt(d[:, 0] ** 2 + d[:, 1] ** 2).tolist():
            total += v
        return total

    n = len(c_xy)
    mid = (n + 1) // 2
    use_back = cost(o_fore, c_fore, 0, mid) > cost(o_back, c_back, mid, n)
    corrected = Pose((c_back if use_back else c_fore).local_offset_to_global([0.0, 0.0, 0.0]))
    offset = corrected.global_pose_to_local([0.0, 0.0, 0.0])
    return (o_back if use_back else o_fore).local_offset_to_global(offset)
