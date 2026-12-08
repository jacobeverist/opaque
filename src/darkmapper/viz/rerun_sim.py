"""The MuJoCo scene in 3D for rerun (``sim/``): the geoms' world poses from ``MjData``.

Both robot models use only boxes, cylinders and the ground plane, so each geom is logged as a
rerun ``Boxes3D`` or ``Cylinders3D`` at its world pose: the walls once (static, geoms of bodies
welded to the world), the robot's geoms at every call. The plane is left out. Colours are the
model's ``geom_rgba``. Planar models: z is up.

The robot's geoms are logged relative to ``sim/robot``, a ``Transform3D`` at the position of
one body (``track``: the base of the arm, a middle segment of the snake), translation only, so
a 3D view can follow it without turning with it. ``sim/robot/view`` is what a view tracks: two
points ``VIEW`` m from the tracked body along each axis, too small to see. Rerun 0.45 sets a
tracking eye's distance from the tracked entity's bounding box and keeps only the direction of
the eye position it was given, so these points set the distance; ``VIEW`` 0.7 shows both arms
and about a metre of walls around them.
"""

from __future__ import annotations

from typing import Any

import mujoco as _mujoco
import numpy as np
import rerun as rr

mujoco: Any = _mujoco  # the mujoco bindings ship no type information for pyright

BOX = int(mujoco.mjtGeom.mjGEOM_BOX)
CYLINDER = int(mujoco.mjtGeom.mjGEOM_CYLINDER)
VIEW = 0.7  # half the side of the square a 3D view tracks (sim/robot/view), m


class SimScene:
    """Logs ``model``/``data`` under ``sim/``."""

    def __init__(self, model: Any, data: Any, track: int = 1):
        """``track``: the body id ``sim/robot`` follows."""
        self.model, self.data, self.track = model, data, track
        static = model.body_weldid[model.geom_bodyid] == 0
        types = model.geom_type
        self.moving = {t: np.flatnonzero((types == t) & ~static) for t in (BOX, CYLINDER)}
        mujoco.mj_forward(model, data)  # world poses before the first step
        walls = np.flatnonzero((types == BOX) & static)
        if len(walls):
            rr.log("sim/walls", self._boxes(walls), static=True)
        corners = [[-VIEW, -VIEW, 0.0], [VIEW, VIEW, 0.0]]
        rr.log("sim/robot/view", rr.Points3D(corners, radii=0.001), static=True)

    def origin(self) -> np.ndarray:
        """The world position of the tracked body: where ``sim/robot`` is."""
        return np.array(self.data.xpos[self.track])

    def log(self) -> None:
        o = self.origin()
        rr.log("sim/robot", rr.Transform3D(translation=o))
        if len(self.moving[BOX]):
            rr.log("sim/robot/boxes", self._boxes(self.moving[BOX], o))
        cyl = self.moving[CYLINDER]
        if len(cyl):
            size = self.model.geom_size[cyl]
            rr.log(
                "sim/robot/cylinders",
                rr.Cylinders3D(
                    lengths=2 * size[:, 1],
                    radii=size[:, 0],
                    centers=self.data.geom_xpos[cyl] - o,
                    quaternions=self._quats(cyl),
                    colors=self._colors(cyl),
                    fill_mode="solid",
                ),
            )

    def _boxes(self, ids: np.ndarray, origin: Any = 0.0) -> rr.Boxes3D:
        return rr.Boxes3D(
            half_sizes=self.model.geom_size[ids],
            centers=self.data.geom_xpos[ids] - origin,
            quaternions=self._quats(ids),
            colors=self._colors(ids),
            fill_mode="solid",
        )

    def _quats(self, ids: np.ndarray) -> np.ndarray:
        """World orientations as xyzw (MuJoCo's are wxyz)."""
        q = np.empty((len(ids), 4))
        for k, g in enumerate(ids):
            mujoco.mju_mat2Quat(q[k], self.data.geom_xmat[g])
        return q[:, [1, 2, 3, 0]]

    def _colors(self, ids: np.ndarray) -> np.ndarray:
        return (np.clip(self.model.geom_rgba[ids], 0, 1) * 255).astype(np.uint8)
