"""The MuJoCo scene in 3D for rerun (``sim/``): the geoms' world poses from ``MjData``.

Both robot models use only boxes, cylinders and the ground plane, so each geom is logged as a
rerun ``Boxes3D`` or ``Cylinders3D`` at its world pose: the walls once (static, geoms of bodies
welded to the world), the robot's geoms at every call. The plane is left out. Colours are the
model's ``geom_rgba``. Planar models: z is up.
"""

from __future__ import annotations

from typing import Any

import mujoco as _mujoco
import numpy as np
import rerun as rr

mujoco: Any = _mujoco  # the mujoco bindings ship no type information for pyright

BOX = int(mujoco.mjtGeom.mjGEOM_BOX)
CYLINDER = int(mujoco.mjtGeom.mjGEOM_CYLINDER)


class SimScene:
    """Logs ``model``/``data`` under ``sim/``."""

    def __init__(self, model: Any, data: Any):
        self.model, self.data = model, data
        static = model.body_weldid[model.geom_bodyid] == 0
        types = model.geom_type
        self.moving = {t: np.flatnonzero((types == t) & ~static) for t in (BOX, CYLINDER)}
        mujoco.mj_forward(model, data)  # world poses before the first step
        walls = np.flatnonzero((types == BOX) & static)
        if len(walls):
            rr.log("sim/walls", self._boxes(walls), static=True)

    def log(self) -> None:
        if len(self.moving[BOX]):
            rr.log("sim/robot/boxes", self._boxes(self.moving[BOX]))
        cyl = self.moving[CYLINDER]
        if len(cyl):
            size = self.model.geom_size[cyl]
            rr.log(
                "sim/robot/cylinders",
                rr.Cylinders3D(
                    lengths=2 * size[:, 1],
                    radii=size[:, 0],
                    centers=self.data.geom_xpos[cyl],
                    quaternions=self._quats(cyl),
                    colors=self._colors(cyl),
                    fill_mode="solid",
                ),
            )

    def _boxes(self, ids: np.ndarray) -> rr.Boxes3D:
        return rr.Boxes3D(
            half_sizes=self.model.geom_size[ids],
            centers=self.data.geom_xpos[ids],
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
