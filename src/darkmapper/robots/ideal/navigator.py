"""``IdealNavigator``: the arm robot (``darkmapper.robots.arm``) with ideal sweeps. Driving,
odometry and the exploration loop are the arm robot's; ``observe`` takes no simulator steps and
returns what ``sensor.sense`` finds from the arm's mount, with the arms held straight."""

from __future__ import annotations

import math
from collections.abc import Generator
from typing import Any

from darkmapper.robot import Observation, Piece
from darkmapper.robots.arm.io import SimArm
from darkmapper.robots.arm.navigator import ArmNavigator
from darkmapper.robots.ideal.sensor import free_region, sense


class IdealNavigator(ArmNavigator):
    def __init__(self, arm: SimArm, walls: list, cfg: Any):
        super().__init__(arm, walls, cfg)
        self.free = free_region(walls)
        p = arm.params
        self.arm_reach = p.num_links * p.link_length

    def observe(self, face: bool, travel_dir: bool) -> Generator[None, None, Observation]:
        """The reachable free space of the front (``face`` True) or back arm as one footprint
        sample: the robot's own footprint plus the free cells, with the free cells (and the
        arm's links) as the sweep subset, and the walls it borders as contacts."""
        yield from ()
        body = self.body
        zero = [0.0, 0.0, 0.0]
        obs = Observation(
            face=face,
            travel_dir=travel_dir,
            est_pose=body.est_root_pose(),
            posture=body.posture(zero),
            corrected_posture=body.axis_posture(zero),
            odom_pose=body.odometry_root(),
            gnd_pose=self.truth.root_pose(),
        )
        # node frame: the base's front is -x, so the front arm's mount is at (-r, 0) pointing
        # along pi and the back arm's at (r, 0) pointing along 0
        r = self.arm.params.base_radius
        mount, heading = ((-r, 0.0), math.pi) if face else ((r, 0.0), 0.0)
        reach = sense(self.free, self.truth.root_pose(), mount, heading, self.arm_reach)
        part = "front" if face else "back"
        cells = [Piece(part, -1, q) for q in reach.quads()]
        obs.footprints.append((body.footprint(zero) + cells, body.footprint(zero, face) + cells))
        obs.contacts.extend(reach.contacts)
        return obs
