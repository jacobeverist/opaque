"""``darkmapper.robot.Body`` for the snake: the probe's joint chain from joint 19 and the
``AverageContacts`` estimate."""

from __future__ import annotations

from typing import Any

from darkmapper.perception.local_maps import free_space_quads, probe_tip


class SnakeBody:
    """``contacts`` is the navigator's current ``AverageContacts``; it sets it on each reset."""

    def __init__(self, probe: Any, contacts: Any, root_node: int = 19):
        self.probe = probe
        self.contacts = contacts
        self.root_node = root_node
        self.num_segs = probe.robotParam["numSegs"]
        self.seg_length = probe.robotParam["segLength"]
        self.seg_width = probe.segWidth
        self.map_size = self.seg_length * self.num_segs + 2.0 + 2.0
        self.odom_noise = 0.0

    def _servos(self) -> list[float]:
        return [self.probe.getServo(j) for j in range(self.num_segs - 1)]

    def est_root_pose(self) -> list[float]:
        return self.contacts.getAveragePose(self.root_node)

    def posture(self, origin: list[float]) -> list[list[float]]:
        return self.probe.getJointPoses(origin, self.root_node)

    def footprint(self, origin: list[float], direction: bool | None = None) -> list:
        return free_space_quads(
            self._servos(), self.root_node, origin, self.seg_length, self.seg_width, direction
        )

    def tip(self, front: bool) -> tuple[float, float, float]:
        return probe_tip(self._servos(), self.root_node, self.seg_length, front)

    def tip_poses(self) -> tuple[list[float], list[float]]:
        last = self.num_segs - 1
        return self.contacts.getAverageSegPose(0), self.contacts.getAverageSegPose(last)

    def stable_pose(self) -> Any:
        from darkmapper.mapping.stable_pose import StablePose

        return StablePose(self.probe)

    def est_posture(self) -> list[list[float]] | None:
        if self.contacts is None or self.contacts.numRef == 0:
            return None
        try:
            root = self.contacts.getAveragePose(self.root_node)
        except AttributeError:
            return None  # no stable reference node yet after an estimator reset
        n = self.probe.getNumJoints()
        return [self.probe.getJointWRTJointPose(root, self.root_node, i)[:2] for i in range(n)]


class SnakeGroundTruth:
    """``darkmapper.robot.GroundTruth`` for the snake, read from the probe."""

    def __init__(self, probe: Any, root_node: int = 19):
        self.probe = probe
        self.root_node = root_node

    def root_pose(self) -> list[float]:
        return self.probe.getActualJointPose(self.root_node)

    def posture(self) -> list[list[float]]:
        n = self.probe.getNumJoints()
        return [self.probe.getActualJointPose(i)[:2] for i in range(n)]

    def walls(self) -> list:
        return self.probe.getWalls()
