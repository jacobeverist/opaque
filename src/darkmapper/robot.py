"""The contract between the shared code (``darkmapper.explore``, mapping, perception) and a
robot package (``darkmapper.robots.<name>``).

A robot (``Robot``) observes in sweeps (``Observation``) and moves (``MoveResult``); the
exploration loop hands the observations to the mapper. ``LocalNode``, ``MapUser`` and
``RerunLog`` read the robot's constants and estimate through its ``Body``; ``GroundTruth`` is the
simulator's side, for evaluation. Poses are ``[x, y, angle]``; node-frame values are relative to
the body's root at ``origin``.
"""

from __future__ import annotations

from collections.abc import Generator, Iterator
from dataclasses import dataclass, field
from typing import Any, NamedTuple, Protocol, runtime_checkable

from darkmapper.evidence import Evidence, Truth

Pose = list[float]
Quad = list[list[float]]


class Piece(NamedTuple):
    """One occupied rectangle of a body's footprint. ``part`` names the body part and ``item`` the
    piece within it: the snake has ``("segment", i)`` for segment i (-1 to n-2); the arm has
    ``("base", 0)`` and ``("front", j)``, ``("back", j)`` for link j of each arm. The mapper
    reads only ``quad``."""

    part: str
    item: int
    quad: Quad


@dataclass
class Observation:
    """One sweep of a stop, as the mapper reads it: the robot's state when the sweep started
    and what the sweep recorded, all in the node frame (root at the origin)."""

    face: bool  # front (True) or back sweep: the footprint subset, tip and branch direction
    travel_dir: bool
    est_pose: Pose  # estimated global root pose
    posture: list[Pose]  # body poses
    # (all pieces, the face's subset)
    footprints: list[tuple[list[Piece], list[Piece]]] = field(default_factory=list)
    contacts: list[tuple[float, float, float]] = field(default_factory=list)  # tip (angle, x, y)
    # raw odometry root pose. With it the mapper places the stop by odometry (no step or
    # in-place guesses); None without odometry
    odom_pose: Pose | None = None
    gnd_pose: Pose | None = None  # simulator root pose; evaluation only
    # the node's stable posture: the snake's posture at the end of the sweep with the root
    # stabilized, a stable base's axis (``ArmBody.axis_posture``); None keeps ``posture``
    corrected_posture: list[Pose] | None = None
    probe_error: list[float] = field(default_factory=list)  # per-joint contact errors
    blocked: bool = False  # the sweep found the way ahead closed
    # per sweep target end: time, outcome, measured angles, targets and efforts of all joints;
    # analysis only (tools/analysis/contact_methods), the mapper does not read it
    events: list[dict[str, Any]] = field(default_factory=list)
    # everything the sweep collected, a table per kind and per contact method
    # (``darkmapper.evidence``)
    evidence: Evidence = field(default_factory=Evidence)
    # the simulator's side of the same rows; evaluation only (``evidence.Truth``)
    truth: Truth = field(default_factory=Truth)


@dataclass
class MoveResult:
    blocked: bool  # the motion stopped short of its goal
    travel_dir: bool  # the direction the robot moved in: the next stop's travel direction


@runtime_checkable
class Body(Protocol):
    seg_length: float  # footprint and obstacle sizes
    seg_width: float
    map_size: float  # half width of a node's local map (m)
    odom_noise: float  # odometry noise, standard deviation per unit of displacement
    # True for a body with a rigid base (the arm robots): a node's frame is the root (the base),
    # whose pose is estimated. False for the snake, which has no stable base: its node frame is
    # the GPAC frame, fitted to the posture (darkmapper.perception.posture.gpac_pose).
    stable_base: bool

    def est_root_pose(self) -> Pose:
        """Estimated global pose of the root, the origin of the node frame: the snake's joint 19
        (the insertion joint), the arm robot's base centre (its yaw is the base's plus pi, so the
        front is at -x as for the snake)."""
        ...

    def posture(self, origin: Pose) -> list[Pose]:
        """Body poses in the node frame with the root at ``origin``."""
        ...

    def footprint(self, origin: Pose, direction: bool | None = None) -> list[Piece]:
        """Occupied rectangles in the node frame; ``direction`` True or False keeps the front
        or back sweep subset, None all of them."""
        ...

    def tip(self, front: bool) -> tuple[float, float, float]:
        """(angle, x, y) of the front or back tip relative to the root."""
        ...

    def tip_poses(self) -> tuple[Pose, Pose]:
        """Estimated global poses of the front and back tips."""
        ...

    def est_posture(self) -> list[list[float]] | None:
        """Estimated global (x, y) points of the body, None before an estimate exists."""
        ...


@runtime_checkable
class GroundTruth(Protocol):
    """What the simulator knows and the robot does not: the evaluation channel. Plots, rerun
    logging, saved state and the fixture recorder read it; the mapper's estimates never do."""

    def root_pose(self) -> Pose:
        """Simulator global pose of the root (the frame of ``Body.est_root_pose``)."""
        ...

    def posture(self) -> list[list[float]]:
        """Simulator (x, y) points of the body."""
        ...

    def walls(self) -> list:
        """The wall polylines."""
        ...


class RunFinished(Exception):
    """Raised when the map has more than max_poses nodes; ends the run (darkmapper.cli.run)."""


@runtime_checkable
class Robot(Protocol):
    """What ``darkmapper.explore.explore`` drives. Each generator sets the commands for one
    simulator step per yield; the caller steps the simulator between yields."""

    body: Any  # a Body; tests/test_robots.py checks it at run time
    truth: Any  # a GroundTruth
    faces: list[bool]  # sweeps per stop, in order; the first is the anchor and must be True
    mapGraph: Any  # the MapUser, set by explore
    cortex: Any  # the darkmapper.cortex.Cortex with [cortex] enabled, set by explore; else None
    tree: Any  # the exploration tree (py_trees), set by explore

    def start(self) -> Iterator[None]:
        """Settle and start the pose estimate; the map frame is the estimate at the end."""
        ...

    def observe(self, face: bool, travel_dir: bool) -> Generator[None, None, Observation]:
        """Sweep the front (``face`` True) or back of the body in place."""
        ...

    def move_along(self, path: list | None, dest: list | None) -> Generator[None, None, MoveResult]:
        """One step forward (``path`` None), or one step along ``path`` toward ``dest``."""
        ...

    def reset_pose(self, pose: Pose) -> None:
        """Make the pose estimate ``pose``; called at the end of each stop."""
        ...
