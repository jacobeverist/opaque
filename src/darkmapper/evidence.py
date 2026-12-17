"""Two stores of what a robot's sweeps collect, kept apart so no consumer mixes them up:

- ``Evidence``: what the robot sensed and inferred (its readings, odometry and the contact
  methods' answers). The mapper and any consumer of the robot's knowledge read this.
- ``Truth``: the simulator's side of the same sweeps (true poses, link poses, wall contacts),
  for evaluation only. Nothing that estimates, maps or decides may read it.

A robot fills both per sweep (``Observation.evidence``, ``Observation.truth``); ``LocalNode``
adds its sweeps together (``extend``), serves them as ``LocalNode.evidence`` and
``LocalNode.truth`` and saves them apart, as ``node<k>_evidence.npz`` and ``node<k>_truth.npz``.
Each file records its kind, and ``load`` of one class refuses the other's file. Nothing here
merges or interprets the data: each contact method has a table of its own.

Every pose, point and vector column names its frame in its last word:

- ``_node``: the node frame, the frame of the node's local maps: the root at the start of the
  node's first sweep (``Observation``), later root poses placed by odometry;
- ``_end``: the root frame at a target end; ``_base``: the base frame (sensor readings);
- ``_map``: the map frame (the estimate); ``_odom``: the odometry frame;
- ``_world``: the simulator's world (``Truth`` only).

To compare evidence with truth, the node frame is the true root pose of the node's first
sweep, ``Truth.table("sweeps")["root_world"][0]``.

Evidence tables (``SCHEMAS`` gives each column's shape, dtype, missing value and meaning):

- ``sweeps``: one row per sweep (face, travel direction, the estimated and odometry poses).
- ``samples``: one row per footprint sample, every few frames of a sweep: time, root pose,
  the body's posture (robots without joint angles), and for the arms the joint angles,
  targets, effort readings and the mount force reading.
- ``footprints``: one row per footprint quad of a sample (the space the robot occupied, the
  evidence of free space), with its sample row and the body part.
- ``ends``: one row per sweep target end (arm robots): time, outcome, root pose, the joint
  readings, the external torque, the mount force, D1, M1, the force fit and the probe run.
- ``contact/<method>``: the points one contact method found (``METHODS``), with the ``ends``
  row each came from.

Truth tables (``TRUTH_SCHEMAS``): ``sweeps``, ``samples``, ``footprints`` and ``ends`` have the
same rows as the evidence's (row ``i`` of one is row ``i`` of the other), with the true root
pose, link poses, the links touching a wall and the footprint from the true link poses;
``contacts`` holds the true wall contact points with the sample or end row they were read at.

Columns named ``sweep``, ``sample`` and ``end`` hold row numbers of those tables (-1: none);
``extend`` keeps them pointing at the same rows.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, NamedTuple

import numpy as np


class Method(NamedTuple):
    """A contact method's source and what its points are."""

    source: str  # "sensor": from the robot's readings; "simulator": from the simulator's state
    text: str


# methods and where they come from (CONTACT_METHODS.md in doc/analysis/arm/contact_localization)
METHODS = {
    "m0": Method("sensor", "tip-ahead stall cue: the swept tip at each detected contact (legacy)"),
    "ideal": Method(
        "simulator",
        "walls bordering the free cells of the ideal sensor, which reads the simulator's walls "
        "and true base pose (ideal robot; the best case, not a sensor)",
    ),
    "m1_wall": Method(
        "sensor",
        "M1+: the surface of M1's link and the next outside the swept free space (Haddadin et "
        "al. 2017, eq. 58; M4 applied)",
    ),
    "m2": Method(
        "sensor",
        "single-contact candidates from the joint torques (Popov et al. 2021, eq. 4; M4 applied)",
    ),
    "m2p": Method(
        "sensor", "two-contact candidates from the joint torques, where M2 has none (M4 applied)"
    ),
    "m2_force": Method(
        "sensor",
        "single-contact candidates of the fit with the mount force (Buondonno & De Luca 2016; "
        "Iskandar et al. 2021; M4 applied)",
    ),
    "m2p_force": Method(
        "sensor", "two-contact candidates of the fit with the mount force (M4 applied)"
    ),
    "m4_dropped": Method(
        "sensor",
        "candidates of the end's fit inside the swept free space, which M4 removed (Everist "
        "2015, section 2.2)",
    ),
    "probe_shift": Method("sensor", "candidates a T4 base shift kept (Lee & Park 2014)"),
    "probe_bend": Method("sensor", "candidates a T3 bend kept (Pang et al. 2021)"),
    "probe_pair_shift": Method("sensor", "candidates a pair shift kept"),
}

# column: (shape after the row axis, dtype, missing value, meaning); a -1 in the shape is a
# length that differs between robots (the longest given is used, shorter rows padded)
Column = tuple[tuple[int, ...], str, Any, str]
NAN = np.nan
SCHEMAS: dict[str, dict[str, Column]] = {
    "sweeps": {
        "face": ((), "?", False, "the swept arm or half: True the front"),
        "travel_dir": ((), "?", False, "the travel direction: True forward"),
        "pose_map": ((3,), "f8", NAN, "estimated root pose at the start"),
        "pose_odom": ((3,), "f8", NAN, "raw odometry root pose at the start"),
    },
    "samples": {
        "sweep": ((), "i4", -1, "row of sweeps"),
        "time": ((), "f8", NAN, "simulated time (s)"),
        "root_node": ((3,), "f8", NAN, "root pose"),
        # the arms' posture follows from root and angles (``ArmBody``), so they leave it out
        "posture_node": ((-1, 3), "f8", NAN, "poses along the body's chain, front first (Body)"),
        "angles": ((-1,), "f8", NAN, "all arm joint angles, front arm first (rad)"),
        "targets": ((-1,), "f8", NAN, "the joint targets (rad)"),
        "efforts": ((-1,), "f8", NAN, "the effort readings (N m)"),
        "mount_force_base": ((4,), "f8", NAN, "mount force: front x, y, back x, y (N)"),
    },
    "footprints": {
        "sample": ((), "i4", -1, "row of samples"),
        "part": ((), "U8", "", "body part (``Piece.part``)"),
        "item": ((), "i4", -1, "index within the part (``Piece.item``)"),
        "quad_node": ((4, 2), "f8", NAN, "corners, from the measured joint angles"),
    },
    "ends": {
        "sweep": ((), "i4", -1, "row of sweeps"),
        "time": ((), "f8", NAN, "simulated time (s)"),
        "face": ((), "?", False, "the swept arm: True the front"),
        "outcome": ((), "U8", "", "how the target ended (``behaviors.Outcome`` value)"),
        "root_node": ((3,), "f8", NAN, "root pose"),
        "angles": ((-1,), "f8", NAN, "all arm joint angles (rad)"),
        "targets": ((-1,), "f8", NAN, "the joint targets (rad)"),
        "efforts": ((-1,), "f8", NAN, "the effort readings (N m)"),
        "mount_force_base": ((4,), "f8", NAN, "mount force reading (N)"),
        "torque": ((-1,), "f8", NAN, "external torque on the swept arm's joints (N m)"),
        "detected": ((), "?", False, "D1"),
        "link": ((), "i4", -1, "M1: the outermost loaded link, -1 none"),
        "force_end": ((2,), "f8", NAN, "wall force on the swept arm at its mount (N)"),
        "with_force": ((), "?", False, "the end's candidates came from the fit with the force"),
        "probe": ((), "U10", "", "probe kind run after the end, empty none"),
        "probe_used": ((), "?", False, "its configuration was used (it kept candidates)"),
        "probe_frames": ((), "i4", 0, "its frames"),
        "probe_angles": ((-1,), "f8", NAN, "the probe configuration's joint angles (rad)"),
        "probe_root_end": ((3,), "f8", NAN, "the probe configuration's root pose"),
    },
}
POINTS: dict[str, Column] = {
    "xy_node": ((2,), "f8", NAN, "the point"),
    "end": ((), "i4", -1, "row of ends"),
}
SCHEMAS |= {f"contact/{m}": POINTS for m in METHODS}
REFS = {"sweep": "sweeps", "sample": "samples", "end": "ends"}  # reference column: its table

Chunk = dict[str, np.ndarray]  # rows added together: column arrays, the rows on the first axis


TRUTH_SCHEMAS: dict[str, dict[str, Column]] = {
    "sweeps": {
        "root_world": ((3,), "f8", NAN, "true root pose at the start"),
    },
    "samples": {
        "sweep": ((), "i4", -1, "row of sweeps"),
        "root_world": ((3,), "f8", NAN, "true root pose"),
        "posture_world": ((-1, 2), "f8", NAN, "true points along the body's chain"),
        "links_world": ((-1, 3), "f8", NAN, "true (x, y, heading) of each arm link's joint"),
        "touching": ((-1,), "?", False, "each arm link touches a wall"),
    },
    "footprints": {
        "sample": ((), "i4", -1, "row of samples"),
        "quad_world": ((4, 2), "f8", NAN, "the quad from the true base and link poses"),
    },
    "ends": {
        "sweep": ((), "i4", -1, "row of sweeps"),
        "root_world": ((3,), "f8", NAN, "true root pose"),
        "links_world": ((-1, 3), "f8", NAN, "true (x, y, heading) of each arm link's joint"),
        "touching": ((-1,), "?", False, "each arm link touches a wall"),
    },
    "contacts": {
        "xy_world": ((2,), "f8", NAN, "a wall contact point"),
        "link": ((), "i4", -1, "the arm link touching (front arm first), -1 the base"),
        "sample": ((), "i4", -1, "row of samples, -1 when read at an end"),
        "end": ((), "i4", -1, "row of ends, -1 when read at a sample"),
    },
}
KIND_KEY = "kind"  # the npz entry naming the store a file holds


class Store:
    """Tables of ``SCHEMAS`` added in row chunks (module doc)."""

    SCHEMAS: dict[str, dict[str, Column]] = {}
    KIND = ""

    def __init__(self) -> None:
        self._chunks: dict[str, list[tuple[int, Chunk]]] = {}  # table: (rows, columns) chunks
        self._cache: dict[str, Chunk] = {}  # joined tables
        self._rows: dict[str, int] = {}

    def add(self, table: str, **row: Any) -> int:
        """Add one row (columns of ``SCHEMAS[table]``; None and missing ones are empty) and
        return its row number."""
        return self.add_rows(table, 1, **{k: [v] for k, v in row.items() if v is not None})

    def add_rows(self, table: str, n: int, **columns: Any) -> int:
        """Add ``n`` rows, each column an array with the rows on its first axis; return the row
        number of the first."""
        schema = self.SCHEMAS.get(table)
        if schema is None:
            raise ValueError(f"unknown table {table!r}")
        unknown = set(columns) - set(schema)
        if unknown:
            raise ValueError(f"{table}: unknown columns {sorted(unknown)}")
        first = self.rows(table)
        chunk = {k: np.asarray(v, dtype=schema[k][1]) for k, v in columns.items()}
        for k, v in chunk.items():
            if len(v) != n:
                raise ValueError(f"{table}.{k}: {len(v)} rows, expected {n}")
        if n:
            self._chunks.setdefault(table, []).append((n, chunk))
            self._rows[table] = first + n
            self._cache.pop(table, None)
        return first

    def rows(self, table: str) -> int:
        return self._rows.get(table, 0)

    def tables(self) -> list[str]:
        """The tables with rows."""
        return list(self._chunks)

    def table(self, name: str) -> Chunk:
        """Every column of ``SCHEMAS[name]``; columns a row was not given hold the missing
        value."""
        if name not in self.SCHEMAS:
            raise ValueError(f"unknown table {name!r}")
        if name not in self._cache:
            chunks = self._chunks.get(name, [])
            self._cache[name] = {c: _join(chunks, c, s) for c, s in self.SCHEMAS[name].items()}
        return self._cache[name]

    def extend(self, other: Store) -> None:
        """Add another sweep's evidence (same node frame) after these rows."""
        offsets = {t: self.rows(t) for t in REFS.values()}
        for table, chunks in other._chunks.items():
            for n, chunk in chunks:
                moved = dict(chunk)
                for col, target in REFS.items():
                    if col in moved:
                        v = moved[col]
                        moved[col] = np.where(v >= 0, v + offsets[target], -1).astype(v.dtype)
                self._chunks.setdefault(table, []).append((n, moved))
                self._rows[table] = self._rows.get(table, 0) + n
            self._cache.pop(table, None)

    def save(self, path: str | Path) -> None:
        """Write every column of every table with rows, as ``<table>/<column>``, to an npz."""
        arrays = {f"{t}/{c}": v for t in self.tables() for c, v in self.table(t).items()}
        arrays[KIND_KEY] = np.array(self.KIND)
        np.savez_compressed(path, allow_pickle=False, **arrays)

    @classmethod
    def load(cls, path: str | Path) -> Any:
        tables: dict[str, Chunk] = {}
        with np.load(path) as f:
            kind = str(f[KIND_KEY]) if KIND_KEY in f.files else ""
            if kind != cls.KIND:
                raise ValueError(f"{path} holds {kind or 'no kind'}, not {cls.KIND}")
            for key in f.files:
                if key == KIND_KEY:
                    continue
                table, col = key.rsplit("/", 1)
                tables.setdefault(table, {})[col] = f[key]
        out = cls()
        for table, cols in tables.items():
            out.add_rows(table, len(next(iter(cols.values()))), **cols)
        return out


class Evidence(Store):
    """What a robot's sensors collected in a sweep or a node (module doc)."""

    SCHEMAS = SCHEMAS
    KIND = "evidence"

    def add_sweep(self, obs: Any) -> int:
        """Add the ``sweeps`` row of an ``Observation``."""
        return self.add(
            "sweeps",
            face=obs.face,
            travel_dir=obs.travel_dir,
            pose_map=obs.est_pose,
            pose_odom=obs.odom_pose,
        )

    def add_sample(self, pieces: list[Any], sweep: int = 0, **row: Any) -> int:
        """Add a ``samples`` row (columns ``row``) and its footprint quads (``Piece`` list);
        return the sample's row number."""
        k = self.add("samples", sweep=sweep, **row)
        self.add_rows(
            "footprints",
            len(pieces),
            sample=np.full(len(pieces), k),
            part=[pc.part for pc in pieces],
            item=[pc.item for pc in pieces],
            quad_node=np.array([pc.quad for pc in pieces], float).reshape(-1, 4, 2),
        )
        return k

    def add_points(self, method: str, points: Any, end: int = -1) -> None:
        """Add ``method``'s points (n, 2) found at row ``end`` of ``ends``."""
        pts = np.asarray(points, float).reshape(-1, 2)
        self.add_rows(f"contact/{method}", len(pts), xy_node=pts, end=np.full(len(pts), end))

    def methods(self, source: str | None = None) -> list[str]:
        """The contact methods with points; with ``source`` ("sensor" or "simulator"), only
        those from that source (``METHODS``)."""
        names = [t.split("/", 1)[1] for t in self.tables() if t.startswith("contact/")]
        return [m for m in names if source is None or METHODS[m].source == source]

    def points(self, method: str) -> np.ndarray:
        """``method``'s points (n, 2), node frame."""
        return self.table(f"contact/{method}")["xy_node"]

    def end_index(self, method: str) -> np.ndarray:
        """The ``ends`` row of each of ``method``'s points (-1: not tied to an end)."""
        return self.table(f"contact/{method}")["end"]


class Truth(Store):
    """The simulator's side of the same sweeps, evaluation only (module doc)."""

    SCHEMAS = TRUTH_SCHEMAS
    KIND = "truth"


def _join(chunks: list[tuple[int, Chunk]], name: str, spec: Column) -> np.ndarray:
    """Column ``name`` of all chunks, the missing value where a chunk lacks it or is narrower
    on a variable axis."""
    shape, dtype, missing, _ = spec
    given = [c[name].shape[1:] for _, c in chunks if name in c]
    shape = tuple(
        max((g[a] for g in given), default=0) if d == -1 else d for a, d in enumerate(shape)
    )
    out = np.full((sum(n for n, _ in chunks), *shape), missing, dtype)
    i = 0
    for n, c in chunks:
        if name in c:
            v = c[name]
            out[(slice(i, i + n), *(slice(0, d) for d in v.shape[1:]))] = v
        i += n
    return out
