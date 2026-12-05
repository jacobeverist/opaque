"""World geometry: wall polylines loaded from legacy map files."""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np

Walls = list[np.ndarray]


def load_map_file(path: str | Path, close_first: bool = True) -> Walls:
    """Load wall polylines from a legacy map file.

    The file holds either a Python list literal of polylines
    (``darkmapper/data/curve_junction.txt``) or a script assigning ``walls``. With
    ``close_first`` a wall joining the two ends of the first polyline is appended, as the legacy
    ``startSim.py`` did for the junction maps. Scripts are expected to close their own walls.
    """
    text = Path(path).read_text()
    try:
        raw = ast.literal_eval(text)
    except (ValueError, SyntaxError):
        scope: dict[str, object] = {}
        exec(text, {}, scope)  # trusted map files from the repository
        raw = scope["walls"]
        close_first = False
    # points may carry extra values after (x, y) (curveEnv files store 4 per point); the legacy
    # Bullet wrapper reads only the first two
    walls = [np.asarray([p[:2] for p in w], dtype=float) for w in raw]  # type: ignore[union-attr]
    if close_first:
        walls.append(np.array([walls[0][0], walls[0][-1]]))
    return walls
