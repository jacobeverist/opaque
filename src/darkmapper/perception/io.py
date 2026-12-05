"""Save and load a pose node: its state as JSON and its maps as PNG images (replaces the
``repr``/``eval`` and ``exec`` files of ``LocalNode.saveToFile``/``saveToFile2``)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
from PIL import Image

MAP_NAMES = ("occ", "sweep", "obstacle", "boundary")


def to_plain(value: Any) -> Any:
    """``json.dumps`` default for numpy values and sets."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, (set, frozenset)):
        return sorted(value)
    raise TypeError(f"not JSON serializable: {type(value)}")


def save_node(
    directory: Path | str, node_id: int, state: dict[str, Any], maps: dict[str, np.ndarray]
) -> None:
    """Write ``node%04u.json`` and ``node%04u_<map>.png`` into ``directory``."""
    d = Path(directory)
    (d / f"node{node_id:04d}.json").write_text(json.dumps(state, default=to_plain))
    for name, image in maps.items():
        Image.fromarray(np.asarray(image, dtype=np.uint8)).save(d / f"node{node_id:04d}_{name}.png")


def load_node(directory: Path | str, node_id: int) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    d = Path(directory)
    state = json.loads((d / f"node{node_id:04d}.json").read_text())
    maps = {}
    for name in MAP_NAMES:
        path = d / f"node{node_id:04d}_{name}.png"
        if path.exists():
            maps[name] = np.asarray(Image.open(path), dtype=np.uint8)
    return state, maps
