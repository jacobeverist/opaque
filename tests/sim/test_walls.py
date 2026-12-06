import math
import re
from typing import Any

import shapely
from shapely import affinity

from darkmapper.config import DEFAULT_MAP, load_walls
from darkmapper.sim.walls import WALL_THICKNESS, wall_geoms


def _boxes(geoms: list[str]) -> Any:
    out = []
    for g in geoms:
        x, y = map(float, re.search(r'pos="(\S+) (\S+) ', g).groups())  # type: ignore[union-attr]
        yaw = float(re.search(r'euler="0 0 (\S+)"', g).group(1))  # type: ignore[union-attr]
        hx, hy = map(float, re.search(r'size="(\S+) (\S+) ', g).groups())  # type: ignore[union-attr]
        box = affinity.rotate(shapely.box(-hx, -hy, hx, hy), yaw, origin=(0, 0))
        out.append(affinity.translate(box, x, y))
    return shapely.union_all(out)


def test_junction_walls_join_at_right_angles():
    # the boxes fill the band of one wall thickness around the tube exactly: nothing pokes
    # into the free space at the junction mouth and no notch is left at the outside corners
    walls = load_walls(str(DEFAULT_MAP.parent / "short_junction.txt"))
    free = shapely.Polygon(walls[0])
    band = free.buffer(WALL_THICKNESS, join_style="mitre").difference(free)
    boxes = _boxes(wall_geoms(walls))
    assert boxes.intersection(free).area < 1e-9
    assert boxes.symmetric_difference(band).area < 1e-9
    assert math.isclose(boxes.area, band.area, rel_tol=1e-9)
