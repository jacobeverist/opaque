"""Medial axis and spatial features of a node hull (port of ``LocalNode.computeFullSkeleton``
and the bowtie decision of ``getBestMedialAxis``, without their plots).

The hull is rasterized, thinned to a medial axis, turned into a spanning tree with its leaves
pruned once, and every leaf-to-leaf path longer than 2 pixels becomes a candidate axis, longest
first. Each axis is extended to the hull, and its width to both sides is sampled every 0.04 along
a spline fit; the width profile gives the bloom, arch and bend features and the bowtie test.

Sums that the legacy code took with ``numpy.sum`` (pairwise) use ``np.sum`` here, so results
are bitwise equal.
"""

from __future__ import annotations

import math
from collections import deque
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from darkmapper import fallbacks
from darkmapper.errors import DegenerateInputError
from darkmapper.geometry.graph import Graph
from darkmapper.geometry.pose import legacy_normalize
from darkmapper.geometry.skeleton import skeleton_image
from darkmapper.perception.curves import MedialSpline, StableCurve, uniform_path
from darkmapper.perception.posture import unit_angle

THRESH_WIDTH = 0.45
TAIL_DIST = 0.5
PIXEL_SIZE = 0.05
DERIV_WIDTH = 16
TURN_WIDTH = 15
WIDTH_SPACING = 0.04
Point = list[float]


@dataclass
class Skeleton:
    leaves: list[Point] = field(default_factory=list)
    junctions: list[Point] = field(default_factory=list)
    long_paths: list[list[Point]] = field(default_factory=list)
    leaf_pairs: list[tuple[int, int]] = field(default_factory=list)
    medial_long_paths: list[list[Any]] = field(default_factory=list)
    medial_tail_cuts: list[list[Any]] = field(default_factory=list)
    medial_widths: list[list[dict[str, Any]]] = field(default_factory=list)
    bowtie_values: list[tuple[int, list[float]]] = field(default_factory=list)
    spatial_features: list[dict[str, Any]] = field(default_factory=list)

    @property
    def num_leafs(self) -> int:
        """Long path count when there are several, else leaf count (``getBestMedialAxis``)."""
        return len(self.long_paths) if len(self.long_paths) > 1 else len(self.leaves)

    @property
    def is_bowtie(self) -> bool:
        if not self.bowtie_values:
            return False
        great, sums = self.bowtie_values[0]
        return (sums[2] < sums[0] and sums[2] < sums[4]) or great >= 4


def diff_angle(a1: float, a2: float) -> float:
    return 0.0 - legacy_normalize(a2 - a1)


def intersect(seg: Sequence[Sequence[float]], p: Any, q: Any) -> tuple[bool, list[float]]:
    """First hull edge (p[k], q[k]) crossed by segment ``seg`` (``functions.Intersect`` applied
    edge by edge); p and q are (M, 2) arrays of edge starts and ends."""
    (x0, y0), (x1, y1) = seg[0][:2], seg[1][:2]
    denom = (q[:, 1] - p[:, 1]) * (x1 - x0) - (q[:, 0] - p[:, 0]) * (y1 - y0)
    nume_a = (q[:, 0] - p[:, 0]) * (y0 - p[:, 1]) - (q[:, 1] - p[:, 1]) * (x0 - p[:, 0])
    nume_b = (x1 - x0) * (y0 - p[:, 1]) - (y1 - y0) * (x0 - p[:, 0])
    with np.errstate(divide="ignore", invalid="ignore"):
        ua = nume_a / denom
        ub = nume_b / denom
    hit = (denom != 0.0) & (ua >= 0.0) & (ua <= 1.0) & (ub >= 0.0) & (ub <= 1.0)
    k = np.flatnonzero(hit)
    if len(k) == 0:
        return False, [0.0, 0.0]
    a = ua[k[0]]
    return True, [x0 + a * (x1 - x0), y0 + a * (y1 - y0)]


def _tree_paths(tree: dict[Any, list[Any]], root: Any) -> dict[Any, list[Any]]:
    """Path from ``root`` to every node of its tree; [] for nodes in other trees
    (``getLongestPath``)."""
    paths: dict[Any, list[Any]] = {k: [] for k in tree}
    paths[root] = [root]
    queue = deque([root])
    while queue:
        node = queue.popleft()
        for child in tree[node]:
            if not paths[child]:
                paths[child] = [*paths[node], child]
                queue.append(child)
    return paths


def _undirected(mst: dict[Any, Any]) -> dict[Any, list[Any]]:
    tree: dict[Any, list[Any]] = {k: [] for k in mst}
    for k, v in mst.items():
        if v is not None:
            tree[k].append(v)
            tree[v].append(k)
    return tree


def _extend(path: list[Any], length: float) -> tuple[Any, Any]:
    """Points ``length`` beyond both ends of a pixel path along its averaged end directions
    (the last three 2-pixel steps; fewer on paths shorter than 5 pixels)."""
    front = [0.0, 0.0]
    back = [0.0, 0.0]
    for i in (2, 1, 0):
        if i + 2 >= len(path):
            continue
        p1, p2 = path[i + 2], path[i]
        front[0] += p2[0] - p1[0]
        front[1] += p2[1] - p1[1]
        p1, p2 = path[-i - 3], path[-i - 1]
        back[0] += p2[0] - p1[0]
        back[1] += p2[1] - p1[1]
    fm = math.sqrt(front[0] * front[0] + front[1] * front[1])
    bm = math.sqrt(back[0] * back[0] + back[1] * back[1])
    if fm == 0.0 or bm == 0.0:
        raise DegenerateInputError(f"no end direction on a {len(path)}-pixel path")
    front = [front[0] / fm, front[1] / fm]
    back = [back[0] / bm, back[1] / bm]
    return (
        (path[0][0] + front[0] * length, path[0][1] + front[1] * length),
        (path[-1][0] + back[0] * length, path[-1][1] + back[1] * length),
    )


def _clip_to_hull(path: list[Any], p: Any, q: Any) -> list[Any]:
    """Replace the extended ends of a path by the points where they leave the hull."""
    if len(path) < 2:
        raise DegenerateInputError(f"cannot clip a {len(path)}-point path")
    e1, e2 = path[0:2], path[-2:]
    fv = [e1[0][0] - e1[1][0], e1[0][1] - e1[1][1]]
    bv = [e2[1][0] - e2[0][0], e2[1][1] - e2[0][1]]
    fm = math.sqrt(fv[0] * fv[0] + fv[1] * fv[1])
    bm = math.sqrt(bv[0] * bv[0] + bv[1] * bv[1])
    if fm == 0.0 or bm == 0.0:
        raise DegenerateInputError("path ends on a repeated point")
    fv = [fv[0] / fm, fv[1] / fm]
    bv = [bv[0] / bm, bv[1] / bm]
    edge1 = [(e1[1][0] + fv[0] * 2, e1[1][1] + fv[1] * 2), e1[1]]
    edge2 = [e2[0], (e2[0][0] + bv[0] * 2, e2[0][1] + bv[1] * 2)]
    hit1, point1 = intersect(edge1, p, q)
    hit2, point2 = intersect(edge2, p, q)
    out = path[1:-2]
    if hit1:
        out.insert(0, point1)
    if hit2:
        out.append(point2)
    return out


def _tail_cut(medial: list[Any], from_end: bool) -> list[Any]:
    if not medial:
        return []
    term = medial[-1] if from_end else medial[0]
    k = 0
    for k in range(len(medial)):
        cand = medial[-k - 1] if from_end else medial[k]
        if math.sqrt((term[0] - cand[0]) ** 2 + (term[1] - cand[1]) ** 2) > TAIL_DIST:
            break
    return medial[: -k - 1] if from_end else medial[k:]


def medial_widths(medial: list[Any], p: Any, q: Any) -> list[dict[str, Any]]:
    """Width of the hull to the right and left of the medial spline every 0.04 of arc length."""
    spline = MedialSpline(medial, smooth=0.1)
    us = spline.u_steps(WIDTH_SPACING)
    pts = spline.points(us)
    vecs = spline.unit_vectors(us)
    c, s = math.cos(math.pi / 2.0), math.sin(math.pi / 2.0)
    out: list[dict[str, Any]] = []
    for u, (x, y), (vx, vy) in zip(us, pts.tolist(), vecs.tolist(), strict=True):
        line = [x, y, unit_angle(vx, vy)]
        right = [vx * c + vy * s, -vx * s + vy * c]
        left = [vx * c - vy * s, vx * s + vy * c]
        hit_r, rp = intersect([line, [x + right[0] * 1.0, y + right[1] * 1.0]], p, q)
        hit_l, lp = intersect([line, [x + left[0] * 1.0, y + left[1] * 1.0]], p, q)
        rp = rp if hit_r else []
        lp = lp if hit_l else []
        dist_r = math.sqrt((rp[0] - x) ** 2 + (rp[1] - y) ** 2) if rp else 0.0
        dist_l = math.sqrt((lp[0] - x) ** 2 + (lp[1] - y) ** 2) if lp else 0.0
        if dist_l == 0.0:
            dist_l = dist_r
        if dist_r == 0.0:
            dist_r = dist_l
        out.append(
            {
                "linePoint": line,
                "currU": u,
                "distR": dist_r,
                "distL": dist_l,
                "widthSum": dist_r + dist_l,
                "asymm": dist_r - dist_l,
                "rightPoint": rp,
                "leftPoint": lp,
                "distU": spline.dist_u(u),
            }
        )
    n = len(out)
    for k in range(n):
        if k - DERIV_WIDTH > 0 and k + DERIV_WIDTH < n:
            diffs = [
                math.fabs(
                    diff_angle(
                        legacy_normalize(out[k - DERIV_WIDTH + j]["linePoint"][2]),
                        legacy_normalize(out[k + j]["linePoint"][2]),
                    )
                )
                for j in range(DERIV_WIDTH + 1)
            ]
            out[k]["angDeriv"] = float(np.sum(diffs)) / float(len(diffs))
        else:
            out[k]["angDeriv"] = 0.0
        if k > 1:
            a1, a2 = out[k - 2]["linePoint"][2], out[k]["linePoint"][2]
            du = out[k]["distU"] - out[k - 2]["distU"]
            out[k]["angDeriv2"] = math.fabs(
                diff_angle(legacy_normalize(a1), legacy_normalize(a2)) / du
            )
        else:
            out[k]["angDeriv2"] = 0.0
    return out


def _contig_slopes(
    widths: list[dict[str, Any]],
    start: int,
    final: int,
    max_index: int,
) -> tuple[float, float, list[float], list[float], list[float]]:
    """Descend from both ends of a wide run to the nearest width minima and return the angles of
    the lines from the run's peak to them."""
    n = len(widths)
    i1, w1 = start, widths[start]["widthSum"]
    i2, w2 = final, widths[final]["widthSum"]
    while True:
        n1, n2 = i1 - 1, i2 + 1
        if n1 < 0 or n2 >= n:
            break
        done = False
        if widths[n1]["widthSum"] < w1:
            w1, i1 = widths[n1]["widthSum"], n1
        else:
            done = True
        if widths[n2]["widthSum"] < w2:
            w2, i2 = widths[n2]["widthSum"], n2
        else:
            done = True
        if done:
            break
    floor_w = w2 if w2 > w1 else w1
    peak = widths[start + max_index]
    p1 = [widths[i1]["distU"], floor_w]
    p2 = [peak["distU"], peak["widthSum"]]
    p3 = [widths[i2]["distU"], floor_w]

    def angle_to(a: list[float]) -> float | None:
        v = [a[0] - p2[0], a[1] - p2[1]]
        mag = math.sqrt(v[0] * v[0] + v[1] * v[1])
        return unit_angle(v[0] / mag, v[1] / mag) if mag > 0.0 else None

    a1 = angle_to(p1)
    a2 = angle_to(p3)
    d1 = diff_angle(a1, math.pi) if a1 is not None else 0.0
    d2 = -a2 if a2 is not None else 0.0
    return d1, d2, p1, p2, p3


def spatial_features(
    widths: list[dict[str, Any]],
    use_bloom: bool,
    use_bend: bool,
) -> dict[str, Any]:
    """Runs of width above THRESH_WIDTH and the bloom, arch and inflection points they imply."""
    n = len(widths)
    centers: list[float] = []
    counts: list[int] = []
    densities: list[float] = []
    areas: list[float] = []
    lens: list[int] = []
    point_index: list[int] = []
    bounds: list[tuple[int, int]] = []
    asymm_sums: list[float] = []
    neg_areas: list[float] = []
    slopes: list[tuple[float, float, list[float], list[float], list[float]]] = []
    run_u: list[float] = []
    run_w: list[float] = []
    run_a: list[float] = []
    inflection = 0
    max_deriv = 0.0
    start = 0
    for k, val in enumerate(widths):
        width = val["widthSum"]
        if val["angDeriv2"] > max_deriv and TURN_WIDTH < k < n - TURN_WIDTH:
            max_deriv = val["angDeriv2"]
            inflection = k
        if width > THRESH_WIDTH:
            if not run_u:
                start = k
            run_u.append(val["distU"])
            run_w.append(width)
            run_a.append(val["asymm"])
            continue
        if not run_u:
            continue
        final = k - 1
        center = 0.0
        thresh_area = 0.0
        max_w = 0.0
        max_i = 0
        for j in range(len(run_u)):
            center += run_u[j] * run_w[j]
            thresh_area += run_w[j] - THRESH_WIDTH
            if run_w[j] > max_w:
                max_w, max_i = run_w[j], j
        max_area = (max_w - THRESH_WIDTH) * len(run_u)
        neg_areas.append((max_area - thresh_area) / (max_w * float(len(run_u))))
        slopes.append(_contig_slopes(widths, start, final, max_i))
        center = center / float(np.sum(run_w))
        centers.append(center)
        areas.append(thresh_area)
        counts.append(len(run_u))
        densities.append(thresh_area / float(len(run_u)))
        asymm_sums.append(float(np.sum(run_a)))
        # the sample nearest the center, the lower one on a tie; one per run, so it lines up
        # with ``bounds``
        point_index.append(min(range(n), key=lambda j: math.fabs(widths[j]["distU"] - center)))
        lens.append(len(run_u))
        bounds.append((start, final))
        run_u, run_w, run_a = [], [], []
        start = 0

    inflection_point = None
    if use_bend and max_deriv >= 0.6:
        for k, (lo, hi) in enumerate(bounds):
            if lo <= inflection <= hi:
                ci = point_index[k]
                if widths[ci]["angDeriv2"] >= 0.6:
                    inflection_point = list(widths[ci]["linePoint"])
        if inflection_point is None:
            here = widths[inflection]["angDeriv2"]
            if (
                widths[inflection - 1]["angDeriv2"] < max_deriv
                and widths[inflection + 1]["angDeriv2"] < max_deriv
                and here >= max_deriv - 0.2
            ):
                inflection_point = list(widths[inflection]["linePoint"])

    bloom = None
    arch = None
    if use_bloom and len(point_index) == 1:
        front, back = bounds[0]
        idx = point_index[0]
        near_end = front <= 6 or back >= n - 7
        if near_end and lens[0] < 25 and densities[0] >= 0.05:
            bloom = widths[idx]["linePoint"]
        elif (
            not near_end
            and widths[idx]["angDeriv"] < 0.1
            and 5 < lens[0] <= 20
            and areas[0] > 0.1
            and (slopes[0][0] + slopes[0][1]) > 0.37
        ):
            arch = widths[idx]["linePoint"]

    return {
        "inflectionPoint": inflection_point,
        "maxDeriv": max_deriv,
        "maxDerivU": widths[inflection]["distU"],
        "centerMasses": centers,
        "contigCounts": counts,
        "contigDensities": densities,
        "contigAreas": areas,
        "contigLens": lens,
        "contigPointIndex": point_index,
        "contigBoundaries": bounds,
        "contigAsymmSum": asymm_sums,
        "contigNegArea": neg_areas,
        "contigSlopes": slopes,
        "medialWidths": widths,
        "bloomPoint": bloom,
        "archPoint": arch,
    }


def bowtie_value(widths: list[dict[str, Any]]) -> tuple[int, list[float]]:
    """Width sums over five sections of the axis and how many exceed 12."""
    num = len(widths)
    # ponytail: true division as in the Python 3 legacy run (Python 2 divided integers here)
    div = num / 5
    bounds: list[float] = [(k + 1) * div for k in range(5)]
    bounds[-1] = 1e100
    rem = num % 5
    bounds[2] += rem
    bounds[3] += rem
    sums = [0.0] * 5
    curr = 0
    for k in range(num):
        if k > bounds[curr]:
            curr += 1
        sums[curr] += widths[k]["widthSum"]
    return sum(1 for v in sums if v > 12.0), sums


def compute_skeleton(
    hull: Sequence[Sequence[float]],
    stable_posture: Sequence[Sequence[float]],
    node_id: int,
    use_bloom: bool,
    use_bend: bool,
) -> Skeleton:
    """Skeleton of a closed hull in the GPAC frame; ``stable_posture`` (GPAC frame) orients the
    axes from the robot's front to back, and ``node_id`` parity picks which tail is cut."""
    hull = [*hull, hull[0]]
    hx = [p[0] for p in hull]
    hy = [p[1] for p in hull]
    map_size = 2 * max(max(max(hx), math.fabs(min(hx))), max(max(hy), math.fabs(min(hy)))) + 1
    num_pixel = int(2.0 * map_size / PIXEL_SIZE + 1.0)
    div_pix = math.floor((2.0 * map_size / PIXEL_SIZE) / map_size)
    half = num_pixel // 2 + 1

    def to_real(ij: tuple[int, int]) -> Point:
        return [
            (ij[0] - half) * (PIXEL_SIZE / 2.0) + PIXEL_SIZE / 2.0,
            (ij[1] - half) * (PIXEL_SIZE / 2.0) + PIXEL_SIZE / 2.0,
        ]

    grid_hull = [
        (int(math.floor(p[0] * div_pix)) + half, int(math.floor(p[1] * div_pix)) + half)
        for p in hull
    ]
    img = skeleton_image(num_pixel, num_pixel, 0, grid_hull[:-2])

    medial = img[1:-1, 1:-1] == 0
    graph = Graph()
    for i, j in np.argwhere(medial).tolist():
        graph.add_node((i + 1, j + 1), [])
    inner = np.zeros_like(img, dtype=bool)
    inner[2:-2, 2:-2] = img[2:-2, 2:-2] == 0
    for i, j in np.argwhere(inner).tolist():
        for k in range(i - 1, i + 2):
            for m in range(j - 1, j + 2):
                if img[k, m] == 0 and not (k == i and m == j):
                    graph.add_edge((i, j), (k, m))

    tree = _undirected(graph.minimal_spanning_tree())
    for leaf in [k for k, v in tree.items() if len(v) == 1]:
        graph.del_node(leaf)
    tree = _undirected(graph.minimal_spanning_tree())
    leaves = [k for k, v in tree.items() if len(v) == 1]
    junctions = [k for k, v in tree.items() if len(v) > 2]

    out = Skeleton(leaves=[to_real(p) for p in leaves], junctions=[to_real(p) for p in junctions])
    leaf_paths = {leaf: _tree_paths(tree, leaf) for leaf in leaves}
    ranked = [
        (len(leaf_paths[a][b]), leaf_paths[a][b])
        for a in leaves
        for b in leaves
        if a < b and len(leaf_paths[a][b]) > 2
    ]
    ranked.sort(reverse=True)

    edges = np.asarray(hull, dtype=float)[:, :2]
    p, q = edges[:-1], edges[1:]
    guide = StableCurve(stable_posture).plot()
    for _, pixels in ranked:
        long_path = [to_real(pt) for pt in pixels]
        head, tail = _extend(long_path, 10)
        path = [head, *long_path, tail]
        fore = (path[1][0] - guide[1][0]) ** 2 + (path[1][1] - guide[1][1]) ** 2
        back = (path[-2][0] - guide[-2][0]) ** 2 + (path[-2][1] - guide[-2][1]) ** 2
        if fore > 1 and back > 1:
            path.reverse()
        medial2 = _clip_to_hull(path, p, q)
        try:
            widths = medial_widths(medial2, p, q)
        except DegenerateInputError as err:
            # a short side path whose clipped end runs far across the hull: its spline does not
            # follow the points; drop the path, keep the node's other paths
            fallbacks.fallback("medial_path", err, node_id, f"dropped a {len(pixels)}-pixel path")
            continue
        out.leaf_pairs.append((leaves.index(pixels[0]), leaves.index(pixels[-1])))
        out.long_paths.append(long_path)
        out.medial_long_paths.append(medial2)
        out.medial_tail_cuts.append(_tail_cut(list(medial2), from_end=node_id % 2 == 0))
        out.medial_widths.append(widths)
        out.spatial_features.append(spatial_features(widths, use_bloom, use_bend))
        out.bowtie_values.append(bowtie_value(widths))
    if not out.medial_long_paths:
        raise DegenerateInputError(f"node {node_id}: skeleton has no path between two leaves")
    return out


def posture_skeleton(stable_posture: Sequence[Sequence[float]]) -> Skeleton:
    """Stand-in for a node whose hull gives no skeleton: the stable posture as the one medial
    axis, with no width features."""
    medial = [[p[0], p[1]] for p in stable_posture]
    featureless = {
        "inflectionPoint": None,
        "maxDeriv": 0.0,
        "maxDerivU": 0.0,
        "medialWidths": [],
        "bloomPoint": None,
        "archPoint": None,
        **{k: [] for k in ("centerMasses", "contigCounts", "contigDensities", "contigAreas")},
        **{k: [] for k in ("contigLens", "contigPointIndex", "contigBoundaries")},
        **{k: [] for k in ("contigAsymmSum", "contigNegArea", "contigSlopes")},
    }
    return Skeleton(
        leaves=[medial[0], medial[-1]],
        long_paths=[medial],
        leaf_pairs=[(0, 1)],
        medial_long_paths=[medial],
        medial_tail_cuts=[medial],
        medial_widths=[[]],
        spatial_features=[featureless],
    )


def is_featureless(medial: Sequence[Sequence[float]]) -> bool:
    """True when samples of the medial axis lie on average within 0.04 of their fitted line
    (``LocalNode.getIsFeatureless``)."""
    pts = np.asarray(MedialSpline(medial, smooth=0.1).uniform_points(spacing=0.1))
    if len(pts) < 2:
        return True  # shorter than one 0.1 sample step: no feature to find
    a, b = np.polyfit(pts[:, 0], pts[:, 1], 1)
    a, b = np.round(a, 5), np.round(b, 5)
    xf = [pts[0, 0], pts[-1, 0]]
    yf = np.polyval([a, b], xf)
    line = np.asarray(uniform_path([[xf[0], yf[0]], [xf[-1], yf[-1]]], 0.1)[:-1])
    total = 0.0
    for x, y in pts.tolist():
        total += float(np.min(np.sqrt((line[:, 0] - x) ** 2 + (line[:, 1] - y) ** 2)))
    return total / len(pts) <= 0.04
