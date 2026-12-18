"""The cortex's codes and learner outputs (``darkmapper.cortex``) as SDR images in rerun,
under ``cortex/``, on the run's ``frame`` timeline.

Per stop, at the frame the stop ends (the view model):

- ``cortex/view/input``: the stop's view code, 36 rows (profile sectors, from -pi) of 32
  cells; white active, yellow also active in the best-matching earlier stop (``best_match``),
  blue active there only.
- ``cortex/view/learner``: the ContextLearner's output cells, one row per sector, 32 columns of
  8 cells each (one column per view-code bit): white an active cell, grey the other cells of an
  active column. Which cell a column fires depends on the context; the bindings do not expose
  which columns were predicted, so the learner's surprise (``anomaly_score``) is plotted.
- ``cortex/view/place_xy``: the place code, 12 grids of 8 x 8 bins; ``cortex/view/place_yaw``:
  32 yaw cells; ``cortex/view/prev``: the previous-view context, 36 sectors and the drive
  (dx, dy), 32 cells each (whichever the run's ``view_context`` uses).
- ``cortex/view/profile``: the polar profile the view code encodes (root frame, m).
- ``cortex/scores/*``: view surprise, best overlap, loop score.

Per footprint sample of a sweep, at the frame of the sample (the forward model, which learns a
stop's sweeps when the stop ends, so these appear then, back in time):

- ``cortex/forward/state``: its input, rows joint error, velocity and effort per joint, 32
  cells each.
- ``cortex/forward/velocity``: per joint 16 velocity bins: white the bin the joint moved in,
  red the bin predicted for it at the sample before, green both.
- ``cortex/forward/error/*``: the model's error and persistence's.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import rerun as rr
import rerun.blueprint as rrb

SCALE = 4  # screen pixels per bit
WHITE, YELLOW, BLUE = (235, 235, 235), (240, 200, 40), (60, 120, 230)
GREEN, RED, GREY = (60, 200, 90), (220, 60, 50), (80, 80, 90)
BG = (25, 25, 30)
VBINS = 16
CELLS = 32  # cells per scalar code


def image(layers: list[tuple[np.ndarray, tuple[int, int, int]]], shape) -> np.ndarray:
    """RGB image of bool masks of ``shape`` (one -1 allowed), later layers over earlier ones,
    scaled up."""
    shape = layers[0][0].reshape(shape).shape
    img = np.empty((*shape, 3), np.uint8)
    img[:] = BG
    for mask, color in layers:
        img[mask.reshape(shape)] = color
    return np.kron(img, np.ones((SCALE, SCALE, 1), np.uint8))


def grids(row: np.ndarray, n: int, side: int, per_line: int) -> np.ndarray:
    """``n`` grids of side x side bits, ``per_line`` to a line, one bit apart."""
    lines = -(-n // per_line)
    out = np.zeros((lines * (side + 1) - 1, per_line * (side + 1) - 1), bool)
    for g in range(n):
        r, c = divmod(g, per_line)
        y, x = r * (side + 1), c * (side + 1)
        out[y : y + side, x : x + side] = row[g * side * side : (g + 1) * side * side].reshape(
            side, side
        )
    return out


def row(cx: Any, key: str, i: int) -> np.ndarray | None:
    """Row ``i`` of the cortex's SDR ``key`` (``sdr/stops/view`` and so on) as bools."""
    rows = cx.sdr.get(key)
    if rows is None or i >= len(rows):
        return None
    w = cx.sdr_width[key.replace("sdr/", "sdr/width/", 1)]
    return np.unpackbits(rows[i], count=w).astype(bool)


def log_stop(cx: Any, k: int) -> None:
    """Stop ``k``'s view codes, learner cells, profile and scores (time set by the caller)."""
    for key in ("surprise", "best_overlap", "loop_score"):
        v = float(cx.stops[key][k])
        if np.isfinite(v):
            rr.log(f"cortex/scores/{key}", rr.Scalars(v))
    view = row(cx, "sdr/stops/view", k)
    if view is None:
        return
    sectors = len(cx.stops["profile"][k])
    m = int(cx.stops["best_match"][k])
    other = row(cx, "sdr/stops/view", m) if m >= 0 else None
    other = np.zeros_like(view) if other is None else other
    layers = [(view, WHITE), (other & ~view, BLUE), (view & other, YELLOW)]
    rr.log("cortex/view/input", rr.Image(image(layers, (sectors, -1))))
    cells = row(cx, "sdr/stops/learner", k)
    if cells is not None:
        per_col = len(cells) // len(view)
        col = np.repeat(cells.reshape(-1, per_col).any(axis=1), per_col)
        rr.log("cortex/view/learner", rr.Image(image([(col, GREY), (cells, WHITE)], (sectors, -1))))
    xy = row(cx, "sdr/stops/place_xy", k)
    if xy is not None:
        side = 8
        n = len(xy) // (side * side)
        rr.log("cortex/view/place_xy", rr.Image(image([(grids(xy, n, side, 6), WHITE)], (-1, 53))))
    yaw = row(cx, "sdr/stops/place_yaw", k)
    if yaw is not None:
        rr.log("cortex/view/place_yaw", rr.Image(image([(yaw, WHITE)], (1, -1))))
    prev = row(cx, "sdr/stops/prev", k)
    if prev is not None:
        rr.log("cortex/view/prev", rr.Image(image([(prev, WHITE)], (-1, CELLS))))
    p = np.asarray(cx.stops["profile"][k])
    a = -np.pi + (np.arange(sectors) + 0.5) * 2 * np.pi / sectors
    pts = np.c_[p * np.cos(a), p * np.sin(a)]
    rr.log("cortex/view/profile", rr.LineStrips2D([np.vstack([pts, pts[:1]])], colors=[WHITE]))


def log_sample(cx: Any, i: int) -> None:
    """Sample ``i``'s forward-model codes and errors (time set by the caller)."""
    state = row(cx, "sdr/samples/state", i)
    actual = row(cx, "sdr/samples/credit", i)
    if state is None or actual is None:
        return
    rr.log("cortex/forward/state", rr.Image(image([(state, WHITE)], (-1, CELLS))))
    # the prediction for sample i was made at sample i - 1 of the same sweep
    sweep = cx.samples["sweep"]
    pred = row(cx, "sdr/samples/predicted", i - 1) if i > 0 and sweep[i - 1] == sweep[i] else None
    pred = np.zeros_like(actual) if pred is None else pred
    layers = [(actual, WHITE), (pred & ~actual, RED), (pred & actual, GREEN)]
    rr.log("cortex/forward/velocity", rr.Image(image(layers, (-1, VBINS))))
    for key in ("surprise", "persistence"):
        v = float(cx.samples[key][i])
        if np.isfinite(v):
            rr.log(f"cortex/forward/error/{key}", rr.Scalars(v))


def views() -> rrb.Container:
    """The cortex tab of ``rerun_log.blueprint``."""
    v = rrb.Spatial2DView
    return rrb.Vertical(
        rrb.Horizontal(
            v(origin="/cortex/view/input", name="View code"),
            v(origin="/cortex/view/learner", name="ContextLearner cells"),
            rrb.Vertical(
                v(origin="/cortex/view/place_xy", name="Place code (x, y)"),
                v(origin="/cortex/view/place_yaw", name="Yaw code"),
                v(origin="/cortex/view/prev", name="Previous view + drive"),
            ),
            v(origin="/cortex/view/profile", name="View profile"),
            column_shares=[2, 4, 2, 2],
        ),
        rrb.Horizontal(
            v(origin="/cortex/forward/state", name="Forward state code"),
            v(origin="/cortex/forward/velocity", name="Velocity bins: actual, predicted"),
            rrb.Vertical(
                rrb.TimeSeriesView(origin="/cortex/scores", name="View scores"),
                rrb.TimeSeriesView(origin="/cortex/forward/error", name="Forward error"),
            ),
        ),
        name="Cortex",
    )
