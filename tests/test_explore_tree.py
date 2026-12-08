"""The exploration tree runs one simulator step per tick, as the loop it replaced."""

from __future__ import annotations

import py_trees

from darkmapper.explore import Check, Loop, _step
from darkmapper.skills import tick


def test_loop_restarts_child_in_the_same_tick():
    runs = []

    def two_steps():
        runs.append(len(runs))
        yield
        yield

    body = py_trees.composites.Sequence(
        "body",
        memory=True,
        children=[_step("move", two_steps), Check("again?", lambda: len(runs) < 3)],
    )
    # three runs of two steps each: six yields, none spent between runs
    assert sum(1 for _ in tick(Loop("loop", body))) == 6
    assert runs == [0, 1, 2]
