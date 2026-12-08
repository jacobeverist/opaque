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


def test_skills_run_inside_a_skill_are_its_children():
    from darkmapper.skills import Motion, Outcome, Skill, run

    def inner():
        yield

    def outer():
        for name in ("a", "b"):
            yield from run(Skill(name, lambda: Motion(inner), success=[Outcome.DONE]))

    leaf = _step("stop", outer)
    for _ in tick(leaf):
        pass
    assert [c.name for c in leaf.children] == ["a", "b"]
    assert all(c.parent is leaf for c in leaf.children)
    assert [n.name for n in leaf.iterate()] == ["a", "b", "stop"]


def test_tree_graph_lays_out_the_tree():
    from darkmapper.viz.rerun_log import tree_graph

    root = py_trees.composites.Sequence(
        "root", memory=True, children=[Check("a", lambda: True), Check("b", lambda: False)]
    )
    root.tick_once()
    g = tree_graph(root)
    assert g["ids"] == ["0", "0/0", "0/1"]
    assert g["labels"] == ["root", "a", "b"]
    assert g["edges"] == [("0", "0/0"), ("0", "0/1")]
    assert [s.value for s in g["statuses"]] == ["FAILURE", "SUCCESS", "FAILURE"]
    assert [p[0] for p in g["positions"]] == [0.0, 120.0, 120.0]


def test_control_pauses_after_frames_and_at_tree_changes():
    from types import SimpleNamespace

    from darkmapper.viz.control import Control, active

    nav = SimpleNamespace(tree=None)
    c = Control(nav, show=False)
    c.step(3)
    for _ in range(2):
        c.update()
    assert not c.paused
    c.update()
    assert c.paused

    def two_steps():
        yield
        yield

    nav.tree = py_trees.composites.Sequence(
        "root", memory=True, children=[_step("move", two_steps)]
    )
    ticks = tick(nav.tree)
    c.next_tree_change()
    next(ticks)  # root and move start running
    c.update()
    assert c.paused
    assert active(nav.tree) == "root / move"
    c.next_tree_change()
    next(ticks)  # move still running: no change
    c.update()
    assert not c.paused


def test_control_takes_commands_from_the_window_process():
    from multiprocessing import Pipe
    from types import SimpleNamespace

    from darkmapper.viz.control import Control

    c = Control(SimpleNamespace(tree=None), show=False)
    c.conn, win = Pipe()
    win.send(("step", 2))  # pressed while the run waits paused after its first frame
    c.update()
    assert win.recv() == (False, "frame 1, running\n")
    c.update()
    assert c.frames_left == 1
    win.send(("closed",))  # read when the step ends and the run waits paused
    c.update()
    assert c.conn is None and not c.paused  # the run goes on without the window
