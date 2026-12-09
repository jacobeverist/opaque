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
    pauses = []
    c = Control(nav, show=False, on_pause=lambda: pauses.append(c.frame))
    c.step(3)
    for _ in range(2):
        c.update()
    assert not c.paused
    c.update()
    assert c.paused
    assert pauses == [3]  # called at the frame where the run waits, not while running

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


def test_control_page_takes_commands():
    import json
    import urllib.error
    import urllib.request
    from types import SimpleNamespace

    from darkmapper.viz.control import Control, serve

    c = Control(SimpleNamespace(tree=None), show=False)
    server = serve(c, 0, None)
    base = f"http://127.0.0.1:{server.server_address[1]}"
    try:
        req = urllib.request.Request(f"{base}/cmd?c=step&n=2", method="POST")
        assert urllib.request.urlopen(req).status == 204
        c.update()  # applies the step at the end of frame 1: frames 2 and 3 run
        assert not c.paused and c.frames_left == 2
        c.update()
        c.update()
        assert c.paused and c.frame == 3
        with urllib.request.urlopen(f"{base}/status") as r:
            assert json.load(r) == {"frame": 3, "paused": True, "active": "", "finished": False}
        bad = urllib.request.Request(f"{base}/cmd?c=bogus", method="POST")
        try:
            urllib.request.urlopen(bad)
            raise AssertionError("accepted an unknown command")
        except urllib.error.HTTPError as err:
            assert err.code == 400
    finally:
        server.shutdown()
        server.server_close()


def test_control_page_stays_up_after_the_run_until_quit():
    from types import SimpleNamespace

    from darkmapper.viz.control import Control, serve

    c = Control(SimpleNamespace(tree=None), show=False)
    c.server, c.url = serve(c, 0, None), "test"
    c.commands.put(("quit", 1))
    c.close()  # returns once Quit arrives
    assert c.server is None and c.status["finished"]


def test_tree_info_shows_source_state_and_suspended_frames():
    from dataclasses import dataclass

    from darkmapper.viz import tree_info

    @dataclass
    class Shared:
        steps: int = 0

    s = Shared()

    def inner():
        here = "inner"  # noqa: F841 - a local the frames show
        yield

    def walk():
        s.steps += 1
        yield from inner()

    root = py_trees.composites.Sequence(
        "root", memory=True, children=[_step("walk", walk), Check("done?", lambda: s.steps > 0)]
    )
    before = tree_info.tree(root)
    # a skill not started yet: the generator its motion will run
    assert before[1]["source"]["name"].endswith("walk")
    ticks = tick(root)
    next(ticks)  # walk runs, suspended in inner
    rows = tree_info.tree(root)
    assert [(r["id"], r["depth"], r["status"]) for r in rows] == [
        ("0", 0, "RUNNING"),
        ("0/0", 1, "RUNNING"),
        ("0/1", 1, "INVALID"),
    ]
    text = tree_info.markdown(rows, 7)
    assert text.startswith("**frame 7**: root › walk")
    assert "### walk (Skill)" in text and "| s.steps | `1` |" in text
    assert "(pycharm://open?file=" in text
    walk_row = rows[1]
    assert walk_row["kind"] == "Skill"
    assert walk_row["source"]["file"] == __file__
    assert walk_row["source"]["url"].startswith("pycharm://open?file=")
    assert walk_row["state"] == {"s.steps": "1"}
    names = [f["name"].rsplit(".", 1)[-1] for f in walk_row["frames"]]
    assert names == ["run", "walk", "inner"]  # Motion.run, then the leaf's generators
    assert walk_row["frames"][-1]["locals"] == {"here": "'inner'"}
    assert rows[2]["source"]["name"].endswith("<lambda>")
    for _ in ticks:
        pass
    assert tree_info.tree(root)[1]["outcome"] == "done"
