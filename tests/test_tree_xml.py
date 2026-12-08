"""The exploration tree from its BehaviorTree.CPP v4 XML file (Groot2's format)."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from unittest.mock import MagicMock

import py_trees
import pytest

from darkmapper.explore import DEFAULT_TREE, leaves, load, tree

# the tree as it was defined in Python before the XML file
EXPECTED = """\
{-} explore
    --> start
    --> make map
    {-} forward
        -^- forward steps
            -^- loop
                {-} forward step
                    --> stop
                    --> ahead clear?
                    --> move forward
                    --> move clear?
        {o} move clear? or stop
            --> move clear?
            --> stop
    -^- path steps
        {-} path step
            --> select destination
            --> move to end
            {o} move clear? or mark end visited
                --> move clear?
                --> mark end visited
            --> stop
            {o} end open? or mark end visited
                --> end open?
                --> mark end visited
"""


def registry() -> dict:
    return leaves(MagicMock(), MagicMock())


def test_default_file_builds_the_tree():
    t = tree(MagicMock(), MagicMock())
    assert py_trees.display.unicode_tree(t).strip() == EXPECTED.strip()


def test_groot_palette_lists_the_leaves():
    model = ET.parse(DEFAULT_TREE).getroot().find("TreeNodesModel")
    assert model is not None
    assert {e.get("ID") for e in model} == set(registry())


def wrap(body: str) -> str:
    return f'<root BTCPP_format="4"><BehaviorTree ID="t">{body}</BehaviorTree></root>'


def test_explicit_action_form_and_default_names():
    t = load(wrap('<Sequence><Action ID="Stop" name="sweep"/><MoveClear/></Sequence>'), registry())
    assert [c.name for c in t.children] == ["sweep", "MoveClear"]


@pytest.mark.parametrize(
    "body, message",
    [
        ("<Teleport/>", "unknown node 'Teleport'"),
        ("<ForceSuccess><Stop/><Stop/></ForceSuccess>", "has 2 children"),
        ("<Stop><Stop/></Stop>", "has children"),
        ("<Stop/><Stop/>", "one root node"),
    ],
)
def test_bad_files_name_the_problem(body: str, message: str):
    with pytest.raises(ValueError, match=message):
        load(wrap(body), registry())
