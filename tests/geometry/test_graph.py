"""darkmapper.geometry.graph against python-graph 1.3.1 results (recorded)."""

from typing import Any

from darkmapper.geometry.graph import Graph


def test_graph_matches_python_graph(parity: dict[str, Any]) -> None:
    cases = parity["graph_cases"]
    assert cases
    for (cells, edges, dele), want in cases:
        g = Graph()
        for c in cells:
            g.add_node(c, [])
        for u, v, w in edges:
            g.add_edge(u, v, wt=w)
        assert list(g.minimal_spanning_tree().items()) == want["mst_before"]
        for c in dele:
            g.del_node(c)
        left = g.nodes()
        assert list(g.minimal_spanning_tree().items()) == want["mst_after"]
        if left:
            got = list(g.minimal_spanning_tree(left[len(left) // 2]).items())
            assert got == want["mst_root"]
        for s, prev, dist in want["sp"]:
            p, d = g.shortest_path(s)
            assert list(p.items()) == prev
            assert list(d.items()) == dist
        assert g.edges() == want["edges"]


def test_node_attributes() -> None:
    g = Graph()
    g.add_node("a", attrs=[("pathID", 3)])
    g.add_node("b")
    g.add_node_attribute("b", ("pathID", 4))
    assert g.get_node_attributes("a") == [("pathID", 3)]
    assert g.get_node_attributes("b") == [("pathID", 4)]
