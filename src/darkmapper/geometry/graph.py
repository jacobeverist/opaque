"""Undirected weighted graph with the python-graph 1.3.1 interface used by the legacy mapping code.

Replaces the vendored python-graph (``src/modules/graph``, removed; see git history). Storage,
iteration order and edge semantics are the same: nodes and neighbours keep insertion order,
``edges()`` lists each edge in both directions, and adding an existing node or edge does
nothing. ``minimal_spanning_tree`` and ``shortest_path`` use heaps instead of python-graph's
list scans (O(V^2) and worse) and break ties in the same order, so they return the same trees.
"""

from __future__ import annotations

from collections.abc import Hashable, Iterable, Iterator
from heapq import heappop, heappush
from typing import Any

Node = Hashable


class Graph:
    def __init__(self) -> None:
        self.node_neighbors: dict[Node, list[Node]] = {}
        self.edge_properties: dict[tuple[Node, Node], list[Any]] = {}
        self.node_attr: dict[Node, Any] = {}
        self.edge_attr: dict[tuple[Node, Node], Any] = {}

    def __str__(self) -> str:
        return "<graph object " + str(self.nodes()) + " " + str(self.edges()) + ">"

    def __len__(self) -> int:
        return len(self.node_neighbors)

    def __iter__(self) -> Iterator[Node]:
        return iter(list(self.node_neighbors))

    def __getitem__(self, node: Node) -> Iterator[Node]:
        return iter(self.node_neighbors[node])

    def nodes(self) -> list[Node]:
        return list(self.node_neighbors)

    def neighbors(self, node: Node) -> list[Node]:
        return self.node_neighbors[node]

    def edges(self) -> list[tuple[Node, Node]]:
        return list(self.edge_properties)

    def has_node(self, node: Node) -> bool:
        return node in self.node_neighbors

    def has_edge(self, u: Node, v: Node) -> bool:
        return (u, v) in self.edge_properties and (v, u) in self.edge_properties

    def add_node(self, node: Node, attrs: Any = None) -> None:
        if node not in self.node_neighbors:
            self.node_neighbors[node] = []
            # stored as given, as python-graph does: attribute lists may be shared between nodes
            self.node_attr[node] = [] if attrs is None else attrs

    def add_node_attribute(self, node: Node, attr: tuple[str, Any]) -> None:
        self.node_attr[node] = self.node_attr[node] + [attr]

    def get_node_attributes(self, node: Node) -> Any:
        return self.node_attr[node]

    def add_nodes(self, nodelist: Iterable[Node]) -> None:
        for each in nodelist:
            self.add_node(each)

    def add_edge(self, u: Node, v: Node, wt: Any = 1, label: str = "", attrs: Any = None) -> None:
        if v not in self.node_neighbors[u] and u not in self.node_neighbors[v]:
            self.node_neighbors[u].append(v)
            self.node_neighbors[v].append(u)
            self.edge_properties[(u, v)] = [label, wt]
            self.edge_properties[(v, u)] = [label, wt]
            self.edge_attr[(u, v)] = self.edge_attr[(v, u)] = [] if attrs is None else attrs

    def del_edge(self, u: Node, v: Node) -> None:
        self.node_neighbors[u].remove(v)
        self.node_neighbors[v].remove(u)
        del self.edge_properties[(u, v)]
        del self.edge_properties[(v, u)]
        del self.edge_attr[(u, v)]
        del self.edge_attr[(v, u)]

    def del_node(self, node: Node) -> None:
        for each in list(self.neighbors(node)):
            self.del_edge(each, node)
        del self.node_neighbors[node]
        del self.node_attr[node]

    def get_edge_weight(self, u: Node, v: Node) -> Any:
        return self.edge_properties[(u, v)][1]

    def minimal_spanning_tree(self, root: Node | None = None) -> dict[Node, Node | None]:
        """Prim's tree as {node: parent}, a component root's parent being None.

        python-graph adds the lightest edge from a visited to an unvisited node, taking the first
        found in (visit order, neighbour order); the heap key (weight, visit index, neighbour
        index) gives the same choice. Without ``root`` every component is spanned, each started
        from its first node in insertion order.
        """
        tree: dict[Node, Node | None] = {}
        visited: set[Node] = set()
        heap: list[tuple[Any, int, int, Node, Node]] = []
        props = self.edge_properties

        def visit(n: Node) -> None:
            k = len(visited)
            visited.add(n)
            for pos, other in enumerate(self.node_neighbors[n]):
                if other not in visited:
                    heappush(heap, (props[(n, other)][1], k, pos, n, other))

        order = iter(self.node_neighbors)
        if root is not None:
            tree[root] = None
            visit(root)
        while True:
            while heap:
                _, _, _, n, other = heappop(heap)
                if other not in visited:
                    tree[other] = n
                    visit(other)
            if root is not None:
                break
            nroot = next((x for x in order if x not in visited), None)
            if nroot is None:
                break
            tree[nroot] = None
            visit(nroot)
        return tree

    def shortest_path(self, source: Node) -> tuple[dict[Node, Node | None], dict[Node, Any]]:
        """Dijkstra from ``source``: (previous node on the shortest path, distance), reachable
        nodes only. Equal distances are settled in node insertion order, as python-graph."""
        index = {n: i for i, n in enumerate(self.node_neighbors)}
        dist: dict[Node, Any] = {source: 0}
        previous: dict[Node, Node | None] = {source: None}
        done: set[Node] = set()
        heap: list[tuple[Any, int, Node]] = [(0, index[source], source)]
        while heap:
            d, _, u = heappop(heap)
            if u in done or d != dist[u]:
                continue
            done.add(u)
            for v in self.node_neighbors[u]:
                if v not in done:
                    alt = d + self.edge_properties[(u, v)][1]
                    if v not in dist or alt < dist[v]:
                        dist[v] = alt
                        previous[v] = u
                        heappush(heap, (alt, index[v], v))
        return previous, dist


graph = Graph  # legacy name: ``graph.graph()``
