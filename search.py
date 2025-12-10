"""Search helpers for reaction graphs."""

from __future__ import annotations

from collections import defaultdict
from typing import DefaultDict, Dict, Iterable, List


def _normalize_node_id(text: str | None) -> str:
    return (text or "").strip()


def build_search_graph(nodes: Iterable[dict], edges: Iterable[dict]) -> Dict[str, List[dict]]:
    """Build adjacency information for BFS.

    Each entry includes neighbor id and the edge id used for traversal.
    Reversible reactions appear in both directions but reference the same edge id.
    """
    graph: DefaultDict[str, List[dict]] = defaultdict(list)
    for edge in edges:
        source = _normalize_node_id(edge.get("source"))
        target = _normalize_node_id(edge.get("target"))
        edge_id = edge.get("id")
        if not source or not target or edge_id is None:
            continue
        graph[source].append({"neighbor": target, "edge_id": edge_id})
        if edge.get("reversible"):
            graph[target].append({"neighbor": source, "edge_id": edge_id})
    for node in nodes:
        node_id = _normalize_node_id(node.get("id"))
        if node_id and node_id not in graph:
            graph[node_id] = []
    return graph


__all__ = ["build_search_graph"]
