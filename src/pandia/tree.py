"""Neighbor joining, midpoint rooting and branch-length ladderization.

The leaf order produced by :func:`ladder_order` is the order in which genomes
are added to the progressive variation graph: at every internal node the
child hanging on the shorter branch is placed to the left, recursively, so the
left-most leaf is reached by always following the shortest branch from the
root and consecutive leaves are close relatives.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np


@dataclass
class Node:
    name: Optional[str] = None            # leaf label (None for internal nodes)
    children: List["Node"] = field(default_factory=list)
    length: float = 0.0                   # length of the branch to the parent

    @property
    def is_leaf(self) -> bool:
        return not self.children

    def leaves(self) -> List[str]:
        if self.is_leaf:
            return [self.name]
        out: List[str] = []
        for c in self.children:
            out.extend(c.leaves())
        return out

    def height(self) -> float:
        """Longest distance from this node down to one of its leaves."""
        if "_h" in self.__dict__:
            return self.__dict__["_h"]
        return 0.0 if self.is_leaf else max(c.length + c.height() for c in self.children)

    def mean_depth(self) -> float:
        """Mean distance from this node down to its leaves."""
        if "_m" in self.__dict__:
            return self.__dict__["_m"]
        if self.is_leaf:
            return 0.0
        tot, n = 0.0, 0
        for c in self.children:
            m = len(c.leaves())
            tot += (c.length + c.mean_depth()) * m
            n += m
        return tot / n

    def newick(self) -> str:
        def rec(n: "Node") -> str:
            if n.is_leaf:
                s = _nwk_label(n.name)
            else:
                s = "(" + ",".join(rec(c) for c in n.children) + ")"
            return f"{s}:{n.length:.6g}"
        if self.is_leaf:
            return _nwk_label(self.name) + ";"
        return "(" + ",".join(rec(c) for c in self.children) + ");"


def _nwk_label(s: Optional[str]) -> str:
    s = s or ""
    if any(c in s for c in " ():;,[]'"):
        return "'" + s.replace("'", "''") + "'"
    return s


# ---------------------------------------------------------------- neighbor joining

def neighbor_joining(D: np.ndarray, names: Sequence[str]) -> Dict[int, List[Tuple[int, float]]]:
    """Saitou & Nei (1987) NJ. Returns an undirected adjacency list
    {node_id: [(neighbor_id, branch_length), ...]}; leaves are 0..n-1.
    Negative branch lengths are set to zero."""
    n = len(names)
    D = np.array(D, dtype=float)
    if D.shape != (n, n):
        raise ValueError("distance matrix shape mismatch")
    adj: Dict[int, List[Tuple[int, float]]] = {i: [] for i in range(n)}
    if n == 1:
        return adj
    if n == 2:
        adj[0].append((1, D[0, 1]))
        adj[1].append((0, D[0, 1]))
        return adj
    active = list(range(n))
    next_id = n
    M = D.copy()
    while len(active) > 2:
        m = len(active)
        sub = M[np.ix_(active, active)]
        r = sub.sum(axis=1)
        Q = (m - 2) * sub - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        # deterministic tie-break: first minimum in row-major order
        flat = int(np.argmin(Q))
        a, b = divmod(flat, m)
        i, j = active[a], active[b]
        dij = sub[a, b]
        li = 0.5 * dij + (r[a] - r[b]) / (2 * (m - 2))
        lj = dij - li
        if li < 0:                      # move the negative length to the sister branch
            li, lj = 0.0, max(dij, 0.0)
        elif lj < 0:
            li, lj = max(dij, 0.0), 0.0
        u = next_id
        next_id += 1
        adj[u] = [(i, li), (j, lj)]
        adj[i].append((u, li))
        adj[j].append((u, lj))
        # grow M for the new node
        newrow = 0.5 * (M[i, :] + M[j, :] - dij)
        size = M.shape[0]
        M2 = np.zeros((size + 1, size + 1))
        M2[:size, :size] = M
        M2[u, :size] = newrow
        M2[:size, u] = newrow
        M2[u, u] = 0.0
        M = M2
        active = [x for x in active if x not in (i, j)] + [u]
    i, j = active
    d = max(M[i, j], 0.0)
    adj[i].append((j, d))
    adj[j].append((i, d))
    return adj


def _farthest(adj, start) -> Tuple[int, float, Dict[int, Tuple[int, float]]]:
    """Farthest leaf from start; also returns parent pointers (node -> (parent, len))."""
    dist = {start: 0.0}
    parent: Dict[int, Tuple[int, float]] = {start: (-1, 0.0)}
    stack = [start]
    while stack:
        x = stack.pop()
        for y, w in adj[x]:
            if y not in dist:
                dist[y] = dist[x] + w
                parent[y] = (x, w)
                stack.append(y)
    leaves = [v for v in adj if len(adj[v]) <= 1 and v != start] or [start]
    best = max(leaves, key=lambda v: (dist[v], -v))
    return best, dist[best], parent


def midpoint_root(adj: Dict[int, List[Tuple[int, float]]], names: Sequence[str]) -> Node:
    """Root an unrooted tree at the midpoint of its longest leaf-to-leaf path."""
    n = len(names)
    if n == 1:
        return Node(name=names[0])
    a, _, _ = _farthest(adj, 0)
    b, total, parent = _farthest(adj, a)
    half = total / 2.0
    # walk from b back towards a until we pass the midpoint
    x, acc = b, 0.0
    while True:
        p, w = parent[x]
        if p == -1:
            raise RuntimeError("midpoint not found")
        if acc + w >= half:
            break
        acc += w
        x = p
    # midpoint lies on edge (x - p), at distance (half - acc) from x
    p, w = parent[x]
    dx = half - acc
    dp = max(w - dx, 0.0)

    def build(v: int, frm: int, length: float) -> Node:
        kids = [build(y, v, wl) for y, wl in adj[v] if y != frm]
        return Node(name=names[v] if v < n else None, children=kids, length=length)

    root = Node(children=[build(x, p, dx), build(p, x, dp)])
    return root


def ladderize(node: Node, mode: str = "branch") -> Node:
    """Sort children in place: shorter branches to the left, recursively.

    mode='branch': key = length of the branch to the child (the PI's rule),
                   ties broken by the child's subtree height.
    mode='height': key = branch length + height of the child subtree.
    mode='mean':   key = branch length + mean depth of the child subtree.
    Remaining ties are broken by the smallest leaf label, for determinism.
    """
    for c in node.children:
        ladderize(c, mode)
    _cache_stats(node)

    def key(c: Node):
        if mode == "branch":
            k = (c.length, c.height())
        elif mode == "height":
            k = (c.length + c.height(), c.length)
        elif mode == "mean":
            k = (c.length + c.mean_depth(), c.length)
        else:
            raise ValueError(f"unknown ladder mode {mode}")
        return (round(k[0], 12), round(k[1], 12), min(c.leaves()))

    node.children.sort(key=key)
    return node


def _cache_stats(node: Node) -> None:
    """Store height and mean depth on the node (children already cached)."""
    node.__dict__.pop("_h", None)
    node.__dict__.pop("_m", None)
    node.__dict__["_h"] = node.height()
    node.__dict__["_m"] = node.mean_depth()


def ladder_order(D: np.ndarray, names: Sequence[str], mode: str = "branch") -> Tuple[List[str], Node]:
    """NJ tree -> midpoint root -> ladderize -> left-to-right leaf order."""
    import sys
    sys.setrecursionlimit(max(sys.getrecursionlimit(), 20 * len(names) + 1000))
    adj = neighbor_joining(D, names)
    root = midpoint_root(adj, names)
    ladderize(root, mode)
    return root.leaves(), root
