"""GFA parsing and coordinate projection between embedded paths.

Conventions
-----------
A path is a list of (node_id, orient) steps. Path coordinates run 0..L-1
along the spelled path sequence. Two paths that traverse the same node, each
exactly once, define an anchor: a base at forward offset f on that node sits
at a known coordinate in each path. Relative strand of a path with respect to
another is the length-weighted majority of orientation agreement over shared
single-copy nodes.
"""
from __future__ import annotations

import bisect
import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

from .seqio import revcomp, vg_safe


@dataclass
class PathIndex:
    name: str
    steps: List[Tuple[int, str]]
    starts: List[int]
    length: int
    once: Dict[int, int]            # node -> step index, for nodes visited exactly once

    @classmethod
    def build(cls, name: str, steps: List[Tuple[int, str]], node_len: Dict[int, int]) -> "PathIndex":
        starts, pos, cnt = [], 0, {}
        for nid, _ in steps:
            starts.append(pos)
            pos += node_len[nid]
            cnt[nid] = cnt.get(nid, 0) + 1
        once = {nid: i for i, (nid, _) in enumerate(steps) if cnt[nid] == 1}
        return cls(name, steps, starts, pos, once)

    def step_at(self, coord: int) -> int:
        return bisect.bisect_right(self.starts, coord % self.length) - 1


@dataclass
class Graph:
    seqs: Dict[int, str]
    paths: Dict[str, PathIndex] = field(default_factory=dict)

    @property
    def node_len(self) -> Dict[int, int]:
        return {k: len(v) for k, v in self.seqs.items()}

    def path_seq(self, name: str) -> str:
        p = self.paths[name]
        return "".join(self.seqs[n] if o == "+" else revcomp(self.seqs[n]) for n, o in p.steps)


def parse_gfa(path: str, only: Optional[set] = None) -> Graph:
    seqs: Dict[int, str] = {}
    raw: Dict[str, List[Tuple[int, str]]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "S":
                seqs[int(f[1])] = f[2]
            elif f[0] == "P":
                if only is None or f[1] in only:
                    raw[f[1]] = [(int(x[:-1]), x[-1]) for x in f[2].split(",") if x]
            elif f[0] == "W":
                name = f[3] if f[1] in ("_", "*") else f"{f[1]}#{f[2]}#{f[3]}"
                if only is None or name in only:
                    raw[name] = [(int(x[1:]), "+" if x[0] == ">" else "-")
                                 for x in re.findall(r"[<>][^<>]+", f[6])]
    g = Graph(seqs)
    nl = g.node_len
    for name, steps in raw.items():
        g.paths[name] = PathIndex.build(name, steps, nl)
    return g


# ------------------------------------------------------------------ path <-> input

def locate(path_seq: str, original: str, probe: int = 32) -> Tuple[str, int]:
    """Find (strand, r) such that path_seq is a rotation of original (strand '+')
    or of its reverse complement (strand '-'): path_seq[i] == X[(i + r) % L].

    Path bases at ambiguity-code positions of the input come from graph_seq (or from
    vg), and vg may represent positions next to variants slightly differently, so the
    match is scored by mismatches at A/C/G/T positions of the input only and the best
    candidate is accepted if it has few mismatches."""
    L = len(original)
    if len(path_seq) != L:
        raise ValueError(f"path length {len(path_seq)} != input length {L}")
    P = path_seq.upper()
    Pa = np.frombuffer(P.encode(), dtype=np.uint8)
    doubledP = P + P[: probe - 1]
    n_amb = sum(1 for c in original.upper() if c not in "ACGT")
    tol = max(3 * n_amb + 2, int(0.0005 * L))
    best = None
    for strand, X in (("+", vg_safe(original)), ("-", vg_safe(revcomp(original)))):
        Xa = np.frombuffer(X.encode(), dtype=np.uint8)
        valid = Xa != ord("N")
        seen = set()
        tried = 0
        for j0 in range(0, max(L - probe, 1), max(L // 64, 1)):
            w = X[j0:j0 + probe]
            if "N" in w or len(w) < min(probe, L):
                continue
            tried += 1
            h = doubledP.find(w)
            while h != -1:
                # path position h holds X[j0]  ->  path[i] = X[(i + r) % L] with r = j0 - h
                r = (j0 - h) % L
                if r not in seen:
                    seen.add(r)
                    mm = int(np.count_nonzero((np.roll(Xa, -r) != Pa) & np.roll(valid, -r)))
                    if best is None or mm < best[0]:
                        best = (mm, strand, r)
                    if mm == 0:
                        return strand, r
                h = doubledP.find(w, h + 1)
            if tried >= 16:
                break
    if best is not None and best[0] <= tol:
        return best[1], best[2]
    raise ValueError("path is not a rotation of the input or its reverse complement"
                     + (f" (best candidate: {best[0]} mismatches)" if best else ""))


def path_to_input(pos: int, strand: str, r: int, L: int) -> int:
    """Input coordinate of path coordinate pos (see locate)."""
    i = (pos + r) % L
    return i if strand == "+" else L - 1 - i


def input_to_path(i: int, strand: str, r: int, L: int) -> int:
    j = i if strand == "+" else L - 1 - i
    return (j - r) % L


# ------------------------------------------------------------------ projection

@dataclass
class Projection:
    pos: int                 # coordinate in the target path homologous to the backbone coordinate
    strand: str              # target path orientation relative to the backbone path
    extrapolated: int        # bp between the backbone coordinate and the anchor base used
    shared_bp: int           # bp of single-copy nodes shared with the backbone
    agree_bp: int
    disagree_bp: int
    inversion_bp: int        # longest run (bp) of shared nodes with the minority orientation


def relative_strand(B: PathIndex, S: PathIndex, node_len: Dict[int, int]) -> Tuple[str, int, int]:
    agree = disagree = 0
    for nid, j in S.once.items():
        i = B.once.get(nid)
        if i is None:
            continue
        if B.steps[i][1] == S.steps[j][1]:
            agree += node_len[nid]
        else:
            disagree += node_len[nid]
    return ("+" if agree >= disagree else "-"), agree, disagree


def _longest_minority_run(B: PathIndex, S: PathIndex, node_len: Dict[int, int], g: str) -> int:
    items = []
    for nid, o in S.steps:
        i = B.once.get(nid)
        if i is None or nid not in S.once:
            continue
        items.append(((B.steps[i][1] == o) != (g == "+"), node_len[nid]))
    if not items or not any(m for m, _ in items):
        return 0
    if all(m for m, _ in items):
        return sum(l for _, l in items)
    k = next(x for x, (m, _) in enumerate(items) if not m)
    items = items[k:] + items[:k]          # start at a majority node: no run crosses the start
    best = cur = 0
    for m, l in items:
        cur = cur + l if m else 0
        best = max(best, cur)
    return best


def project(B: PathIndex, cB: int, S: PathIndex, node_len: Dict[int, int]) -> Optional[Projection]:
    """Project backbone coordinate cB onto path S (None if they share no node)."""
    g, agree, disagree = relative_strand(B, S, node_len)
    if agree + disagree == 0:
        return None
    inv = _longest_minority_run(B, S, node_len, g)
    LB = B.length
    cB %= LB
    usable = []
    for i, (nid, o) in enumerate(B.steps):
        j = S.once.get(nid)
        if j is not None and nid in B.once and (S.steps[j][1] == o) == (g == "+"):
            usable.append(i)
    if not usable:
        return None
    ustarts = [B.starts[i] for i in usable]
    k = bisect.bisect_right(ustarts, cB) - 1          # last usable step starting at or before cB
    prev_i = usable[k]                                # k == -1 wraps to the last one
    next_i = usable[(k + 1) % len(usable)]
    s, l = B.starts[prev_i], node_len[B.steps[prev_i][0]]
    if (cB - s) % LB < l:
        i, b = prev_i, cB
    else:
        bwd = (cB - (s + l - 1)) % LB
        fwd = (B.starts[next_i] - cB) % LB
        i, b = (prev_i, s + l - 1) if bwd <= fwd else (next_i, B.starts[next_i])
    nid, oB = B.steps[i]
    l = node_len[nid]
    within = b - B.starts[i]
    f = within if oB == "+" else l - 1 - within
    j = S.once[nid]
    oS = S.steps[j][1]
    sp = S.starts[j] + (f if oS == "+" else l - 1 - f)
    e = (cB - b + LB // 2) % LB - LB // 2       # signed backbone distance from anchor base to target
    pos = (sp + e) % S.length if g == "+" else (sp - e) % S.length
    return Projection(pos, g, abs(e), agree + disagree, agree, disagree, inv)

