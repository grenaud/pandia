"""Summaries of vg alignments (GAM records as JSON) for QC and pre-rotation."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterator, List, Optional, Tuple


@dataclass
class AlnSummary:
    name: str
    qlen: int
    identity: float
    score: int
    aligned: int          # query bases inside the alignment (excluding soft clips)
    clip5: int
    clip3: int
    rev_bases: int        # matched bases on reverse-strand mappings
    fwd_bases: int
    mapped: bool

    @property
    def clipped(self) -> int:
        return self.clip5 + self.clip3

    @property
    def strand(self) -> str:
        return "-" if self.rev_bases > self.fwd_bases else "+"


def summarize(rec: dict, qlen: Optional[int] = None) -> AlnSummary:
    maps = [m for m in rec.get("path", {}).get("mapping", []) if "position" in m]
    q = qlen if qlen is not None else len(rec.get("sequence", ""))
    if not maps:
        return AlnSummary(rec.get("name", ""), q, 0.0, 0, 0, q, 0, 0, 0, False)

    def end_clip(m: dict, first: bool) -> int:
        ed = m.get("edit", [])
        if not ed:
            return 0
        e = ed[0] if first else ed[-1]
        return int(e.get("to_length", 0)) if int(e.get("from_length", 0)) == 0 else 0

    c5, c3 = end_clip(maps[0], True), end_clip(maps[-1], False)
    tol = sum(int(e.get("to_length", 0)) for m in maps for e in m.get("edit", []))
    rev = fwd = 0
    for m in maps:
        matched = sum(int(e.get("from_length", 0)) for e in m.get("edit", [])
                      if e.get("from_length") == e.get("to_length") and "sequence" not in e)
        if m["position"].get("is_reverse", False):
            rev += matched
        else:
            fwd += matched
    return AlnSummary(rec.get("name", ""), q, float(rec.get("identity", 0.0)), int(rec.get("score", 0)),
                      tol - c5 - c3, c5, c3, rev, fwd, True)


def aligned_pairs(rec: dict, node_len: Dict[int, int]) -> Iterator[Tuple[int, int, int, bool]]:
    """Yield (query_pos, node_id, forward_offset, is_reverse) for every aligned base
    whose edit has equal from/to length (matches and substitutions). vg stores
    offsets of reverse mappings on the reverse strand; they are converted to
    forward-strand offsets with the node lengths in node_len."""
    qpos = 0
    for m in rec.get("path", {}).get("mapping", []):
        p = m.get("position", {})
        nid = int(p.get("node_id", 0))
        rev = bool(p.get("is_reverse", False))
        off = int(p.get("offset", 0))
        L = node_len.get(nid)
        for e in m.get("edit", []):
            fl, tl = int(e.get("from_length", 0)), int(e.get("to_length", 0))
            if fl and fl == tl and L is not None:
                for t in range(fl):
                    o = off + t
                    f = (L - 1 - o) if rev else o
                    yield qpos + t, nid, f, rev
            off += fl
            qpos += tl
