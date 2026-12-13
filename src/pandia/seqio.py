"""Minimal FASTA I/O and sequence helpers (no Biopython dependency)."""
from __future__ import annotations

import gzip
import zlib
from dataclasses import dataclass
from typing import Iterable, List, TextIO

_COMP = str.maketrans(
    "ACGTUNRYKMSWBDHVacgtunrykmswbdhv-.",
    "TGCAANYRMKSWVHDBtgcaanyrmkswvhdb-.",
)


@dataclass
class Record:
    name: str          # first whitespace-delimited token of the header
    description: str   # full header line without '>'
    seq: str


def revcomp(s: str) -> str:
    """Reverse complement, IUPAC- and case-aware."""
    return s.translate(_COMP)[::-1]


def rotate(s: str, start: int) -> str:
    """Return s rotated so that s[start] becomes the first character."""
    if not s:
        return s
    start %= len(s)
    return s[start:] + s[:start]


def _open(path: str) -> TextIO:
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_fasta(path: str) -> List[Record]:
    recs: List[Record] = []
    desc = None
    chunks: List[str] = []
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith(">"):
                if desc is not None:
                    recs.append(Record(desc.split()[0] if desc.split() else "", desc, "".join(chunks)))
                desc = line[1:].strip()
                chunks = []
            else:
                if desc is None:
                    raise ValueError(f"{path}: sequence data before first header")
                chunks.append(line.strip().replace(" ", ""))
    if desc is not None:
        recs.append(Record(desc.split()[0] if desc.split() else "", desc, "".join(chunks)))
    return recs


def write_fasta(path: str, records: Iterable[Record], width: int = 70) -> None:
    with open(path, "w") as fh:
        for r in records:
            fh.write(f">{r.description}\n")
            s = r.seq
            if width and width > 0:
                for i in range(0, len(s), width):
                    fh.write(s[i:i + width] + "\n")
            else:
                fh.write(s + "\n")


_IUPAC = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT",
          "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
_NORM = {c: c for c in "ACGT" + "".join(_IUPAC)}
_NORM["U"] = "T"


def _resolve(s: str, i: int, ext: str) -> str:
    """Base for the ambiguity code s[i] (s normalized, circular; ext = s * 3).

    The choice depends only on the circular context of i and is strand-symmetric: the
    smallest window W = s[i-w..i+w] that differs from its reverse complement is found,
    the base is drawn (crc32 of min(W, rc(W))) from the options of the code read on the
    strand where the window is lexicographically smaller, and complemented back if that
    strand is the reverse one. A rotation of s leaves W unchanged; the reverse complement
    of s turns W into rc(W) at the mirrored position, which yields the complementary base."""
    L = len(s)
    w = 8
    while True:
        w = min(w, L)
        W = ext[L + i - w:L + i + w + 1]
        R = W.translate(_COMP)[::-1]
        if W != R or w >= L:          # W == R at w >= L: palindromic circle, no strand to prefer
            break
        w *= 2
    fwd = W <= R
    canon = W if fwd else R
    code = s[i] if fwd else s[i].translate(_COMP)
    opts = _IUPAC[code]
    b = opts[zlib.crc32(canon.encode()) % len(opts)]
    return b if fwd else b.translate(_COMP)


def graph_seq(seq: str) -> str:
    """Sequence used to build/align the graph: ambiguity codes (N included; U is read as T,
    any other character as N) are replaced by a compatible base chosen deterministically
    from the code's circular sequence context, so that the same genome given in any
    rotation or on either strand gets the same graph sequence once put in the same frame:
    graph_seq(rotate(s, r)) == rotate(graph_seq(s), r) and
    graph_seq(revcomp(s)) == revcomp(graph_seq(s)) (see _resolve). The only exception is
    a circle that equals its own reverse complement around a code (e.g. all N, S or W),
    where no strand can be preferred; this cannot happen with real genomes. The cost
    grows with the square of the length of a run of self-complementary codes (N, S, W),
    e.g. ~0.2 s for a 5 kb N run, so the pipeline computes it once per sequence.
    vg drops or splits N runs, which breaks the one-to-one correspondence between a path
    and its input; the output is always cut from the original sequence, so the
    substituted bases never reach the user."""
    s = seq.upper()
    if all(c in "ACGT" for c in s):
        return s
    s = "".join(_NORM.get(c, "N") for c in s)
    ext = s * 3
    return "".join(c if c in "ACGT" else _resolve(s, i, ext) for i, c in enumerate(s))


def vg_safe(seq: str) -> str:
    """Uppercase and turn every non-ACGT character into N (vg is happiest with ACGTN)."""
    s = seq.upper()
    return "".join(c if c in "ACGTN" else "N" for c in s) if any(c not in "ACGTN" for c in s) else s
