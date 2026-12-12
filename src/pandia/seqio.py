"""Minimal FASTA I/O and sequence helpers (no Biopython dependency)."""
from __future__ import annotations

import gzip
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


def graph_seq(seq: str) -> str:
    """Sequence used to build/align the graph: ambiguity codes (N included) are replaced by a
    compatible base chosen deterministically from the position. vg drops or splits N runs,
    which breaks the one-to-one correspondence between a path and its input; the output is
    always cut from the original sequence, so the substituted bases never reach the user."""
    s = seq.upper()
    if all(c in "ACGT" for c in s):
        return s
    out = []
    for i, c in enumerate(s):
        if c in "ACGT":
            out.append(c)
        else:
            opts = _IUPAC.get(c, "ACGT")
            out.append(opts[(i * 2654435761 >> 7) % len(opts)])
    return "".join(out)


def vg_safe(seq: str) -> str:
    """Uppercase and turn every non-ACGT character into N (vg is happiest with ACGTN)."""
    s = seq.upper()
    return "".join(c if c in "ACGTN" else "N" for c in s) if any(c not in "ACGTN" for c in s) else s
