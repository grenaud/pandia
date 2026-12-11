"""Rotation- and strand-invariant k-mer profiles and distances.

Each sequence is treated as circular: its first k-1 bases are appended before
k-mers are extracted, so every rotation of a sequence yields exactly the same
k-mer set. Canonical k-mers (min of a k-mer and its reverse complement) make
the profile identical for both strands. Distances are therefore invariant to
both the cut point and the orientation in which a genome was deposited.

Strand-specific (non-canonical) sets are also available, to decide the
relative orientation of two sequences ("cis" vs "trans" sharing).
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_LUT = np.full(256, 4, dtype=np.uint8)
for _c, _v in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
    _LUT[_c] = _v

_MASK64 = np.uint64(0xFFFFFFFFFFFFFFFF)


def auto_k(lengths: Sequence[int], q: float = 0.01) -> int:
    """Smallest k such that a random k-mer is unlikely (prob < q) to occur by
    chance in a sequence of the median length (Mash/Ondov et al. 2016 rule)."""
    L = float(np.median(lengths)) if len(lengths) else 16000.0
    k = math.ceil(math.log(L * (1 - q) / q, 4))
    return int(min(max(k, 9), 31))


def _encode(seq: str) -> np.ndarray:
    return _LUT[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def kmer_codes(seq: str, k: int, circular: bool = True) -> Tuple[np.ndarray, np.ndarray]:
    """Return (forward_codes, revcomp_codes) of all valid k-mers (2-bit packed, uint64).

    revcomp_codes[i] is the code of the reverse complement of the i-th forward k-mer.
    Windows containing a non-ACGT character are skipped.
    """
    if not 1 <= k <= 31:
        raise ValueError("k must be in 1..31")
    s = seq + seq[: k - 1] if circular and len(seq) >= k else seq
    b = _encode(s)
    n = len(b) - k + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, np.uint64)
    invalid = (b == 4).astype(np.int64)
    cs = np.concatenate(([0], np.cumsum(invalid)))
    ok = (cs[k:] - cs[:-k]) == 0
    b64 = np.where(b == 4, 0, b).astype(np.uint64)
    fwd = np.zeros(n, dtype=np.uint64)
    rev = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        w = b64[j:j + n]
        fwd |= w << np.uint64(2 * (k - 1 - j))
        rev |= (np.uint64(3) - w) << np.uint64(2 * j)
    return fwd[ok], rev[ok]


def _mix(x: np.ndarray) -> np.ndarray:
    """splitmix64 finaliser, vectorised (used for bottom-s sketches)."""
    with np.errstate(over="ignore"):
        x = x.astype(np.uint64)
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        x = x ^ (x >> np.uint64(31))
    return x


class KmerProfile:
    """Canonical and stranded k-mer sets (or bottom-s sketches) of one circular sequence."""

    def __init__(self, seq: str, k: int, sketch: Optional[int] = None):
        fwd, rev = kmer_codes(seq, k)
        self.k = k
        self.sketch = sketch
        canon = np.minimum(fwd, rev)
        if sketch:
            self.canon = np.unique(_mix(canon))[:sketch]
            self.fwd = np.unique(_mix(fwd))[:sketch]
            self.rev = np.unique(_mix(rev))[:sketch]
        else:
            self.canon = np.unique(canon)
            self.fwd = np.unique(fwd)
            self.rev = np.unique(rev)


def _jaccard_exact(a: np.ndarray, b: np.ndarray) -> float:
    if a.size == 0 and b.size == 0:
        return 1.0
    inter = np.intersect1d(a, b, assume_unique=True).size
    union = a.size + b.size - inter
    return inter / union if union else 0.0


def _jaccard_sketch(a: np.ndarray, b: np.ndarray, s: int) -> float:
    """Mash-style estimate: bottom-s of the union, fraction also in both."""
    u = np.union1d(a, b)[:s]
    if u.size == 0:
        return 1.0
    both = np.intersect1d(np.intersect1d(u, a, assume_unique=True), b, assume_unique=True).size
    return both / u.size


def jaccard(a: np.ndarray, b: np.ndarray, sketch: Optional[int] = None) -> float:
    return _jaccard_sketch(a, b, sketch) if sketch else _jaccard_exact(a, b)


def mash_distance(j: float, k: int, cap: float = 1.0) -> float:
    """Mash distance D = -1/k ln(2J/(1+J)), capped (J=0 -> cap)."""
    if j <= 0:
        return cap
    d = -1.0 / k * math.log(2 * j / (1 + j))
    return min(max(d, 0.0), cap)


def distance_matrix(profiles: List[KmerProfile], transform: str = "mash") -> np.ndarray:
    """Pairwise distances from canonical k-mer sets (rotation and strand invariant)."""
    n = len(profiles)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            pi, pj = profiles[i], profiles[j]
            J = jaccard(pi.canon, pj.canon, pi.sketch)
            d = mash_distance(J, pi.k) if transform == "mash" else 1.0 - J
            D[i, j] = D[j, i] = d
    return D


def relative_strand(a: KmerProfile, b: KmerProfile) -> Tuple[str, int, int]:
    """Orientation of b relative to a from stranded k-mer sharing.

    Returns ('+' or '-', cis_shared, trans_shared) where cis = |fwd(a) & fwd(b)|
    and trans = |fwd(a) & rc(b)|.
    """
    cis = np.intersect1d(a.fwd, b.fwd, assume_unique=True).size
    trans = np.intersect1d(a.fwd, b.rev, assume_unique=True).size
    return ("+" if cis >= trans else "-"), int(cis), int(trans)


# ---------------------------------------------------------------- frames

def conserved_origin(seq: str, profiles: List["KmerProfile"], k: int, window: int = 300) -> int:
    """Position in seq at the centre of the window whose canonical k-mers are shared
    by the most other sequences (used to put the graph's circular junction in a
    conserved region). Uses the profiles' exact canonical sets (not sketches)."""
    fwd, rev = kmer_codes_positions(seq, k)
    if fwd.size == 0:
        return 0
    canon = np.minimum(fwd, rev)
    valid = canon != np.uint64(0xFFFFFFFFFFFFFFFF)
    support = np.zeros(len(seq), dtype=np.float64)
    for p in profiles:
        if p.sketch or p.k != k:
            continue
        support += np.isin(canon, p.canon, assume_unique=False) & valid
    w = min(window, len(seq))
    ext = np.concatenate([support, support[:w]])
    cs = np.concatenate(([0.0], np.cumsum(ext)))
    win = cs[w:w + len(seq)] - cs[:len(seq)]
    start = int(np.argmax(win))
    return (start + w // 2) % len(seq)


def kmer_codes_positions(seq: str, k: int) -> Tuple[np.ndarray, np.ndarray]:
    """Forward and reverse-complement codes for every start position of the circular
    sequence (length len(seq)); positions whose k-mer contains a non-ACGT base get
    code 2**64-1."""
    s = seq + seq[: k - 1]
    b = _encode(s)
    n = len(seq)
    invalid = (b == 4).astype(np.int64)
    cs = np.concatenate(([0], np.cumsum(invalid)))
    ok = (cs[k:k + n] - cs[:n]) == 0
    b64 = np.where(b == 4, 0, b).astype(np.uint64)
    fwd = np.zeros(n, dtype=np.uint64)
    rev = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        w = b64[j:j + n]
        fwd |= w << np.uint64(2 * (k - 1 - j))
        rev |= (np.uint64(3) - w) << np.uint64(2 * j)
    bad = np.uint64(0xFFFFFFFFFFFFFFFF)
    fwd[~ok] = bad
    rev[~ok] = bad
    return fwd, rev


def frame_offset(frame: str, q: str, k: int = 15, bin_bp: int = 64,
                 min_votes: int = 20) -> Optional[Tuple[str, int, int]]:
    """Strand and rotation of q relative to a reference frame sequence, by voting
    on the diagonals of k-mers that are unique in the frame.

    Returns (strand, q0, votes): strand '+' means q is in the frame's orientation,
    and q0 is the index in q (strand '+') or in revcomp(q) (strand '-') of the base
    homologous to frame position 0. None if the evidence is too weak."""
    Lq = len(q)
    if Lq < k or len(frame) < k:
        return None
    ff, _ = kmer_codes_positions(frame, k)
    bad = np.uint64(0xFFFFFFFFFFFFFFFF)
    pos_f = np.arange(len(frame))
    keep = ff != bad
    codes, idx, counts = np.unique(ff[keep], return_index=True, return_counts=True)
    uniq_codes = codes[counts == 1]
    uniq_pos = pos_f[keep][idx[counts == 1]]
    qf, qr = kmer_codes_positions(q, k)
    from .seqio import revcomp as _rc
    rqf, _ = kmer_codes_positions(_rc(q), k)
    best = None
    for strand, qc in (("+", qf), ("-", rqf)):
        m = np.isin(qc, uniq_codes)
        if not m.any():
            continue
        qi = np.nonzero(m)[0]
        fi = uniq_pos[np.searchsorted(uniq_codes, qc[qi])]
        diag = (qi - fi) % Lq
        nb = max(1, Lq // bin_bp)
        hist = np.bincount((diag * nb // Lq).astype(np.int64), minlength=nb)
        # circular smoothing over neighbouring bins
        sm = hist + np.roll(hist, 1) + np.roll(hist, -1)
        b = int(np.argmax(sm))
        votes = int(sm[b])
        if best is None or votes > best[2]:
            sel = np.isin((diag * nb // Lq).astype(np.int64), [(b - 1) % nb, b, (b + 1) % nb])
            j = int(np.argmin(fi[sel]))                    # anchor closest to frame origin
            q0 = int((qi[sel][j] - fi[sel][j]) % Lq)
            best = (strand, q0, votes)
    if best is None or best[2] < min_votes:
        return None
    return best
