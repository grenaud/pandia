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
    """splitmix64 finalizer, vectorized (used for bottom-s sketches)."""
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
    """Position in seq at the center of the window whose canonical k-mers are shared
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
        Lf = len(frame)
        back = fi <= Lf // 2
        # project each anchor onto the nearer copy of the frame origin (circular frame)
        diag = np.where(back, qi - fi, qi + (Lf - fi)) % Lq
        dist0 = np.where(back, fi, Lf - fi)
        nb = max(1, Lq // bin_bp)
        binned = (diag * nb // Lq).astype(np.int64)
        hist = np.bincount(binned, minlength=nb)
        sm = hist + np.roll(hist, 1) + np.roll(hist, -1) if nb >= 3 else hist
        b = int(np.argmax(sm))
        votes = int(sm[b])
        if best is None or votes > best[2]:
            sel = np.isin(binned, [(b - 1) % nb, b, (b + 1) % nb])
            j = int(np.argmin(dist0[sel]))                 # anchor closest to the frame origin
            q0 = int(diag[sel][j])
            best = (strand, q0, votes)
    if best is None or best[2] < min_votes:
        return None
    return best


def strand_window_flags(seq: str, other: str, k: int = 15, window: int = 500, step: int = 250,
                        min_hits: int = 8) -> Optional[np.ndarray]:
    """Per window of seq (start = i*step): +1 if the window matches `other` mostly on
    the opposite strand, -1 if mostly on the same strand, 0 if no evidence.
    None if seq as a whole matches `other` on the opposite strand."""
    sf, _ = kmer_codes_positions(seq, k)
    of, orv = kmer_codes_positions(other, k)
    bad = np.uint64(0xFFFFFFFFFFFFFFFF)
    cis = np.isin(sf, np.unique(of[of != bad])) & (sf != bad)
    trans = np.isin(sf, np.unique(orv[orv != bad])) & (sf != bad)
    if cis.sum() < trans.sum():
        return None
    L = len(seq)
    out = []
    for a in range(0, L, step):
        idx = np.arange(a, a + window) % L
        c, t = int(cis[idx].sum()), int(trans[idx].sum())
        out.append(1 if (t >= min_hits and t > 2 * c) else (-1 if c >= min_hits and c > 2 * t else 0))
    return np.array(out, dtype=np.int8)


def longest_flag_run(flags: Sequence[bool], L: int, window: int = 500, step: int = 250) -> int:
    """bp span of the longest circular run of True windows."""
    flags = list(flags)
    if not any(flags):
        return 0
    if all(flags):
        return L
    m = len(flags)
    first_false = flags.index(False)
    best = cur = 0
    for x in range(m):
        if flags[(first_false + 1 + x) % m]:
            cur += 1
            best = max(best, cur)
        else:
            cur = 0
    return min(L, (best - 1) * step + window)


def minority_strand_run(seq: str, other: str, k: int = 15, window: int = 500, step: int = 250,
                        min_hits: int = 8) -> int:
    """Longest stretch (bp) of seq that matches `other` on the opposite strand while
    seq as a whole matches `other` on the same strand (both in output orientation)."""
    f = strand_window_flags(seq, other, k, window, step, min_hits)
    if f is None:
        return 0
    return longest_flag_run(f == 1, len(seq), window, step)


def _shared_unique_anchors(ref: str, q: str, k: int) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """Positions (in ref, in q) of the k-mers that occur exactly once in each sequence."""
    if len(ref) < k or len(q) < k:
        return None
    bad = np.uint64(0xFFFFFFFFFFFFFFFF)

    def unique(seq):
        c, _ = kmer_codes_positions(seq, k)
        pos = np.nonzero(c != bad)[0]
        codes, idx, cnt = np.unique(c[pos], return_index=True, return_counts=True)
        return codes[cnt == 1], pos[idx[cnt == 1]]

    cf, pf = unique(ref)
    cq, pq = unique(q)
    _, i_f, i_q = np.intersect1d(cf, cq, assume_unique=True, return_indices=True)
    if i_f.size == 0:
        return None
    return pf[i_f].astype(np.int64), pq[i_q].astype(np.int64)


def _signed(x: np.ndarray, L: int) -> np.ndarray:
    """Circular coordinates (or differences) taken in (-L/2, L/2]."""
    x = x % L
    return np.where(x <= L // 2, x, x - L)


def _nearest_disjoint(fi: np.ndarray, dist: np.ndarray, L: int, k: int, n: int) -> np.ndarray:
    """Indices of up to n anchors, closest first (by `dist`), whose k-mers do not overlap
    in ref (circular start positions fi at least k apart): overlapping anchors are one
    exact match, so counting them separately would let a single chance match of k+4 bp
    pass as 5 anchors."""
    kept: List[int] = []
    for a in np.argsort(dist, kind="stable"):
        p = fi[a]
        if all(min((p - fi[b]) % L, (fi[b] - p) % L) >= k for b in kept):
            kept.append(int(a))
            if len(kept) == n:
                break
    return np.asarray(kept, dtype=np.int64)


def _largest_cluster(d: np.ndarray, tol: int, min_n: int) -> Optional[Tuple[int, int]]:
    """(median, size) of the largest group of values within a 2*tol window, or None if
    it has fewer than min_n values."""
    if d.size < min_n:
        return None
    d = np.sort(d)
    hi = np.searchsorted(d, d + 2 * tol, side="right")
    cnt = hi - np.arange(d.size)
    a = int(np.argmax(cnt))
    if int(cnt[a]) < min_n:
        return None
    return int(np.median(d[a:hi[a]])), int(cnt[a])


def local_start_offset(ref: str, q: str, k: int = 15, window: int = 1500, n_near: int = 20,
                       tol: int = 25, min_anchors: int = 5) -> Optional[Tuple[int, int]]:
    """Offset of q's start relative to ref's start, from k-mer anchors near the starts.

    Both sequences are circular and in the same orientation (e.g. two outputs). Anchors
    are k-mers unique in both sequences. An anchor is local if it lies within `window`
    bp of ref's start (it then gives the position in q of ref's start, d = qi - fi) or of
    q's start (it gives minus the position in ref of q's start); each d is taken
    circularly in (-L/2, L/2]. Only the `n_near` non-overlapping anchors closest to
    either start are kept, so the estimate comes from the side of the cut nearest to it
    and is not shifted by length differences elsewhere on the circle (global diagonal
    voting projects anchors across the circle and then reports the length difference of,
    e.g., a control region). The offset is the median d of the largest cluster (d within
    +-tol bp) of those anchors; positive means q starts d bp before the base homologous
    to ref's start.

    Returns (offset, n_supporting_anchors), or None if fewer than `min_anchors`
    non-overlapping local anchors agree (no local evidence)."""
    an = _shared_unique_anchors(ref, q, k)
    if an is None:
        return None
    fi, qi = an
    Lf, Lq = len(ref), len(q)
    fs = _signed(fi, Lf)
    qs = _signed(qi, Lq)
    near_f = np.abs(fs) <= window
    near_q = np.abs(qs) <= window
    # anchor near ref's start: position in q of ref's start; else minus the position in
    # ref of q's start (the two agree when the anchor is near both starts)
    d = np.where(near_f, _signed(qi - fs, Lq), -_signed(fi - qs, Lf))
    loc = np.nonzero(near_f | near_q)[0]
    if loc.size < min_anchors:
        return None
    dist = np.minimum(np.where(near_f, np.abs(fs), window + 1),
                      np.where(near_q, np.abs(qs), window + 1))[loc]
    sel = loc[_nearest_disjoint(fi[loc], dist, Lf, k, n_near)]
    return _largest_cluster(d[sel], tol, min_anchors)


def flank_start_offsets(ref: str, q: str, k: int = 15, window: int = 1500, n_side: int = 10,
                        tol: int = 25, min_anchors: int = 3) -> Tuple[Optional[int], Optional[int]]:
    """Position in q of ref's start (as in local_start_offset), estimated separately from
    the anchors on the left (ref positions -window..-1) and on the right (0..window) of
    ref's start: the `n_side` non-overlapping anchors closest to the start on each side,
    median of their largest cluster (d within +-tol bp, at least `min_anchors`).

    A real displacement of q's start shifts both flanks alike, while a length change at
    or next to the cut makes them disagree. Returns (left, right); None for a side
    without enough evidence."""
    an = _shared_unique_anchors(ref, q, k)
    if an is None:
        return None, None
    fi, qi = an
    Lf, Lq = len(ref), len(q)
    fs = _signed(fi, Lf)
    d = _signed(qi - fs, Lq)
    out: List[Optional[int]] = []
    for side in (np.nonzero((fs < 0) & (fs >= -window))[0], np.nonzero((fs >= 0) & (fs <= window))[0]):
        sel = side[_nearest_disjoint(fi[side], np.abs(fs[side]), Lf, k, n_side)] if side.size else side
        c = _largest_cluster(d[sel], tol, min_anchors)
        out.append(None if c is None else c[0])
    return out[0], out[1]
