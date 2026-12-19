#!/usr/bin/env python3
"""Write the list of real sequence pairs used by test_align (part b), with the Python
reference values needed to check the C++ aligner: Mash distance (kmers.mash_distance on
the benchmark's auto k) and kmers.frame_offset (strand, q0, votes; k=15, then k=11 with
min_votes=10 as Pandia._kmer_frame).

usage: align_pairs.py BENCH_DIR OUT.tsv [N_RANDOM] [SEED]

Columns: case, ref name, query name, label, D, fo_strand, fo_q0, fo_votes, fo_k, fo_d0
(fo_* = NA if frame_offset finds no evidence; fo_d0 = distance from ref position 0 of the
anchor whose diagonal gives q0, i.e. how far frame_offset extrapolates).
"""
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src"))
from pandia import kmers, seqio  # noqa: E402


def acgtn(s):
    s = s.upper().replace("U", "T")
    return "".join(c if c in "ACGT" else "N" for c in s)


NAMED = {
    "emp_sarcopterygii_shift_rc_r0": [
        ("OQ199620.1", "NC_005797.1", "macaque_vs_axolotl"),
        ("NC_070409.1", "NC_005797.1", "snake_vs_axolotl"),
        ("KY018919.1", "EU115993.1", "mouse_vs_toad"),
        ("NC_002073.3", "NC_018050.1", "turtle_vs_gecko"),
        ("NC_005797.1", "JN089398.1", "axolotl_vs_caecilian"),
    ],
    "emp_animals10_shift_rc_r0": [
        ("NC_001643.1", "NC_001804.1", "chimp_vs_coelacanth"),
        ("NC_008143.1", "NC_001804.1", "crocodile_vs_coelacanth"),
        ("NC_001804.1", "NC_001643.1", "coelacanth_vs_chimp"),
        ("NC_001643.1", "NC_006853.1", "chimp_vs_cow"),
    ],
    "emp_mammals22_shift_rc_r0": [
        ("LC726588.1", "GU189665.1", "human_vs_bonobo"),
        ("LC726588.1", "AJ421451.1", "human_vs_lemur"),
        ("LC726588.1", "KC572708.1", "human_vs_whale"),
    ],
    "emp_suina_shift_partial_r1": [
        ("AP003428.1", "GU147934.1", "query_with_3_inversions"),
        ("DQ409327.1", "MW534270.1", "query_with_2_inversions"),
        ("GU147934.1", "AP003428.1", "ref_with_3_inversions"),
    ],
}


def anchor_dist0(frame, q, k, fo):
    """Distance from frame position 0 of the anchor selected by kmers.frame_offset (same
    selection code: first anchor, in query order, of the winning bins closest to 0)."""
    import numpy as np
    strand, q0, _ = fo
    qq = q if strand == "+" else seqio.revcomp(q)
    ff, _ = kmers.kmer_codes_positions(frame, k)
    bad = np.uint64(0xFFFFFFFFFFFFFFFF)
    keep = ff != bad
    codes, idx, counts = np.unique(ff[keep], return_index=True, return_counts=True)
    uc = codes[counts == 1]
    up = np.arange(len(frame))[keep][idx[counts == 1]]
    qc, _ = kmers.kmer_codes_positions(qq, k)
    m = np.isin(qc, uc)
    qi = np.nonzero(m)[0]
    fi = up[np.searchsorted(uc, qc[qi])]
    Lf, Lq = len(frame), len(qq)
    back = fi <= Lf // 2
    diag = np.where(back, qi - fi, qi + (Lf - fi)) % Lq
    dist0 = np.where(back, fi, Lf - fi)
    sel = diag == q0
    return int(dist0[sel].min())


def frame_offset(a, b):
    fo = kmers.frame_offset(a, b, k=15)
    k = 15
    if fo is None:
        fo = kmers.frame_offset(a, b, k=11, min_votes=10)
        k = 11
    return fo, k


def main():
    bench, out = sys.argv[1], sys.argv[2]
    n_random = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
    rows = []
    for case, pairs in NAMED.items():
        recs = {r.name: acgtn(r.seq) for r in seqio.read_fasta(os.path.join(bench, case, "input.fasta"))}
        names = list(recs)
        kk = kmers.auto_k([len(s) for s in recs.values()])
        prof = {}

        def dist(x, y):
            for n in (x, y):
                if n not in prof:
                    prof[n] = kmers.KmerProfile(recs[n], kk)
            return kmers.mash_distance(kmers.jaccard(prof[x].canon, prof[y].canon), kk)

        todo = list(pairs)
        if case == "emp_sarcopterygii_shift_rc_r0":
            # closest and most distant pairs + a random sample of pairs
            allp = [(x, y) for i, x in enumerate(names) for y in names[i + 1:]]
            ds = [(dist(x, y), x, y) for x, y in allp]
            ds.sort()
            todo.append((ds[0][1], ds[0][2], "closest_pair"))
            todo.append((ds[-1][1], ds[-1][2], "most_distant_pair"))
            for x, y in rng.sample(allp, n_random):
                todo.append((x, y, "random"))
        for x, y, lab in todo:
            fo, k = frame_offset(recs[x], recs[y])
            d = dist(x, y)
            if fo is None:
                rows.append((case, x, y, lab, f"{d:.6f}", "NA", "NA", "NA", "NA", "NA"))
            else:
                d0 = anchor_dist0(recs[x], recs[y], k, fo)
                rows.append((case, x, y, lab, f"{d:.6f}", fo[0], str(fo[1]), str(fo[2]), str(k), str(d0)))
    with open(out, "w") as fh:
        fh.write("case\tref\tquery\tlabel\tD\tfo_strand\tfo_q0\tfo_votes\tfo_k\tfo_d0\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")


if __name__ == "__main__":
    main()
