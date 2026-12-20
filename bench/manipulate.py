#!/usr/bin/env python3
"""Apply seeded rotations / reverse complements to a set of circular sequences
and record the ground truth.

modes
  shift          random rotation of every sequence
  shift_rc       random rotation, then reverse complement with p=0.5
  shift_partial  1-5 random segments (200-3000 bp, at most 25% of the genome in total)
                 reverse-complemented in place
                 (in half of the sequences), then random rotation and RC with p=0.5

The truth table gives, for every sequence, the original (database) coordinate of
the manipulated sequence's first base and whether it was reverse-complemented:
   manipulated = rotate(orig', offset)            if rc == 0
   manipulated = revcomp(rotate(orig', offset))   if rc == 1
where orig' is the original with the partial inversions applied (same length).

usage: manipulate.py IN.fasta OUT_PREFIX MODE SEED
writes OUT_PREFIX.fasta, OUT_PREFIX.truth.tsv and OUT_PREFIX.ref.fasta (orig')
"""
import os
import random
import sys

sys.path.insert(0, os.path.abspath(__file__).rsplit("/bench/", 1)[0] + "/src")
from pandia.seqio import Record, read_fasta, revcomp, rotate, write_fasta  # noqa: E402


def partial(seq, rng):
    L = len(seq)
    segs = []
    budget = int(0.25 * L)               # at most a quarter of the genome is inverted
    for _ in range(rng.randint(1, 5)):
        for _try in range(100):
            ln = rng.randint(200, 3000)
            if sum(y - x for x, y in segs) + ln > budget:
                continue
            a = rng.randrange(0, L - ln)
            b = a + ln
            if all(b <= x or a >= y for x, y in segs):
                segs.append((a, b))
                break
    s = seq
    for a, b in segs:
        s = s[:a] + revcomp(s[a:b]) + s[b:]
    return s, sorted(segs)


def main():
    inp, out, mode, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    rng = random.Random(seed)
    recs = read_fasta(inp)
    man, ref, rows = [], [], []
    for i, r in enumerate(recs):
        s = r.seq
        segs = []
        if mode == "shift_partial" and rng.random() < 0.5:
            s, segs = partial(s, rng)
        off = rng.randrange(len(s))
        rc = mode in ("shift_rc", "shift_partial") and rng.random() < 0.5
        t = rotate(s, off)
        if rc:
            t = revcomp(t)
        man.append(Record(r.name, r.description, t))
        ref.append(Record(r.name, r.description, s))
        rows.append((r.name, len(s), off, int(rc), ";".join(f"{a}-{b}" for a, b in segs) or "."))
    write_fasta(out + ".fasta", man)
    write_fasta(out + ".ref.fasta", ref)
    with open(out + ".truth.tsv", "w") as fh:
        fh.write("name\tlength\toffset\trc\tinversions\n")
        for row in rows:
            fh.write("\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main()
