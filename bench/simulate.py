#!/usr/bin/env python3
"""Simulate a set of mitogenomes evolving along a random tree (AliSim, IQ-TREE 2).

A real mitogenome is used as the root sequence. A random Yule tree with n leaves
is scaled so that the mean root-to-tip distance equals DEPTH substitutions per site.
Sequences evolve under HKY+G with a mitochondrial-like transition bias and
indels (Zipfian sizes). AliSim writes the true alignment; leaves are degapped to
obtain the (un-rotated, un-flipped) reference sequences.

usage: simulate.py OUT_PREFIX N DEPTH SEED ROOT.fasta
writes OUT_PREFIX.tree.nwk, OUT_PREFIX.true.fasta (true alignment, leaves only)
       and OUT_PREFIX.ref.fasta (degapped leaves)
"""
import os
import random
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.abspath(__file__).rsplit("/bench/", 1)[0] + "/src")
from pandia.seqio import Record, read_fasta, write_fasta  # noqa: E402


def yule_tree(n, rng):
    """Random Yule tree; returns (newick-able nested structure)."""
    # nodes: [children, length]; grow by splitting random leaves with exponential waiting times
    leaves = [{"c": [], "t": 0.0}]
    root = leaves[0]
    t = 0.0
    while len(leaves) < n:
        t += rng.expovariate(len(leaves))
        leaf = leaves.pop(rng.randrange(len(leaves)))
        leaf["split"] = t
        a, b = {"c": [], "t": t}, {"c": [], "t": t}
        leaf["c"] = [a, b]
        leaves.extend([a, b])
    T = t + rng.expovariate(len(leaves))
    for i, lf in enumerate(leaves):
        lf["name"] = f"L{i + 1:03d}"

    def depth_list(nd, start):
        end = nd.get("split", T)
        nd["len"] = end - start
        for c in nd["c"]:
            depth_list(c, end)
    root["len"] = 0.0
    depth_list(root, 0.0)
    return root, T


def to_newick(nd, scale):
    if not nd["c"]:
        return f"{nd['name']}:{nd['len'] * scale:.8f}"
    return "(" + ",".join(to_newick(c, scale) for c in nd["c"]) + f"):{nd['len'] * scale:.8f}"


def iqtree_bin():
    for b in ("iqtree2", "iqtree3", "iqtree"):
        if shutil.which(b):
            return b
    sys.exit("iqtree2/iqtree not found")


def main():
    out, n, depth, seed, rootfa = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    rng = random.Random(seed)
    root, T = yule_tree(n, rng)
    height = T - root.get("split", 0.0)          # root-to-tip distance (ultrametric tree)
    nwk = "(" + ",".join(to_newick(c, depth / height) for c in root["c"]) + ");"
    with open(out + ".tree.nwk", "w") as fh:
        fh.write(nwk + "\n")
    rrec = read_fasta(rootfa)[0]
    d = tempfile.mkdtemp(prefix="alisim_")
    try:
        rf = os.path.join(d, "root.fa")
        seq = "".join(c if c in "ACGT" else "A" for c in rrec.seq.upper())
        with open(rf, "w") as fh:
            fh.write(f">ROOT\n{seq}\n")
        pre = os.path.join(d, "sim")
        cmd = [iqtree_bin(), "--alisim", pre, "-t", out + ".tree.nwk",
               "-m", "HKY{10}+F{0.32/0.26/0.13/0.29}+G4{0.4}",
               "--root-seq", f"{rf},ROOT", "--indel", "0.03,0.03",
               "--indel-size", "POW{1.7/40},POW{1.7/40}",
               "--seed", str(seed), "-af", "fasta", "--out-format", "fasta", "-redo", "-quiet"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            sys.exit("AliSim failed:\n" + r.stdout[-2000:] + r.stderr[-2000:])
        cands = [f for f in os.listdir(d) if f.startswith("sim") and f.endswith((".fa", ".fasta"))]
        aln = [f for f in cands if "unaligned" not in f]
        recs = read_fasta(os.path.join(d, aln[0]))
        recs = [x for x in recs if x.name.startswith("L")]
        # drop all-gap columns among leaves
        cols = [i for i in range(len(recs[0].seq)) if any(x.seq[i] != "-" for x in recs)]
        recs = [Record(x.name, x.name, "".join(x.seq[i] for i in cols)) for x in recs]
        write_fasta(out + ".true.fasta", recs, width=0)
        write_fasta(out + ".ref.fasta", [Record(x.name, x.name, x.seq.replace("-", "")) for x in recs])
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    main()
