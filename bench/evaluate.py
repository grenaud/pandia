#!/usr/bin/env python3
"""Evaluate rotated/oriented circular sequences against the ground truth.

usage: evaluate.py OUTPUT.fasta REF.fasta [--true-aln TRUE.fasta] [--msa] [--threads N] [--json out.json]

REF.fasta holds the un-rotated, un-flipped sequences (manipulate.py *.ref.fasta,
or the simulated leaves). For every output sequence we locate it in REF (or its
reverse complement) to get its orientation and the REF coordinate of its first base.

Metrics
  valid           output is an exact rotation of REF or of its reverse complement
  orient_acc      fraction of sequences in the modal orientation (after correcting
                  database records that are deposited in the minority orientation,
                  determined from stranded k-mer sharing with all other records)
  start_* (only with --true-aln) circular distance, in true-alignment columns,
                  between each sequence's start column and the consensus start column
  msa_*  (with --msa) MAFFT FFT-NS-2 alignment of the output: length, gap fraction,
                  weighted entropy (MstatX), and, with --true-aln, SP score (recall of
                  true homologous residue pairs)
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.abspath(__file__).rsplit("/bench/", 1)[0] + "/src")
from pandia.graph import locate, path_to_input  # noqa: E402
from pandia.kmers import KmerProfile, relative_strand  # noqa: E402
from pandia.seqio import read_fasta, vg_safe  # noqa: E402


def db_orientation(refs, k=11):
    """+1/-1 per record: orientation that agrees with the majority of other records."""
    profs = [KmerProfile(vg_safe(r.seq), k) for r in refs]
    n = len(refs)
    out = []
    for i in range(n):
        score = 0
        for j in range(n):
            if i == j:
                continue
            _, cis, trans = relative_strand(profs[j], profs[i])
            score += cis - trans
        out.append(1 if score >= 0 else -1)
    return out


def circ_dist(a, b, C):
    d = abs(a - b) % C
    return min(d, C - d)


def circ_medoid(vals, C):
    best, bc = None, None
    for c in vals:
        s = sum(circ_dist(c, v, C) for v in vals)
        if best is None or s < best:
            best, bc = s, c
    return bc


def col_maps(aln_recs):
    """name -> array mapping residue index -> alignment column."""
    out = {}
    for r in aln_recs:
        s = np.frombuffer(r.seq.encode(), dtype=np.uint8)
        out[r.name] = np.nonzero(s != ord("-"))[0]
    return out


def sp_score(true_cols, est_cols, names):
    """Fraction of truly homologous residue pairs that the estimate also aligns."""
    tot = hit = 0
    Ct = max(int(v.max()) for v in true_cols.values()) + 1
    Ce = max(int(v.max()) for v in est_cols.values()) + 1
    inv_t, inv_e = {}, {}
    for n in names:
        a = np.full(Ct, -1, np.int64)
        a[true_cols[n]] = np.arange(len(true_cols[n]))
        inv_t[n] = a
        b = np.full(Ce, -1, np.int64)
        b[est_cols[n]] = np.arange(len(est_cols[n]))
        inv_e[n] = b
    for x in range(len(names)):
        i = names[x]
        for y in range(x + 1, len(names)):
            j = names[y]
            bt = inv_t[j][true_cols[i]]
            be = inv_e[j][est_cols[i]]
            m = bt >= 0
            tot += int(m.sum())
            hit += int((m & (bt == be)).sum())
    return hit / tot if tot else float("nan")


def run_mafft(fasta, threads):
    r = subprocess.run(["mafft", "--retree", "2", "--maxiterate", "0", "--thread", str(threads), "--quiet", fasta],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-2000:])
    return r.stdout


def wentropy(aln_path, n_seqs):
    d = tempfile.mkdtemp()
    try:
        out = os.path.join(d, "o.txt")
        r = subprocess.run(["mstatx", "-s", "wentropy", "-g", "-n", str(n_seqs + 1), "-i", aln_path, "-o", out],
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(out):
            return float("nan")
        txt = open(out).read().split()
        return float(txt[-1]) if txt else float("nan")
    finally:
        shutil.rmtree(d, ignore_errors=True)


def evaluate(output, ref, true_aln=None, msa=False, threads=4):
    refs = read_fasta(ref)
    outs = {r.name: r.seq for r in read_fasta(output)}
    names = [r.name for r in refs]
    dbo = db_orientation(refs)
    res = {"n": len(refs), "per_seq": {}}
    strands, starts = {}, {}
    for r, o in zip(refs, dbo):
        s = outs.get(r.name)
        rec = {"valid": False}
        if s is not None and len(s) == len(r.seq):
            try:
                st, rr = locate(s, r.seq)
                st0 = path_to_input(0, st, rr, len(r.seq))
                strands[r.name] = (1 if st == "+" else -1) * o
                starts[r.name] = st0
                rec = {"valid": True, "strand": st, "start": st0, "db_orient": o}
            except ValueError:
                pass
        res["per_seq"][r.name] = rec
    res["valid"] = sum(v["valid"] for v in res["per_seq"].values()) / len(refs)
    if strands:
        vals = list(strands.values())
        modal = 1 if vals.count(1) >= vals.count(-1) else -1
        res["orient_acc"] = sum(1 for v in vals if v == modal) / len(refs)
    else:
        modal, res["orient_acc"] = 1, 0.0

    if true_aln:
        talns = read_fasta(true_aln)
        tcols = col_maps(talns)
        C = len(talns[0].seq)
        cols = {}
        for n, st0 in starts.items():
            if strands[n] == modal and n in tcols:
                cols[n] = int(tcols[n][st0])
        if cols:
            med = circ_medoid(list(cols.values()), C)
            errs = np.array([circ_dist(c, med, C) for c in cols.values()])
            res["start_err_median"] = float(np.median(errs))
            res["start_err_mean"] = float(errs.mean())
            # sequences in the wrong orientation or invalid count as failures
            res["start_within10"] = float((errs <= 10).sum() / len(refs))
            res["start_within100"] = float((errs <= 100).sum() / len(refs))
            for n, c in cols.items():
                res["per_seq"][n]["start_col"] = c
                res["per_seq"][n]["start_err"] = circ_dist(c, med, C)

    if msa:
        d = tempfile.mkdtemp()
        try:
            alnf = os.path.join(d, "aln.fa")
            with open(alnf, "w") as fh:
                fh.write(run_mafft(output, threads))
            aln = read_fasta(alnf)
            Lmsa = len(aln[0].seq)
            gaps = sum(r.seq.count("-") for r in aln)
            res["msa_len"] = Lmsa
            res["msa_len_ratio"] = Lmsa / float(np.mean([len(r.seq.replace("-", "")) for r in aln]))
            res["msa_gap_frac"] = gaps / float(Lmsa * len(aln))
            res["wentropy"] = wentropy(alnf, len(aln))
            if true_aln:
                # map estimated columns to REF residue coordinates
                ecols = {}
                for r in aln:
                    cols_out = np.nonzero(np.frombuffer(r.seq.encode(), dtype=np.uint8) != ord("-"))[0]
                    p = res["per_seq"].get(r.name, {})
                    if not p.get("valid"):
                        continue
                    L = len(cols_out)
                    idx = np.arange(L)
                    refpos = (p["start"] + idx) % L if p["strand"] == "+" else (p["start"] - idx) % L
                    arr = np.empty(L, np.int64)
                    arr[refpos] = cols_out
                    ecols[r.name] = arr
                common = [n for n in names if n in ecols and n in tcols]
                res["sp"] = sp_score({n: tcols[n] for n in common}, ecols, common) if len(common) > 1 else float("nan")
        finally:
            shutil.rmtree(d, ignore_errors=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("output")
    ap.add_argument("ref")
    ap.add_argument("--true-aln")
    ap.add_argument("--msa", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--json")
    a = ap.parse_args()
    res = evaluate(a.output, a.ref, a.true_aln, a.msa, a.threads)
    summ = {k: v for k, v in res.items() if k != "per_seq"}
    print(json.dumps(summ))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
