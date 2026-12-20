#!/usr/bin/env python
"""Compare the C++ ports (seqio, kmers, tree) with the Python reference package.

Runs tests/kmers_cli (built separately) and the same functions of src/pandia on benchmark
inputs, and counts comparisons and mismatches per function. Exit status 1 if any mismatch.

usage: compare_kmers.py --cli PATH/kmers_cli [--bench DIR] [--src DIR] [--work DIR]
                        [--cases N] [--all-orders] [--pairs N] [--seed S]
Build the driver with e.g.
  g++ -std=c++17 -O2 -Wall -Wextra -pthread -o kmers_cli tests/kmers_cli.cpp \
      src/util.cpp src/seqio.cpp src/kmers.cpp src/tree.cpp -lz
"""
from __future__ import annotations

import argparse
import collections
import gzip
import os
import random
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_SRC = os.path.normpath(os.path.join(HERE, "..", "..", "src"))
DEFAULT_BENCH = os.environ.get("PANDIA_BENCH_RUNS", os.path.normpath(os.path.join(HERE, "..", "..", "..", "bench_runs", "full_v3")))

stats = collections.OrderedDict()   # name -> [comparisons, mismatches]
examples = collections.defaultdict(list)
outcomes = collections.OrderedDict()  # batch function -> Counter of result kinds (coverage)


def check(name: str, ok: bool, detail: str = "") -> None:
    s = stats.setdefault(name, [0, 0])
    s[0] += 1
    if not ok:
        s[1] += 1
        if len(examples[name]) < 5:
            examples[name].append(detail)


def run(cli, *args) -> str:
    return subprocess.run([cli, *map(str, args)], check=True, capture_output=True, text=True).stdout


# ---------------------------------------------------------------- whole-set tests

def test_set(cli, case_dir, kmers, tree, seqio, np, sketch_too: bool, modes=("branch",)):
    """auto_k, distance matrix (bit-exact vs Python, %.6f vs pandia.distances.tsv), order
    and newick (vs Python and vs pandia.order.txt / pandia.tree.nwk)."""
    from pandia.pipeline import _rename_newick
    fa = os.path.join(case_dir, "input.fasta")
    recs = seqio.read_fasta(fa)
    names = [r.name for r in recs]
    lengths = [len(r.seq) for r in recs]
    k_py = kmers.auto_k(lengths)
    k_c = int(run(cli, "auto_k", fa).strip())
    check("auto_k", k_py == k_c, f"{case_dir}: py {k_py} c {k_c}")

    profiles = [kmers.KmerProfile(seqio.vg_safe(r.seq), k_py) for r in recs]
    D = kmers.distance_matrix(profiles)
    out = run(cli, "distances", fa, 0, 0, 4).split("\n")
    Dc = np.array([[float(x) for x in line.split("\t")] for line in out[1:] if line])
    n = len(recs)
    bad = int(np.sum(Dc != D)) + int(np.sum(np.signbit(Dc) != np.signbit(D)))
    stats.setdefault("distance (bit-exact vs Python)", [0, 0])
    stats["distance (bit-exact vs Python)"][0] += n * n
    stats["distance (bit-exact vs Python)"][1] += bad
    if bad:
        examples["distance (bit-exact vs Python)"].append(f"{case_dir}: {bad} entries differ")

    # against the file written by Python Pandia (%.6f)
    tsv = os.path.join(case_dir, "pandia", "pandia.distances.tsv")
    if os.path.exists(tsv):
        with open(tsv) as fh:
            lines = fh.read().rstrip("\n").split("\n")
        file_names = lines[0].split("\t")[1:]
        assert file_names == names, case_dir
        nd = 0
        maxdiff = 0.0
        for i, line in enumerate(lines[1:]):
            cells = line.split("\t")[1:]
            for j, cell in enumerate(cells):
                if f"{Dc[i, j]:.6f}" != cell:
                    nd += 1
                maxdiff = max(maxdiff, abs(float(cell) - Dc[i, j]))
        stats.setdefault("distance (%.6f string vs pandia.distances.tsv)", [0, 0])
        stats["distance (%.6f string vs pandia.distances.tsv)"][0] += n * n
        stats["distance (%.6f string vs pandia.distances.tsv)"][1] += nd
        check("distance (max |diff| <= 1e-6 vs pandia.distances.tsv)", maxdiff <= 1e-6, f"{case_dir}: {maxdiff}")

    if sketch_too:
        for s in (200, 1000):
            P = [kmers.KmerProfile(seqio.vg_safe(r.seq), k_py, s) for r in recs]
            Ds = kmers.distance_matrix(P)
            out = run(cli, "distances", fa, 0, s, 4).split("\n")
            Dsc = np.array([[float(x) for x in line.split("\t")] for line in out[1:] if line])
            bad = int(np.sum(Dsc != Ds))
            stats.setdefault("distance sketch (bit-exact vs Python)", [0, 0])
            stats["distance sketch (bit-exact vs Python)"][0] += n * n
            stats["distance sketch (bit-exact vs Python)"][1] += bad
            if bad:
                examples["distance sketch (bit-exact vs Python)"].append(f"{case_dir} s={s}: {bad}")

    if n >= 3:
        labels = [str(i) for i in range(n)]
        for mode in modes:
            leaves, root = tree.ladder_order(D, labels, mode)
            order_py = [names[int(x)] for x in leaves]
            nwk_py = _rename_newick(root, names)
            out = run(cli, "order", fa, mode).rstrip("\n").split("\n")
            order_c, nwk_c = out[:-1], out[-1]
            check(f"order ({mode}) vs Python", order_c == order_py, case_dir)
            check(f"newick ({mode}) vs Python", nwk_c == nwk_py, case_dir)
            if mode == "branch":
                of = os.path.join(case_dir, "pandia", "pandia.order.txt")
                tf = os.path.join(case_dir, "pandia", "pandia.tree.nwk")
                if os.path.exists(of):
                    with open(of) as fh:
                        check("order vs pandia.order.txt", fh.read().split() == order_c, case_dir)
                if os.path.exists(tf):
                    with open(tf) as fh:
                        check("newick vs pandia.tree.nwk", fh.read().strip() == nwk_c, case_dir)
    return recs, profiles, k_py


def test_conserved_origin(cli, fa, recs, profiles, k, kmers, seqio, rng):
    idxs = sorted(set([0, len(recs) - 1] + rng.sample(range(len(recs)), min(3, len(recs)))))
    for i in idxs:
        py = kmers.conserved_origin(seqio.vg_safe(recs[i].seq), [p for j, p in enumerate(profiles) if j != i], k)
        c = int(run(cli, "conserved_origin", fa, i).strip())
        check("conserved_origin", py == c, f"{fa}[{i}]: py {py} c {c}")


# ---------------------------------------------------------------- pair tests (batch)

def fmt_opt(v):
    return "None" if v is None else str(int(v))


def py_eval(fields, kmers, seqio):
    c = fields[0]
    if c == "frame_offset":
        r = kmers.frame_offset(fields[1], fields[2], int(fields[3]), int(fields[4]), int(fields[5]))
        return "None" if r is None else f"{r[0]} {r[1]} {r[2]}"
    if c == "flank":
        a, b = kmers.flank_start_offsets(fields[1], fields[2], int(fields[3]))
        return f"{fmt_opt(a)} {fmt_opt(b)}"
    if c == "local":
        r = kmers.local_start_offset(fields[1], fields[2], int(fields[3]))
        return "None" if r is None else f"{r[0]} {r[1]}"
    if c == "strand_flags":
        f = kmers.strand_window_flags(fields[1], fields[2], int(fields[3]))
        if f is None:
            return "None"
        s = "".join("+" if x > 0 else ("-" if x < 0 else "0") for x in f)
        return s or "EMPTY"
    if c == "relative_strand":
        k, s = int(fields[3]), int(fields[4]) or None
        r = kmers.relative_strand(kmers.KmerProfile(fields[1], k, s), kmers.KmerProfile(fields[2], k, s))
        return f"{r[0]} {r[1]} {r[2]}"
    if c == "longest_flag_run":
        return str(kmers.longest_flag_run([x == "1" for x in fields[1]], int(fields[2]), int(fields[3]),
                                          int(fields[4])))
    if c == "revcomp":
        return seqio.revcomp(fields[1])
    if c == "rotate":
        return seqio.rotate(fields[1], int(fields[2]))
    if c == "acgtn":
        return "".join(c if c in "ACGTN" else "N" for c in fields[1].upper().replace("U", "T"))
    raise ValueError(c)


def make_pair_lines(case_dir, recs, rng, npairs, seqio):
    """Pairs of real sequences, rotated and reverse-complemented at random, and pairs of
    Pandia outputs (same frame) shifted by small offsets (start checks)."""
    lines = []
    n = len(recs)
    seqs = [r.seq for r in recs]
    for _ in range(npairs):
        i, j = rng.randrange(n), rng.randrange(n)
        a = seqs[i]
        q = seqio.rotate(seqs[j], rng.randrange(len(seqs[j])))
        if rng.random() < 0.5:
            q = seqio.revcomp(q)
        if rng.random() < 0.2:
            q = q.lower()
        lines.append(["frame_offset", a, q, 15, 64, 20])
        lines.append(["frame_offset", a, q, 11, 64, 10])
        lines.append(["relative_strand", a, q, 15, 0])
        lines.append(["relative_strand", a, q, 11, 200])
        lines.append(["strand_flags", a, q, 15])
    outf = os.path.join(case_dir, "pandia", "pandia.fasta")
    if os.path.exists(outf):
        outs = [r.seq for r in seqio.read_fasta(outf)]
        for _ in range(npairs):
            i, j = rng.randrange(len(outs)), rng.randrange(len(outs))
            a = outs[i]
            shift = rng.choice([0, 0, rng.randint(-40, 40), rng.randint(-400, 400), rng.randint(-3000, 3000)])
            q = seqio.rotate(outs[j], shift)
            lines.append(["local", a, q, 15])
            lines.append(["flank", a, q, 15])
            lines.append(["strand_flags", a, q, 15])
            lines.append(["strand_flags", q, a, 11])
    # sequence helpers on IUPAC-rich random strings
    alpha = "ACGTUNRYKMSWBDHVacgtunrykmswbdhv-.XZ*"
    for _ in range(20):
        s = "".join(rng.choice(alpha) for _ in range(rng.randint(1, 200)))
        lines.append(["revcomp", s])
        lines.append(["rotate", s, rng.randint(-500, 500)])
        lines.append(["acgtn", s])
    for _ in range(50):
        m = rng.randint(1, 80)
        fl = "".join(rng.choice("0001") if rng.random() < 0.7 else rng.choice("01") for _ in range(m))
        lines.append(["longest_flag_run", fl, rng.randint(1000, 20000), 500, 250])
    lines.append(["longest_flag_run", "1" * 10, 3000, 500, 250])
    lines.append(["longest_flag_run", "0" * 10, 3000, 500, 250])
    return lines


def run_batch(cli, lines, work, kmers, seqio, tag):
    path = os.path.join(work, f"batch_{tag}.tsv")
    with open(path, "w") as fh:
        for f in lines:
            fh.write("\t".join(map(str, f)) + "\n")
    out = run(cli, "batch", path).split("\n")
    os.remove(path)  # batch files hold whole genomes: do not keep them
    for f, c in zip(lines, out):
        f = [str(x) for x in f]
        try:
            py = py_eval(f, kmers, seqio)
        except Exception as e:  # Python fails on some degenerate inputs: not compared
            stats.setdefault("(edge inputs where Python raises: skipped)", [0, 0])[0] += 1
            examples["(python raised)"].append(f"{f[0]} len {len(f[1])}: {type(e).__name__}") \
                if len(examples["(python raised)"]) < 3 else None
            continue
        name = f[0] + (f" k={f[3]}" if f[0] in ("frame_offset", "relative_strand", "strand_flags") else "")
        if f[0] == "relative_strand" and f[4] != "0":
            name += " sketch"
        check(name, py == c, f"{tag}: {f[0]} py={py[:80]} c={c[:80]}")
        kind = outcomes.setdefault(name, collections.Counter())
        if "None" in py:
            kind["None" if py.strip() == "None" or py == "None None" else "partly None"] += 1
        elif f[0] == "strand_flags":
            kind["has +1 window" if "+" in py else "no +1 window"] += 1
        elif f[0] in ("frame_offset", "relative_strand"):
            kind["strand " + py[0]] += 1
        else:
            kind["value"] += 1
    if len(out) - 1 != len(lines):
        check("batch line count", False, f"{tag}: {len(out) - 1} vs {len(lines)}")


# ---------------------------------------------------------------- degenerate inputs

def test_edge(cli, work, kmers, tree, seqio, np, rng):
    """Tiny sets (n = 1..6), identical sequences (zero distances, NJ ties), sequences
    shorter than k, N runs, all-N sequences."""
    from pandia.pipeline import _rename_newick
    base = "".join(rng.choice("ACGT") for _ in range(3000))

    def mutate(x, rate):
        return "".join(rng.choice("ACGT") if rng.random() < rate else c for c in x)

    sets = {
        "n1": [base],
        "n2": [base, mutate(base, 0.05)],
        "n3_identical": [base, seqio.rotate(base, 100), seqio.revcomp(base)],
        "n6_dups": [base, base, mutate(base, 0.1), base, seqio.revcomp(base), mutate(base, 0.1)],
        "n5_star": [mutate(base, 0.05) for _ in range(5)],
        "n4_unrelated": ["".join(rng.choice("ACGT") for _ in range(2000)) for _ in range(4)],
        "n4_nrun": [base[:1000] + "N" * 500 + base[1500:], base, "N" * 3000, mutate(base, 0.02)],
    }
    for tag, seqs in sets.items():
        fa = os.path.join(work, f"edge_{tag}.fasta")
        with open(fa, "w") as fh:
            for i, x in enumerate(seqs):
                fh.write(f">s{i}\n{x}\n")
        names = [f"s{i}" for i in range(len(seqs))]
        k = kmers.auto_k([len(x) for x in seqs])
        P = [kmers.KmerProfile(seqio.vg_safe(x), k) for x in seqs]
        D = kmers.distance_matrix(P)
        out = run(cli, "distances", fa, 0, 0, 3).split("\n")
        Dc = np.array([[float(x) for x in line.split("\t")] for line in out[1:] if line])
        check("edge: distances", Dc.shape == D.shape and bool(np.all(Dc == D))
              and bool(np.all(np.signbit(Dc) == np.signbit(D))), tag)
        for mode in ("branch", "height", "mean"):
            leaves, root = tree.ladder_order(D, [str(i) for i in range(len(seqs))], mode)
            out = run(cli, "order", fa, mode).rstrip("\n").split("\n")
            check("edge: order", out[:-1] == [names[int(x)] for x in leaves], f"{tag} {mode}")
            check("edge: newick", out[-1] == _rename_newick(root, names), f"{tag} {mode}: {out[-1]}")
        if len(seqs) >= 2:
            py = kmers.conserved_origin(seqio.vg_safe(seqs[0]), P[1:], k)
            check("edge: conserved_origin", py == int(run(cli, "conserved_origin", fa, 0).strip()), tag)
    lines = []
    tiny = ["A", "ACGT" * 3, "ACGTACGTACGTAC", "ACGTACGTACGTACG", "ACGTTGCAACGTTGCAAC", "N" * 40,
            "ACGTN" * 10, base[:20], base[:200], "NNNN" + base[:300] + "NNNN"]
    for a in tiny + [base]:
        for b in tiny + [base]:
            for k in (11, 15):
                lines.append(["frame_offset", a, b, k, 64, 1])
                lines.append(["local", a, b, k])
                lines.append(["flank", a, b, k])
                lines.append(["strand_flags", a, b, k])
                lines.append(["relative_strand", a, b, k, 0])
    run_batch(cli, lines, work, kmers, seqio, "edge")


# ---------------------------------------------------------------- FASTA I/O

def test_fasta_io(cli, work, fa, seqio):
    """read_fasta on plain, gzip, CRLF / CR line ends, odd spacing; write_fasta widths."""
    with open(fa) as fh:
        text = fh.read()
    variants = {
        "plain": text,
        "crlf": text.replace("\n", "\r\n"),
        "cr": text.replace("\n", "\r"),
        "spaces": "\n\n" + text.replace("\n>", "\n\n>  ").replace("A", "A ", 50) + "\n\n",
        "tabs": ">a\tdesc with  spaces \nAC GT\n\nac gt  \n>b\n>c x\nNNNN\n>\nACGT\n",
    }
    for tag, t in variants.items():
        p = os.path.join(work, f"io_{tag}.fasta")
        with open(p, "w", newline="") as fh:
            fh.write(t)
        paths = [p]
        pg = p + ".gz"
        with gzip.open(pg, "wt", newline="") as fh:
            fh.write(t)
        paths.append(pg)
        for path in paths:
            py = seqio.read_fasta(path)
            c = run(cli, "readfasta", path).split("\n")[:-1]
            cr = [tuple(c[i:i + 3]) for i in range(0, len(c), 3)]
            ok = len(cr) == len(py) and all(x == (r.name, r.description, r.seq) for x, r in zip(cr, py))
            check("read_fasta", ok, path)
    for width in (70, 60, 0):
        outc = os.path.join(work, f"io_w{width}.c.fasta")
        outp = os.path.join(work, f"io_w{width}.py.fasta")
        run(cli, "writefasta", fa, outc, width)
        seqio.write_fasta(outp, seqio.read_fasta(fa), width)
        with open(outc) as a, open(outp) as b:
            check("write_fasta", a.read() == b.read(), f"width {width}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", required=True)
    ap.add_argument("--bench", default=DEFAULT_BENCH)
    ap.add_argument("--src", default=DEFAULT_SRC)
    ap.add_argument("--work", default=None, help="scratch directory (default: a new temporary one)")
    ap.add_argument("--cases", type=int, default=0, help="also test N more random cases (0: fixed list only)")
    ap.add_argument("--all-orders", action="store_true", help="order/newick of the C++ code vs the files of every case")
    ap.add_argument("--pairs", type=int, default=12, help="random pairs per case")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--no-bench", action="store_true", help="skip the benchmark cases (edge and I/O tests only)")
    a = ap.parse_args()
    sys.path.insert(0, a.src)
    import numpy as np
    from pandia import kmers, seqio, tree
    if a.work is None:
        a.work = tempfile.mkdtemp(prefix="kmers_cli_")
    os.makedirs(a.work, exist_ok=True)
    rng = random.Random(a.seed)
    t0 = time.time()

    fixed = ["sim_n10_d0.02_shift_r0", "sim_n10_d0.2_shift_rc_r3", "sim_n50_d0.02_shift_r1",
             "sim_n50_d0.3_shift_r1", "sim_n50_d0.1_shift_rc_r0", "emp_animals10_shift_r0",
             "emp_apes6_shift_rc_r1", "emp_hominoidea_shift_rc_r2", "emp_mammals22_shift_rc_r0",
             "emp_mammalia_shift_r0", "emp_sarcopterygii_shift_rc_r0", "emp_suina_shift_partial_r1",
             "emp_tetrapoda_shift_r0", "emp_eutheria_shift_rc_r0", "emp_haplorrhini_shift_r0"]
    all_cases = sorted(d for d in os.listdir(a.bench) if os.path.isdir(os.path.join(a.bench, d)))
    cases = [c for c in fixed if c in all_cases]
    rest = [c for c in all_cases if c not in cases]
    cases += rng.sample(rest, min(a.cases, len(rest)))
    if a.no_bench:
        cases = []
    small = {"sim_n10_d0.02_shift_r0", "emp_apes6_shift_rc_r1", "emp_animals10_shift_r0", "sim_n10_d0.2_shift_rc_r3"}

    for ci, case in enumerate(cases):
        d = os.path.join(a.bench, case)
        fa = os.path.join(d, "input.fasta")
        modes = ("branch", "height", "mean") if ci % 3 == 0 else ("branch",)
        recs, profiles, k = test_set(a.cli, d, kmers, tree, seqio, np, case in small, modes)
        test_conserved_origin(a.cli, fa, recs, profiles, k, kmers, seqio, rng)
        lines = make_pair_lines(d, recs, rng, a.pairs, seqio)
        run_batch(a.cli, lines, a.work, kmers, seqio, case)
        print(f"[{time.time() - t0:6.1f}s] {case}: n={len(recs)} k={k}", file=sys.stderr)

    if a.all_orders:
        # C++ order/newick against the files of every benchmark case (no Python recompute)
        for case in all_cases:
            d = os.path.join(a.bench, case)
            of = os.path.join(d, "pandia", "pandia.order.txt")
            tf = os.path.join(d, "pandia", "pandia.tree.nwk")
            if not (os.path.exists(of) and os.path.exists(tf)):
                continue
            out = run(a.cli, "order", os.path.join(d, "input.fasta")).rstrip("\n").split("\n")
            with open(of) as fh:
                check("order vs pandia.order.txt (all cases)", fh.read().split() == out[:-1], case)
            with open(tf) as fh:
                check("newick vs pandia.tree.nwk (all cases)", fh.read().strip() == out[-1], case)

    test_edge(a.cli, a.work, kmers, tree, seqio, np, rng)
    test_fasta_io(a.cli, a.work, os.path.join(a.bench, "emp_mammalia_shift_r0", "input.fasta"), seqio)

    tot = mis = 0
    print(f"{'test':58s} {'compared':>9s} {'mismatch':>9s}")
    for name, (n, m) in stats.items():
        print(f"{name:58s} {n:9d} {m:9d}")
        tot += n
        mis += m
    print(f"{'TOTAL':58s} {tot:9d} {mis:9d}")
    print("outcome coverage of the pair tests:")
    for name, cnt in outcomes.items():
        print(f"  {name:30s} " + ", ".join(f"{k}: {v}" for k, v in sorted(cnt.items())))
    for name, ex in examples.items():
        for e in ex:
            print(f"  {'NOTE' if name.startswith('(') else 'MISMATCH'} {name}: {e}")
    print(f"elapsed {time.time() - t0:.1f} s", file=sys.stderr)
    return 1 if mis else 0


if __name__ == "__main__":
    sys.exit(main())
