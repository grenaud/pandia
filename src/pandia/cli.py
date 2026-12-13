"""Command-line interface: pandia -i IN.fasta -o PREFIX [options]

Writes PREFIX.fasta (rotated and oriented sequences), PREFIX.report.tsv, PREFIX.tree.nwk,
PREFIX.order.txt, PREFIX.distances.tsv, PREFIX.gfa and PREFIX.run.json.
"""
from __future__ import annotations

import argparse
import logging
import sys

from . import __version__
from .pipeline import Options, Pandia, check_prefix, output_paths


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="pandia",
        allow_abbrev=False,
        description="Rotate and reverse-complement circular genomes (mitogenomes, plasmids, "
                    "bacteria) so that they share one start and one orientation, ready for "
                    "multiple sequence alignment.")
    p.add_argument("-i", "--input", required=True, metavar="FASTA",
                   help="multi-FASTA of circular sequences (optionally .gz)")
    p.add_argument("-o", "--output", required=True, metavar="PREFIX",
                   help="output prefix, e.g. out/mito: writes out/mito.fasta, out/mito.report.tsv, ... "
                        "(the directory is created if missing)")
    p.add_argument("-t", "--threads", type=int, default=4)
    p.add_argument("--vg", help="vg binary: a path, or a name looked up on PATH (default: $PANDIA_VG if set, else vg "
                        "on PATH); a binary named here or in $PANDIA_VG must exist, there is no fallback")
    g = p.add_argument_group("guide tree")
    g.add_argument("-k", "--kmer", type=int, help="k-mer size for distances (default: automatic)")
    g.add_argument("--sketch", type=int, help="bottom-s sketch size (default: exact for < 500 kb)")
    g.add_argument("--ladder", choices=["branch", "height", "mean"], default="branch",
                   help="child ordering at each tree node (default: shorter branch first)")
    g.add_argument("--order", choices=["tree", "input"], default="tree",
                   help="order in which sequences are added to the graph")
    s = p.add_argument_group("start position")
    s.add_argument("--start", default="seed",
                   help="seed: start of the first (left-most) sequence, or of the first sequence of "
                        "the largest graph component if the seed cannot be aligned to the others "
                        "[default]; "
                        "ref:NAME: start/orientation of sequence NAME; "
                        "anchor: longest node shared once by the most sequences; "
                        "motif:FASTA: start of a gene/motif (e.g. tRNA-Phe, COX1, dnaA)")
    s.add_argument("--no-snap", action="store_true",
                   help="do not move the start to the nearest node shared by the most sequences "
                        "(all of them when such a node exists)")
    a = p.add_argument_group("graph alignment (vg giraffe)")
    a.add_argument("--min-k", type=int, default=19, help="minimizer k (default 19)")
    a.add_argument("--min-w", type=int, default=5, help="minimizer window (default 5)")
    a.add_argument("--preset", default="r10", help="giraffe parameter preset (default r10)")
    a.add_argument("--prerotate", choices=["auto", "always", "never"], default="auto")
    a.add_argument("--min-identity", type=float, default=0.5)
    def _batch(v):
        if v == "auto" or (v.isdigit() and int(v) >= 1):
            return v
        raise argparse.ArgumentTypeError("--batch must be 'auto' or a positive integer")

    a.add_argument("--batch", default="auto", type=_batch,
                   help="sequences aligned per graph index build: 'auto' (grows with the graph, "
                        "up to 8) or an integer; 1 = strictly sequential")
    def _nonneg(v):
        if v.isdigit():
            return int(v)
        raise argparse.ArgumentTypeError("--max-haplotypes must be a non-negative integer")

    a.add_argument("--max-haplotypes", type=_nonneg, default=16, metavar="N",
                   help="index only the N graph paths nearest to the sequences being aligned "
                        "(plus component seeds); keeps each round's cost flat on large inputs. "
                        "0 = all paths (default 16)")
    def _nonneg(what):
        def f(v):
            try:
                x = float(v)
            except ValueError:
                x = -1.0
            if 0 <= x < float("inf"):
                return x
            raise argparse.ArgumentTypeError(f"must be a non-negative number of {what}")
        return f

    a.add_argument("--giraffe-mem", type=_nonneg("GB"), default=None, metavar="GB",
                   help="cap on the resident memory of each vg giraffe call (Linux); a call that "
                        "exceeds it is killed and its sequences are retried one by one, a sequence "
                        "that still exceeds it is treated as unaligned there "
                        "(default: min(16, half the physical memory); 0 = no cap)")
    a.add_argument("--giraffe-timeout", type=_nonneg("seconds"), default=0.0, metavar="SEC",
                   help="wall-clock limit for each vg giraffe call, per sequence in the call; "
                        "handled like --giraffe-mem (default 0 = none)")
    o = p.add_argument_group("output")
    o.add_argument("--output-order", choices=["input", "tree"], default="input")
    o.add_argument("--keep-work", action="store_true",
                   help="keep intermediate vg files (in a temporary directory next to the outputs)")
    o.add_argument("--workdir", help="directory for intermediate files (kept)")
    p.add_argument("-v", "--verbose", action="count", default=0)
    p.add_argument("--version", action="version", version=f"pandia {__version__}")
    return p


def main(argv=None) -> int:
    parser = build_parser()
    a = parser.parse_args(argv)
    try:
        check_prefix(a.output, (a.input,))
    except ValueError as e:
        parser.error(str(e))
    logging.basicConfig(level=logging.DEBUG if a.verbose > 1 else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
    if a.output.lower().endswith((".fasta", ".fa", ".fna", ".gz")):
        logging.getLogger("pandia").warning(
            "-o is a prefix and the extensions are added: writes %s", output_paths(a.output)["fasta"])
    opts = Options(threads=a.threads, vg=a.vg, k=a.kmer, sketch=a.sketch, ladder=a.ladder, order=a.order,
                   start=a.start, min_k=a.min_k, min_w=a.min_w, preset=a.preset, prerotate=a.prerotate,
                   min_identity=a.min_identity, keep_work=a.keep_work, snap=not a.no_snap, batch=a.batch, output_order=a.output_order,
                   max_haplotypes=a.max_haplotypes, giraffe_mem_gb=a.giraffe_mem,
                   giraffe_timeout=a.giraffe_timeout,
                   workdir=a.workdir)
    res = Pandia(opts).run(a.input, a.output)
    paths = output_paths(a.output)
    n_unplaced = sum(not r.placed for r in res)
    flags = ("inversion", "lower confidence", "low confidence", "disagrees", "not rotated")
    flagged = [r.name for r in res if r.kmer_agrees == "NO" or any(f in r.note for f in flags)]
    print(f"pandia: {len(res)} sequences, {sum(r.strand == '-' for r in res)} reverse-complemented, "
          f"{n_unplaced} unplaced; output in {paths['fasta']}", file=sys.stderr)
    if flagged:
        print(f"pandia: check {paths['report']} for {len(flagged)} flagged sequence(s): {', '.join(flagged[:10])}",
              file=sys.stderr)
    return 0 if n_unplaced == 0 else 2


if __name__ == "__main__":
    sys.exit(main())
