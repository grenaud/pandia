"""Run anvi'o anvi-reorient-genomes (v9) on a multi-FASTA of circular genomes, as a benchmark tool.

anvi-reorient-genomes takes one FASTA file per genome (listed in a two-column fasta-txt) and
rotates and, where needed, reverse-complements every genome to match a reference genome. Without
--reference (as run here) it selects the reference automatically (fewest contigs, ties: largest
total length) and rotates it to a start conserved across the genomes. Genomes whose
reorientation fails get no output file; they are left out of the output, so that the evaluator
counts them as failures.

usage: anvio_reorient.py INPUT.fasta OUTPUT.fasta [--threads N] [--workdir DIR] [--exe PATH]
Writes OUTPUT.fasta (genomes in input order, original header lines) and, next to it,
anvio_status.tsv (name, status in the final report, number of output records) and anvio.log.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys


def read_fasta(path):
    recs = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                recs.append([line[1:], []])
            elif line and recs:
                recs[-1][1].append(line.strip())
    return [(h, "".join(s)) for h, s in recs]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("input")
    ap.add_argument("output")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--workdir", help="scratch directory (default: OUTPUT dir/anvio_work); removed at the end")
    ap.add_argument("--exe", default=os.environ.get("ANVIO_REORIENT", shutil.which("anvi-reorient-genomes")
                                                    or "anvi-reorient-genomes"))
    a = ap.parse_args()
    odir = os.path.dirname(os.path.abspath(a.output))
    work = os.path.abspath(a.workdir or os.path.join(odir, "anvio_work"))
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(os.path.join(work, "in"))
    recs = read_fasta(a.input)
    ids = [f"g{i:05d}" for i in range(len(recs))]   # anvi'o-safe genome names
    with open(os.path.join(work, "fasta.txt"), "w") as ft:
        ft.write("name\tpath\n")
        for gid, (h, s) in zip(ids, recs):
            p = os.path.join(work, "in", gid + ".fa")
            with open(p, "w") as fh:
                fh.write(f">{gid}\n{s}\n")
            ft.write(f"{gid}\t{p}\n")
    log = os.path.join(odir, "anvio.log")
    with open(log, "w") as lf:
        rc = subprocess.call([a.exe, "--fasta-txt", os.path.join(work, "fasta.txt"), "-o", os.path.join(work, "out"),
                              "--skip-visualizing-alignments", "--threads", str(a.threads)],
                             stdout=lf, stderr=subprocess.STDOUT)
    # status per genome from the final report ("Trustworthy", "Somewhat OK", "Not trustworthy", "Failed")
    status, cur = {}, None
    text = open(log, errors="replace").read()
    rep = text[text.find("FINAL REPORT"):] if "FINAL REPORT" in text else ""
    for line in rep.splitlines():
        m = re.match(r"\s*(Trustworthy|Somewhat OK|Not trustworthy|Failed)\s*\.+:", line)
        if m:
            cur = m.group(1)
            continue
        m = re.match(r"\s*-\s*(g\d{5})\b", line)
        if m and cur:
            status[m.group(1)] = cur
    n_written = 0
    with open(a.output, "w") as out, open(os.path.join(odir, "anvio_status.tsv"), "w") as st:
        st.write("name\tstatus\tn_records\n")
        for gid, (h, s) in zip(ids, recs):
            p = os.path.join(work, "out", gid + ".fa")
            got = read_fasta(p) if os.path.exists(p) else []
            st.write(f"{h.split()[0]}\t{status.get(gid, 'NA')}\t{len(got)}\n")
            if len(got) == 1:          # a genome cut into several records is not a rotation: left out
                out.write(f">{h}\n")
                seq = got[0][1]
                for i in range(0, len(seq), 70):
                    out.write(seq[i:i + 70] + "\n")
                n_written += 1
    shutil.rmtree(work, ignore_errors=True)
    print(f"anvi-reorient-genomes rc={rc}; {n_written}/{len(recs)} genomes written", file=sys.stderr)
    sys.exit(rc if n_written == 0 else 0)


if __name__ == "__main__":
    main()
