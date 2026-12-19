# Pandia

[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.17.774946-b31b1b.svg)](https://doi.org/10.64898/2026.12.17.774946)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25398849.svg)](https://doi.org/10.5281/zenodo.25398849)

> **Version 1.0.0** is a self-contained C++ program (directory [`cpp/`](cpp/README.md)) that no longer
> needs vg: it depends only on the C++ standard library and zlib. The description below is of the
> earlier Python/vg version 0.1.0. See [CHANGELOG.md](CHANGELOG.md).

Pandia rotates and reverse-complements a set of circular genomes (mitogenomes, plasmids,
bacterial chromosomes) so that they all start at the same homologous position and are in the
same orientation. Database records of circular genomes are linearized at arbitrary positions
and deposited on either strand, which breaks multiple sequence alignment (MSA). Pandia orders
the genomes with an alignment-free k-mer guide tree, builds a variation graph progressively
with [vg](https://github.com/vgteam/vg), and cuts every genome at the position homologous to a
common start. The output is a FASTA file ready to be passed to an MSA tool.

![Pandia overview: input genomes cut at arbitrary positions and on either strand are ordered by a k-mer tree, added one by one to a vg graph, and written out with one common start and strand.](docs/overview.svg)

**Scope.** Pandia rotates, flips and writes FASTA ready for MSA; it does not compute the MSA
itself. Align its output with the tool of your choice (MAFFT, MUSCLE, Clustal Omega, ...).

## Method

1. **k-mer profiles of both strands.** Each genome is treated as circular (its first k-1
   bases are appended before k-mers are extracted) and k-mers are canonicalized (the smaller
   of a k-mer and its reverse complement), so the profile depends neither on where the record
   was cut nor on the strand it was deposited on. k is chosen from the median genome length
   (Mash rule) unless set with `-k`; inputs longer than 500 kb use bottom-s sketches.
2. **Mash distance** between every pair of profiles.
3. **Neighbor joining** tree from the distance matrix, **midpoint rooted**.
4. **Ladderization.** At every internal node the child on the shorter branch is placed on
   the left, recursively. The left-to-right leaf order is the order in which genomes are added
   to the graph, so each genome is added after its close relatives.
5. **Seed graph.** The leftmost genome (the seed) is linearized at its most conserved window
   (the region whose k-mers are shared by the most other genomes) for inputs under 500 kb, and
   kept as cut in the input otherwise; it is turned into a graph with `vg construct` and
   closed with `vg circularize`.
6. **Progressive alignment.** The remaining genomes are aligned to the current graph with
   `vg giraffe`, in tree order and in small batches, and added with `vg augment`. Before
   alignment, each genome is rotated and oriented into the graph frame by k-mer voting against
   its closest relative already in the graph.
7. **Haplotype-subset indexing.** On large inputs, the giraffe index of each round is built
   only from the graph paths nearest to the genomes being aligned (plus the seed of every
   graph component), which keeps the cost of each round roughly constant
   (`--max-haplotypes`).
8. **Retry ladder.** Alignments that are clipped (for example at the circular junction) are
   realigned after rotating the genome to the seed origin; poor or partial alignments are
   retried with increasingly sensitive minimizers ((k, w) = (19, 5), then (15, 3), then
   (13, 2)), and high-identity partial alignments go straight to the most sensitive setting. A
   genome that still cannot be aligned founds a new, disconnected graph component, whose
   start is later tied to the main component by k-mer voting.
9. **Cut at a common start.** The start (by default the start of the seed, moved to the
   nearest node shared by the most genomes, all of them when such a node exists) is projected through the graph onto the path of every
   genome. The original input sequence is then rotated and, if needed, reverse-complemented,
   so N and IUPAC ambiguity codes are preserved in the output.
10. **Quality control.** Every output is checked against its closest relatives by k-mer
    voting (orientation, start offset, partial inversions); disagreements are flagged in
    the report (`PREFIX.report.tsv`). The start offset (`kmer_start_diff`) is estimated from
    k-mer anchors near the start, not across the whole circle; when no close relative has
    such local evidence, the start is not checked: `kmer_start_diff` is `NA`, the note reads
    "start not checked (no local k-mer evidence near the start)", and it is not flagged.

## Installation

Pandia needs Python >= 3.8, numpy, and the **vg v1.79.0** binary (other versions are
untested). Download vg from the
[vg v1.79.0 release](https://github.com/vgteam/vg/releases/tag/v1.79.0), make it executable,
and either put it on your `PATH`, set `PANDIA_VG=/path/to/vg`, or pass `--vg /path/to/vg`.

```
pip install git+https://github.com/grenaud/pandia
pandia --version
```

For development:

```
git clone https://github.com/grenaud/pandia
cd pandia
pip install -e '.[test]'
pytest tests
```

## Quick start

The repository includes a small test set, `examples/apes6.fasta`: the complete mitogenomes of
six great apes (two bonobos, a chimpanzee, two gorillas and an orangutan; accessions in
`bench_data/empirical/apes6.json`). Each genome was rotated to a random start and three of them
were reverse-complemented (`python bench/manipulate.py bench_data/empirical/apes6.fasta examples/apes6 shift_rc 20`,
after downloading the accessions with `bench/fetch.py` as in [Reproducing the benchmark](#reproducing-the-benchmark)).
`examples/apes6.truth.tsv` gives, for every genome, the database coordinate of its first base
(`offset`) and whether it was reverse-complemented (`rc`).

```
git clone https://github.com/grenaud/pandia
cd pandia
pip install .
wget -O vg https://github.com/vgteam/vg/releases/download/v1.79.0/vg && chmod +x vg
export PANDIA_VG=$PWD/vg
pandia -i examples/apes6.fasta -o quickstart/apes6 -t 4
```

The run takes about 12 s and 0.4 GB of memory with 4 threads, and ends with

```
pandia: 6 sequences, 3 reverse-complemented, 0 unplaced; output in quickstart/apes6.fasta
```

In the input, the genomes start at unrelated positions:

```
$ awk '/^>/{name=substr($1,2); getline; print substr($0,1,40), name}' examples/apes6.fasta
TGTTTAACCTAAATTTCTATAAGATCATTAGTATGAAAGG GU189665.1
TTACTGAAGGAGAGTCTGAACTAGTCTCAGGCTTCAACAT JN191188.1
GATTATGATAGGCATTACTATGAAGAAAATTATTACGAAC KF914214.1
CCAACATACTCGGATTCTACCCTGACATTATACACCGCTC KU308539.1
CTGCGGCGTATTCAGTGTTAAAGCCCGAAACTAGTTCGGA NC_002083.1
TAATGCACAGCACCACAAATGTCCGATCACCTGTAACACA NC_011120.1
```

In the output, they all start at the position homologous to the start of the seed
(JN191188.1, the first genome added to the graph), on the same strand:

```
$ awk '/^>/{name=substr($1,2); getline; print substr($0,1,40), name}' quickstart/apes6.fasta
TTACTGAAGGAGAATCCGAACTAGTCTCAGGCTTCAACAT GU189665.1
TTACTGAAGGAGAGTCTGAACTAGTCTCAGGCTTCAACAT JN191188.1
TCGCTGAAGGAGAATCTGAACTGGTCTCAGGCTTTAATAT KF914214.1
TTACTGAAGGAGAATCTGAACTAGTCTCAGGCTTTAACAT KU308539.1
TCACCGAAGGAGAATCCGAACTAGTTTCGGGCTTTAACAC NC_002083.1
TCGCTGAAGGAGAATCTGAACTAGTCTCAGGCTTTAATAT NC_011120.1
```

The report gives, for every genome, the strand (`-` = reverse-complemented by Pandia) and the
cut (the input coordinate of the first output base). The three genomes marked `-` are the three
with `rc` = 1 in `examples/apes6.truth.tsv`, and the k-mer checks agree with every placement:

```
$ cut -f1,5-7,17,19 quickstart/apes6.report.tsv | column -t
name         placed  strand  cut   kmer_agrees  kmer_start_diff
GU189665.1   True    -       1624  yes          0
JN191188.1   True    +       0     yes          0
KF914214.1   True    -       2226  yes          0
KU308539.1   True    +       6559  yes          0
NC_002083.1  True    -       53    yes          0
NC_011120.1  True    +       4190  yes          0
```

The output is ready for MSA, for example
`mafft --auto quickstart/apes6.fasta > quickstart/apes6.aln.fasta`.

## Usage

```
pandia -i genomes.fasta -o out/mito -t 8
```

The input (`-i`) is a multi-FASTA file (optionally gzipped) of circular sequences with unique
names, each at least 100 bp long. `-o` is an output prefix: the directory part (`out/`) is
created if missing, and every output file name starts with the prefix (see
[Output files](#output-files)). The rotated and oriented genomes are written to
`out/mito.fasta`, in input order by default. Pandia exits with status 2 if some sequence could
not be placed in the graph; those sequences are still written, rotated by k-mer voting when the
evidence allows (otherwise only oriented or left as is), and flagged in `out/mito.report.tsv`.

Then align, for example:

```
mafft --auto out/mito.fasta > aligned.fasta
```

### Command-line options

| Option | Default | Description |
|---|---|---|
| `-i`, `--input FASTA` | (required) | multi-FASTA of circular sequences (optionally `.gz`) |
| `-o`, `--output PREFIX` | (required) | output prefix, e.g. `out/mito`: writes `out/mito.fasta`, `out/mito.report.tsv`, ... (the directory is created if missing) |
| `-t`, `--threads THREADS` | 4 | number of threads given to vg |
| `--vg VG` | `$PANDIA_VG`, else `vg` on `PATH` | vg binary (a path, or a name looked up on `PATH`); a binary named by `--vg` or `PANDIA_VG` must exist, with no fallback to another vg |
| `-v`, `--verbose` | off | give twice (`-vv`) for debug logging |
| `--version` | | print the version and exit |
| `-h`, `--help` | | print the help and exit |
| **Guide tree** | | |
| `-k`, `--kmer KMER` | automatic | k-mer size for distances |
| `--sketch SKETCH` | exact; 20000 if a sequence is longer than 500 kb | bottom-s sketch size |
| `--ladder {branch,height,mean}` | `branch` | child ordering at each tree node: by branch length (shorter first), by branch length plus subtree height, or by branch length plus mean subtree depth |
| `--order {tree,input}` | `tree` | order in which sequences are added to the graph |
| **Start position** | | |
| `--start START` | `seed` | `seed`, `ref:NAME`, `anchor` or `motif:FASTA` (see [Start-position modes](#start-position-modes)) |
| `--no-snap` | off | do not move the start to the nearest node shared by the most sequences (all of them when such a node exists) |
| **Graph alignment (vg giraffe)** | | |
| `--min-k MIN_K` | 19 | minimizer k |
| `--min-w MIN_W` | 5 | minimizer window |
| `--preset PRESET` | `r10` | giraffe parameter preset |
| `--prerotate {auto,always,never}` | `auto` | `auto`: k-mer pre-orientation, and clipped alignments are realigned after rotating the sequence to the seed origin; `always`: this second pass for every alignment; `never`: neither |
| `--min-identity MIN_IDENTITY` | 0.5 | minimum identity for an alignment to be used |
| `--batch BATCH` | `auto` | sequences aligned per graph index build: `auto` (grows with the graph, up to 8) or an integer; 1 = strictly sequential |
| `--max-haplotypes N` | 16 | index only the N graph paths nearest to the sequences being aligned (plus component seeds); 0 = all paths |
| `--giraffe-mem GB` | min(16, half the physical memory) | cap on the resident memory of each `vg giraffe` call (Linux; see [Giraffe failures](#giraffe-failures)); 0 = no cap |
| `--giraffe-timeout SEC` | 0 (none) | wall-clock limit for each `vg giraffe` call, per sequence in the call (see [Giraffe failures](#giraffe-failures)) |
| **Output** | | |
| `--output-order {input,tree}` | `input` | order of the sequences in `PREFIX.fasta` |
| `--keep-work` | off | keep intermediate vg files (in a temporary directory next to the outputs, `PREFIX.pandia_tmp_*`; its path is logged) |
| `--workdir WORKDIR` | temporary directory next to the outputs, deleted at the end | directory for intermediate files (kept) |

### Output files

For `-o PREFIX`:

| File | Content |
|---|---|
| `PREFIX.fasta` | the input sequences, rotated and reverse-complemented where needed (names and descriptions unchanged) |
| `PREFIX.report.tsv` | one row per sequence: tree order, whether it was placed in the graph, strand (`-` = reverse-complemented), cut (0-based input coordinate of the first output base), alignment identity and aligned fraction, giraffe passes and minimizer k of the alignment used, graph component, k-mer strand and start checks, and notes/flags |
| `PREFIX.tree.nwk` | midpoint-rooted, ladderized neighbor-joining guide tree (Newick; not written for fewer than three sequences or with `--order input`) |
| `PREFIX.order.txt` | order in which the sequences were added to the graph |
| `PREFIX.distances.tsv` | pairwise Mash distance matrix |
| `PREFIX.gfa` | final variation graph (GFA) |
| `PREFIX.run.json` | Pandia and vg versions, options, run time, vg timings, and summary counts |

### Start-position modes

- `--start seed` (default): the start and orientation of the seed (the leftmost genome of
  the ladderized tree). If the seed is not in the largest graph component, the founder of the
  largest component is used instead. The start is moved to the nearest node shared by the
  most sequences (all of them when such a node exists) unless `--no-snap` is given.
- `--start ref:NAME`: the start and orientation of the sequence named `NAME`. The start is
  moved to the nearest node shared by the most sequences only if that is at most 100 bp away.
- `--start anchor`: the start of the longest graph node shared once by the most sequences
  (all of them when such a node exists).
- `--start motif:FASTA`: the start of a gene or motif (for example tRNA-Phe or COX1 for
  mitogenomes, dnaA for bacterial chromosomes), given as the first sequence of `FASTA`. The
  motif is aligned to the final graph; the output starts at its first base, on its strand
  (snapping as for `ref:`).

### Giraffe failures

On rare inputs `vg giraffe` can need far more memory than usual for one sequence: a chain of
seeds that links positions on both sides of the circular junction makes giraffe unroll the
cyclic graph into a huge acyclic one before aligning (one such call reached 25.5 GB before the
kernel killed it). Pandia bounds this in two ways. Each dynamic-programming fill is capped at
1e9 cells (`vg giraffe --max-dp-cells`; the long-read presets allow 8e9, and vg's banded
global aligner was measured at ~1.7 bytes per cell, ~14 GB at 8e9). The cap was chosen
empirically: it refuses some very large X-drop tail alignments (65 on the 136 sarcopterygian
mitogenomes as deposited) without making the resulting MSA worse than with the presets'
limit. Each giraffe call is also watched: if its resident memory exceeds `--giraffe-mem`
(checked every 0.2 s from `/proc`, so only on Linux), it is killed. The cap applies to
resident memory, not to the address space, which giraffe reserves in proportion to its
threads. It prevents memory exhaustion but not long run times: a call that runs for a long
time at modest memory is only stopped by `--giraffe-timeout`, which is off by default.

If a giraffe call fails (non-zero exit, killed, or over one of these limits), Pandia does not
stop. Each sequence of the failed call is retried once in its own call; a sequence whose own
call also fails has no alignment at that step, so the usual retries apply (more sensitive minimizers,
then a later round, and finally a new graph component). Such sequences get a `WARNING` in the
log and a note in `PREFIX.report.tsv` (`vg giraffe failed on this sequence N time(s) ...`),
and `PREFIX.run.json` counts the failures (`n_giraffe_failures`) and the tails or connections
giraffe declined to align because of the cell cap (`n_giraffe_dp_limit_warnings`). If every
sequence of a call fails on its own and giraffe also fails on a piece of the seed sequence,
which always aligns, the problem is not the input (for example a broken vg binary, a full
disk, or a limit set too low) and Pandia stops with vg's error.

## Reproducing the benchmark

The benchmark compares Pandia with [MARS](https://github.com/lorrainea/MARS), which must be
installed separately (`mars` on `PATH`). It also needs vg v1.79.0, IQ-TREE 2 (AliSim, for the
simulations), MAFFT and MstatX (for the evaluation), GNU time (`/usr/bin/time`), and
matplotlib (for the figures). Run everything from the repository root.

Inputs in `bench_data/`:

- `sim_root.fasta`: the root mitogenome of the simulations (NC_000845.1, *Sus scrofa*).
- `empirical/*.json`: the accession lists of the empirical datasets. The FASTA files are not
  tracked; download exactly these accessions from NCBI with

  ```
  python bench/fetch.py bench_data/empirical --from-json bench_data/empirical
  ```

Benchmark plans are in `bench/` (`plan_pilot.json`, `plan_full.json`, `plan_scaling.json`).
Relative input paths in a plan are resolved against `--data-dir` (default: the repository
root). Each case gets a directory in the run directory (for example
`bench_runs/full/<case_id>/`) with the input, the truth, the Pandia outputs (Pandia is run as
`pandia -i input.fasta -o <case_id>/pandia/pandia`, so `pandia/pandia.fasta`,
`pandia/pandia.report.tsv`, ...), the MARS output (`mars/rotated.fasta`) and the evaluations.
Re-running a plan resumes where it stopped.

```
python bench/run_benchmark.py bench/plan_full.json bench_runs/full --jobs 2 --threads 4
python bench/run_benchmark.py bench/plan_scaling.json bench_runs/scaling --jobs 1 --threads 4
python bench/run_benchmark.py bench/plan_full.json bench_runs/full_v3 --tools pandia --jobs 2 --threads 4
python bench/run_benchmark.py bench/plan_scaling.json bench_runs/scaling_v3 --tools pandia --jobs 1 --threads 4
python bench/run_benchmark.py bench/plan_full.json bench_runs/mars_rerun --tools mars --jobs 2 --threads 4 \
    --only '^emp_(sarcopterygii_shift_r0|sarcopterygii_shift_rc_r0|eutheria_shift_rc_r0|tetrapoda_shift_r0)$'
```

Use `--jobs 1` for timing-quality runs. `--tools pandia` runs only Pandia (for example into a
new output directory after a code change), and `--vg` sets the vg binary. The third command is
the Pandia-only rerun with the final code: the summaries and figures below read Pandia results
from it (`--pandia-run`), and MARS results and the raw-input baseline from `bench_runs/full`. The
fourth reruns the scaling plan with the final code (`--scaling-pandia-run`; MARS is taken from
`bench_runs/scaling`). The fifth repeats the four MARS runs of `bench_runs/full` that overlapped
other runs; their results replace those of `bench_runs/full` (`--mars-rerun`).

Summaries and figures (defaults shown):

```
python analysis/summarize.py --pandia-run bench_runs/full_v3 --mars-run bench_runs/full \
    --mars-rerun bench_runs/mars_rerun
python analysis/pairwise_identity.py --run bench_runs/full
python analysis/figures.py --pandia-run bench_runs/full_v3 --mars-run bench_runs/full \
    --mars-rerun bench_runs/mars_rerun --scaling-run bench_runs/scaling \
    --scaling-pandia-run bench_runs/scaling_v3 -o figures
```

## Citation

If you use Pandia, please cite the preprint:

> Alexandra Balicki\*, André Jørgensen\*, Nicola Alexandra Vogel, Joshua D. Rubin, Peter Wad Sackett,
> Gabriel Renaud. Pandia: rotating and orienting circular genomes for
> multiple sequence alignment by progressive variation-graph alignment.
> bioRxiv (2026). https://doi.org/10.64898/2026.12.17.774946
>
> Software archive (v0.1.0): https://doi.org/10.5281/zenodo.25398849
>
> \*Equal contribution.

## License

MIT; see [LICENSE](LICENSE).
