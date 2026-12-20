# Benchmark of the graph version (0.2.0-dev, branch `graph`)

Commit benchmarked: 610c0db (0.2.0-dev, the in-house variation graph). Run on 2026-12-20, 8-CPU host,
`-t 4`, one job at a time. Before the start, no other heavy process was running: load average 0.9 to 1.3,
coming from idle interactive sessions. While the benchmark ran, the load average was 1.8 to 2.2.

## Summary

- **Accuracy.** The graph version orients every sequence correctly in all 142 main cases and all 80
  held-out cases (0.1.0 also orients every sequence of the main cases correctly). Mean start error on the
  simulations is 0.02 bp (0.1.0: 0.09 bp).
  - Per-case ranking (orientation first, then entropy, with differences of 5e-4 or less counted as ties):
    - against 0.1.0: 7 wins, 130 ties, 5 losses;
    - against circuclust (id 0.5): 10 wins, 127 ties, 5 losses;
    - against MARS: 76 wins, 66 ties, 0 losses;
    - against anvi'o: 65 wins, 75 ties, 2 losses.
- **Speed (main, 142 cases).** Total 263.3 s, median 1.07 s per case; 8 to 21 s on the 7 largest
  empirical sets (111 to 136 mitogenomes).
  - It is 4.4x faster than circuclust in total (3.75x median per case), 46x faster than 0.1.0 (32x median)
    and 338x faster than MARS (197x median).
- **Peak memory.** Median 31 MB, max 291 MB (emp_sarcopterygii). For comparison, circuclust peaks at
  2.6 GB and 0.1.0 at 1.4 GB.
- **Worse than 0.1.0.** In 5 empirical cases the entropy is higher by more than 5e-4, by at most 0.002
  (emp_sarcopterygii_shift_r0: 0.1758 against 0.1739), and in one simulated case the mean start error is
  3.0 columns against 0.0. No genome is misoriented. The table "Main: cases where the graph version is worse than 0.1.0
  vg" below lists them all.

## Method

- **Inputs.** The stored inputs of the 142 main cases (`bench_runs/pandia_cpp/*/input.fasta`) and of the
  80 held-out simulations (`bench_runs/heldout/*/input.fasta`), together with their truth files
  (`man.ref.fasta`, `man.truth.tsv`, `sim.true.fasta`), were copied to `/dev/shm`. The graph version was
  therefore run on exactly the inputs the stored results of the other tools come from.
- **Timing.** `bench/run_benchmark.py` with the new tool `pandia_graph` (binary from `PANDIA_GRAPH`), with
  `--jobs 1 --threads 4`.
  - The timing pass also ran a second binary, interleaved case by case with the graph runs; its records
    are not part of this report.
  - Each run is under `/usr/bin/time -v`. Peak memory is the harness's sampled RSS of the process tree,
    the same measure as in the stored results.
    - The `/usr/bin/time -v` values agree: max 291 MB and median 31 MB.
    - The `/usr/bin/time -v` wall totals are 258.4 s on the main set and 94.1 s on the held-out set.
  - The timing plans set `"msa": false`, so the MAFFT evaluation never overlaps a timed run.
- **Accuracy.** `bench/evaluate.py`, as called by `run_benchmark.py`, gives orientation and start error
  (sim). The MSA metrics are the weighted column entropy (`mstatx -s wentropy` on a
  `mafft --retree 2 --maxiterate 0 --thread 4` alignment), the MSA length and gap fraction, and SP (sim).
  - They were computed after timing by `cpp/tests/graph_bench_msa.py`.
  - An output that is byte-identical to a stored output of the same case gets the stored MSA metrics,
    because they come from the same evaluation of the same file (field `msa_source` of the records). All
    other outputs were aligned and scored here, empirical ones included.
  - The re-evaluation of one stored output (sim_n10_d0.2_shift_rc_r0) reproduced every stored metric
    exactly.
- **Stored results compared.**
  - 0.1.0 Python/vg: `bench_runs/full_v3` (tool `pandia`).
  - MARS: `bench_runs/full` (tool `mars`), with the 4 cases of `bench_runs/mars_rerun` replacing their
    `full` records.
  - circuclust v2.0: `bench_runs/circuclust`, `-id 0.5` and `-id 0.3`.
  - anvi'o v9: `bench_runs/anvio`.
  - Held-out: circuclust and anvi'o from `bench_runs/heldout`. 0.1.0 and MARS were not run on the
    held-out set.
  - The stored times are from earlier days under the same `-t 4` setting.
- **Empirical start error.** It is not reported, because there is no truth for the start of an empirical
  set. Entropy is the accuracy measure there, as in the paper.

### Exact commands

```bash
B=/dev/shm/pg_bench
cmake -S /home/gabriel/projects/pandia/pandia-graph -B $B/build && cmake --build $B/build -j4
(cd $B/build && ctest)                         # 7/7 passed
# inputs: copy input.fasta man.ref.fasta man.truth.tsv sim.true.fasta sim.ref.fasta of every case dir
#   bench_runs/pandia_cpp/<case>/ -> $B/main/<case>/, bench_runs/heldout/<case>/ -> $B/heldout/<case>/
# plans: bench/plan_pandia_cpp.json and bench/plan_heldout.json with
#   "tools": ["pandia_graph", ...], "msa": false, "drop_gfa": false
#   -> $B/plan_main.json, $B/plan_heldout.json
unset MAFFT_BINARIES     # a user-profile MAFFT_BINARIES breaks the env's mafft
export PATH=/home/gabriel/projects/pandia/env/bin:/home/gabriel/projects/pandia/env/mamba/envs/pandia/bin:$PATH
export PANDIA_GRAPH=$B/build/pandia
PY=/home/gabriel/projects/pandia/env/mamba/envs/pandia/bin/python
RB=bench/run_benchmark.py
$PY $RB $B/plan_main.json $B/main --jobs 1 --threads 4 --tools pandia_graph
ONLY="^($(ls $B/heldout | grep -v results | sed 's/\./\\./g' | paste -sd'|'))\$"   # the 80 stored held-out cases
$PY $RB $B/plan_heldout.json $B/heldout --jobs 1 --threads 4 --tools pandia_graph --only "$ONLY"
# MSA metrics, after timing (MAFFT --thread 4, one at a time); stored metrics reused for identical outputs
$PY cpp/tests/graph_bench_msa.py $B/main    /home/gabriel/projects/pandia/bench_runs/pandia_cpp pandia_cpp
$PY cpp/tests/graph_bench_msa.py $B/heldout /home/gabriel/projects/pandia/bench_runs/heldout pandia_cpp
python3 cpp/tests/graph_bench_compare.py $B/main $B/heldout /home/gabriel/projects/pandia/bench_runs
```

The MSAs computed here took 49 min, mostly the three sarcopterygii and tetrapoda alignments.

## Wall time by size class (main set)

| class | cases | total (s) | median (s) |
|---|---|---|---|
| sim n=10 | 60 | 52.7 | 0.92 |
| sim n=25, 50 | 20 | 43.6 | 1.97 |
| emp n<=22 | 55 | 61.7 | 1.22 |
| emp n>=111 | 7 | 105.3 | 12.2 |

## Main benchmark: 142 cases (80 simulated, 62 empirical)

Tool names in the tables:
- graph: this branch.
- 0.1.0 vg: `full_v3`.

Failed runs, all anvi'o: they abort or leave genomes out. They count as orientation 0 and are left out of
the entropy means.

### Main: run time and memory (142 cases, -t 4)

| tool | cases run | failed | total wall (s) | median wall (s) | max wall (s) | total CPU (s) | median peak RSS (MB) | max peak RSS (MB) |
|---|---|---|---|---|---|---|---|---|
| graph | 142 | 0 | 263.3 | 1.07 | 21.1 | 492.2 | 31 | 291 |
| 0.1.0 vg | 142 | 0 | 12066.8 | 34.22 | 1507.6 | 19444.7 | 461 | 1383 |
| MARS | 142 | 0 | 89023.5 | 154.66 | 10960.8 | 114972.2 | 1301 | 2920 |
| circuclust | 142 | 0 | 1157.0 | 3.55 | 124.7 | 2408.9 | 238 | 2597 |
| circuclust id0.3 | 142 | 0 | 1160.7 | 3.55 | 124.0 | 2418.1 | 241 | 2810 |
| anvi'o | 142 | 39 | 861.0 | 4.63 | 47.9 | 1111.4 | 359 | 521 |

Wall-time ratios on the cases both tools ran (tool / graph; >1 means the graph version is faster):

| tool | common cases | sum ratio | median per-case ratio |
|---|---|---|---|
| 0.1.0 vg | 142 | 45.83 | 31.84 |
| MARS | 142 | 338.15 | 196.52 |
| circuclust | 142 | 4.39 | 3.75 |
| circuclust id0.3 | 142 | 4.41 | 3.78 |
| anvi'o | 142 | 3.27 | 5.09 |

### Main: orientation accuracy (mean per group; failed runs count 0)

| group | cases | graph | 0.1.0 vg | MARS | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|---|---|
| sim n10 d0.02 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.05 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.1 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.2 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.800 |
| sim n10 d0.3 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n10 d0.4 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n10 d0.02 shift_rc | 5 | 1.000 | 1.000 | 0.640 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.05 shift_rc | 5 | 1.000 | 1.000 | 0.600 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.1 shift_rc | 5 | 1.000 | 1.000 | 0.680 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.2 shift_rc | 5 | 1.000 | 1.000 | 0.600 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.3 shift_rc | 5 | 1.000 | 1.000 | 0.620 | 1.000 | 1.000 | 0.000 |
| sim n10 d0.4 shift_rc | 5 | 1.000 | 1.000 | 0.660 | 1.000 | 1.000 | 0.000 |
| sim n25 d0.02 shift | 3 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n25 d0.1 shift | 3 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n25 d0.3 shift | 3 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n25 d0.1 shift_rc | 3 | 1.000 | 1.000 | 0.600 | 1.000 | 1.000 | 1.000 |
| sim n50 d0.02 shift | 2 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n50 d0.1 shift | 2 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n50 d0.3 shift | 2 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n50 d0.1 shift_rc | 2 | 1.000 | 1.000 | 0.550 | 1.000 | 1.000 | 1.000 |
| emp suina shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| emp suina shift_partial | 5 | 1.000 | 1.000 | 0.675 | 1.000 | 1.000 | 1.000 |
| emp suina shift_rc | 5 | 1.000 | 1.000 | 0.700 | 1.000 | 1.000 | 1.000 |
| emp apes6 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| emp apes6 shift_rc | 5 | 1.000 | 1.000 | 0.733 | 1.000 | 1.000 | 1.000 |
| emp animals10 shift | 5 | 1.000 | 1.000 | 0.900 | 1.000 | 1.000 | 0.000 |
| emp animals10 shift_rc | 5 | 1.000 | 1.000 | 0.620 | 1.000 | 1.000 | 0.000 |
| emp hominoidea shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| emp hominoidea shift_rc | 5 | 1.000 | 1.000 | 0.678 | 1.000 | 1.000 | 1.000 |
| emp mammals22 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| emp mammals22 shift_rc | 5 | 1.000 | 1.000 | 0.618 | 1.000 | 1.000 | 1.000 |
| emp mammalia shift | 1 | 1.000 | 1.000 | 0.973 | 1.000 | 1.000 | 1.000 |
| emp eutheria shift | 1 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| emp eutheria shift_rc | 1 | 1.000 | 1.000 | 0.513 | 1.000 | 1.000 | 1.000 |
| emp tetrapoda shift | 1 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.000 |
| emp haplorrhini shift | 1 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| emp sarcopterygii shift | 1 | 1.000 | 1.000 | 0.985 | 1.000 | 1.000 | 0.000 |
| emp sarcopterygii shift_rc | 1 | 1.000 | 1.000 | 0.500 | 0.949 | 1.000 | 0.000 |
| **all** | 142 | 1.0000 | 1.0000 | 0.8274 | 0.9996 | 1.0000 | 0.7254 |

### Main: start error on simulations (true-alignment columns; per-sequence mean / max over the group; correctly oriented sequences)

| group | cases | graph | 0.1.0 vg | MARS | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|---|---|
| sim n10 d0.02 shift | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 1.0 / 27 |
| sim n10 d0.05 shift | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.7 / 10 |
| sim n10 d0.1 shift | 5 | 0.0 / 0 | 0.0 / 0 | 0.7 / 36 | 0.0 / 0 | 0.0 / 0 | 6.8 / 80 |
| sim n10 d0.2 shift | 5 | 0.0 / 0 | 0.0 / 0 | 0.1 / 5 | 0.0 / 1 | 0.0 / 1 | 32.2 / 171 |
| sim n10 d0.3 shift | 5 | 0.0 / 0 | 0.2 / 3 | 0.0 / 1 | 0.0 / 0 | 0.0 / 0 | - |
| sim n10 d0.4 shift | 5 | 0.0 / 0 | 0.7 / 6 | 1.1 / 54 | 1.7 / 54 | 1.7 / 54 | - |
| sim n10 d0.02 shift_rc | 5 | 0.0 / 0 | 0.0 / 0 | 1810.0 / 7844 | 0.0 / 0 | 0.0 / 0 | 0.1 / 4 |
| sim n10 d0.05 shift_rc | 5 | 0.0 / 0 | 0.0 / 0 | 1570.5 / 8016 | 0.0 / 0 | 0.0 / 0 | 0.7 / 5 |
| sim n10 d0.1 shift_rc | 5 | 0.0 / 0 | 0.0 / 0 | 457.6 / 4210 | 0.0 / 0 | 0.0 / 0 | 4.9 / 53 |
| sim n10 d0.2 shift_rc | 5 | 0.0 / 0 | 0.0 / 0 | 2006.4 / 7178 | 0.4 / 20 | 0.4 / 20 | 204.3 / 8270 |
| sim n10 d0.3 shift_rc | 5 | 0.6 / 6 | 0.0 / 0 | 1020.9 / 8139 | 0.2 / 4 | 0.2 / 4 | - |
| sim n10 d0.4 shift_rc | 5 | 0.0 / 0 | 0.2 / 3 | 1091.5 / 8999 | 0.1 / 7 | 0.1 / 7 | - |
| sim n25 d0.02 shift | 3 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 |
| sim n25 d0.1 shift | 3 | 0.0 / 0 | 0.8 / 5 | 0.0 / 1 | 0.0 / 0 | 0.0 / 0 | 2.3 / 24 |
| sim n25 d0.3 shift | 3 | 0.0 / 0 | 0.0 / 0 | 0.0 / 1 | 2.3 / 33 | 2.3 / 33 | - |
| sim n25 d0.1 shift_rc | 3 | 0.0 / 0 | 0.0 / 0 | 2755.5 / 6404 | 0.0 / 0 | 0.0 / 0 | 10.5 / 250 |
| sim n50 d0.02 shift | 2 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 1 |
| sim n50 d0.1 shift | 2 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 8.9 / 151 |
| sim n50 d0.3 shift | 2 | 0.0 / 0 | 0.1 / 8 | 0.0 / 1 | 1.4 / 22 | 1.4 / 22 | - |
| sim n50 d0.1 shift_rc | 2 | 0.0 / 0 | 0.0 / 0 | 1786.3 / 8500 | 0.0 / 0 | 0.0 / 0 | 6.6 / 53 |
| **all sim** | 80 | 0.02 / 6 | 0.09 / 8 | 422.24 / 8999 | 0.34 / 54 | 0.34 / 54 | 16.10 / 8270 |

SP score (sum-of-pairs vs the true alignment, mean per group):

| group | cases | graph | 0.1.0 vg | MARS | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|---|---|
| sim n10 d0.02 shift | 5 | 0.9992 | 0.9992 | 0.9992 | 0.9992 | 0.9992 | 0.9991 |
| sim n10 d0.05 shift | 5 | 0.9975 | 0.9975 | 0.9975 | 0.9975 | 0.9975 | 0.9974 |
| sim n10 d0.1 shift | 5 | 0.9941 | 0.9942 | 0.9942 | 0.9942 | 0.9942 | 0.9936 |
| sim n10 d0.2 shift | 5 | 0.9812 | 0.9813 | 0.9812 | 0.9812 | 0.9812 | 0.9794 |
| sim n10 d0.3 shift | 5 | 0.9641 | 0.9641 | 0.9641 | 0.9642 | 0.9642 | NA |
| sim n10 d0.4 shift | 5 | 0.9412 | 0.9412 | 0.9412 | 0.9411 | 0.9411 | NA |
| sim n10 d0.02 shift_rc | 5 | 0.9992 | 0.9992 | 0.4295 | 0.9992 | 0.9992 | 0.9992 |
| sim n10 d0.05 shift_rc | 5 | 0.9980 | 0.9980 | 0.4212 | 0.9979 | 0.9979 | 0.9979 |
| sim n10 d0.1 shift_rc | 5 | 0.9938 | 0.9938 | 0.5448 | 0.9938 | 0.9938 | 0.9933 |
| sim n10 d0.2 shift_rc | 5 | 0.9819 | 0.9819 | 0.4143 | 0.9818 | 0.9818 | 0.9613 |
| sim n10 d0.3 shift_rc | 5 | 0.9621 | 0.9621 | 0.4552 | 0.9622 | 0.9622 | NA |
| sim n10 d0.4 shift_rc | 5 | 0.9474 | 0.9473 | 0.4471 | 0.9475 | 0.9475 | NA |
| sim n25 d0.02 shift | 3 | 0.9991 | 0.9991 | 0.9991 | 0.9991 | 0.9991 | 0.9991 |
| sim n25 d0.1 shift | 3 | 0.9943 | 0.9943 | 0.9943 | 0.9943 | 0.9943 | 0.9941 |
| sim n25 d0.3 shift | 3 | 0.9625 | 0.9625 | 0.9626 | 0.9624 | 0.9624 | NA |
| sim n25 d0.1 shift_rc | 3 | 0.9931 | 0.9931 | 0.4330 | 0.9934 | 0.9934 | 0.9924 |
| sim n50 d0.02 shift | 2 | 0.9993 | 0.9993 | 0.9993 | 0.9993 | 0.9993 | 0.9993 |
| sim n50 d0.1 shift | 2 | 0.9939 | 0.9938 | 0.9939 | 0.9939 | 0.9939 | 0.9931 |
| sim n50 d0.3 shift | 2 | 0.9649 | 0.9649 | 0.9649 | 0.9648 | 0.9648 | NA |
| sim n50 d0.1 shift_rc | 2 | 0.9942 | 0.9942 | 0.4201 | 0.9939 | 0.9939 | 0.9933 |

### Main: weighted column entropy of the MAFFT MSA (mstatx wentropy; mean per group, lower is better)

| group | cases | graph | 0.1.0 vg | MARS | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|---|---|
| sim n10 d0.02 shift | 5 | 0.0308 | 0.0308 | 0.0308 | 0.0308 | 0.0308 | 0.0310 |
| sim n10 d0.05 shift | 5 | 0.0695 | 0.0695 | 0.0695 | 0.0695 | 0.0695 | 0.0696 |
| sim n10 d0.1 shift | 5 | 0.1099 | 0.1099 | 0.1099 | 0.1099 | 0.1099 | 0.1106 |
| sim n10 d0.2 shift | 5 | 0.1871 | 0.1871 | 0.1871 | 0.1871 | 0.1871 | 0.1898 (1 failed) |
| sim n10 d0.3 shift | 5 | 0.2199 | 0.2199 | 0.2199 | 0.2199 | 0.2199 | - (5 failed) |
| sim n10 d0.4 shift | 5 | 0.2793 | 0.2793 | 0.2793 | 0.2793 | 0.2793 | - (5 failed) |
| sim n10 d0.02 shift_rc | 5 | 0.0305 | 0.0305 | 0.3527 | 0.0305 | 0.0305 | 0.0305 |
| sim n10 d0.05 shift_rc | 5 | 0.0601 | 0.0601 | 0.3659 | 0.0602 | 0.0602 | 0.0602 |
| sim n10 d0.1 shift_rc | 5 | 0.1143 | 0.1143 | 0.3548 | 0.1143 | 0.1143 | 0.1149 |
| sim n10 d0.2 shift_rc | 5 | 0.1906 | 0.1906 | 0.4140 | 0.1907 | 0.1907 | 0.2193 |
| sim n10 d0.3 shift_rc | 5 | 0.2455 | 0.2455 | 0.4246 | 0.2455 | 0.2455 | - (5 failed) |
| sim n10 d0.4 shift_rc | 5 | 0.2668 | 0.2668 | 0.4367 | 0.2666 | 0.2666 | - (5 failed) |
| sim n25 d0.02 shift | 3 | 0.0344 | 0.0344 | 0.0344 | 0.0344 | 0.0344 | 0.0344 |
| sim n25 d0.1 shift | 3 | 0.1201 | 0.1201 | 0.1201 | 0.1201 | 0.1201 | 0.1204 |
| sim n25 d0.3 shift | 3 | 0.2544 | 0.2544 | 0.2544 | 0.2545 | 0.2545 | - (3 failed) |
| sim n25 d0.1 shift_rc | 3 | 0.1294 | 0.1294 | 0.3968 | 0.1294 | 0.1294 | 0.1307 |
| sim n50 d0.02 shift | 2 | 0.0336 | 0.0336 | 0.0336 | 0.0336 | 0.0336 | 0.0336 |
| sim n50 d0.1 shift | 2 | 0.1262 | 0.1263 | 0.1263 | 0.1262 | 0.1262 | 0.1271 |
| sim n50 d0.3 shift | 2 | 0.2429 | 0.2429 | 0.2428 | 0.2429 | 0.2429 | - (2 failed) |
| sim n50 d0.1 shift_rc | 2 | 0.1240 | 0.1240 | 0.4047 | 0.1242 | 0.1242 | 0.1249 |
| emp suina shift | 5 | 0.0397 | 0.0397 | 0.0397 | 0.0397 | 0.0397 | 0.0397 |
| emp suina shift_partial | 5 | 0.1468 | 0.1510 | 0.3587 | 0.1464 | 0.1464 | 0.1469 |
| emp suina shift_rc | 5 | 0.0397 | 0.0397 | 0.3346 | 0.0397 | 0.0397 | 0.0397 |
| emp apes6 shift | 5 | 0.0766 | 0.0766 | 0.0766 | 0.0766 | 0.0766 | 0.0766 |
| emp apes6 shift_rc | 5 | 0.0766 | 0.0766 | 0.2918 | 0.0766 | 0.0766 | 0.0766 |
| emp animals10 shift | 5 | 0.3100 | 0.3106 | 0.3988 | 0.3102 | 0.3102 | - (5 failed) |
| emp animals10 shift_rc | 5 | 0.3103 | 0.3111 | 0.4730 | 0.3108 | 0.3108 | - (5 failed) |
| emp hominoidea shift | 5 | 0.1058 | 0.1058 | 0.1057 | 0.1057 | 0.1057 | 0.1058 |
| emp hominoidea shift_rc | 5 | 0.1056 | 0.1056 | 0.3093 | 0.1056 | 0.1056 | 0.1056 |
| emp mammals22 shift | 5 | 0.1957 | 0.1956 | 0.1956 | 0.1958 | 0.1958 | 0.1989 |
| emp mammals22 shift_rc | 5 | 0.1955 | 0.1954 | 0.3560 | 0.1956 | 0.1956 | 0.1959 |
| emp mammalia shift | 1 | 0.1839 | 0.1839 | 0.2520 | 0.1870 | 0.1870 | 0.1979 |
| emp eutheria shift | 1 | 0.1487 | 0.1480 | 0.1545 | 0.1485 | 0.1485 | 0.1486 |
| emp eutheria shift_rc | 1 | 0.1489 | 0.1488 | 0.2496 | 0.1487 | 0.1487 | 0.1484 |
| emp tetrapoda shift | 1 | 0.1786 | 0.1768 | 0.1851 | 0.1859 | 0.1764 | - (1 failed) |
| emp haplorrhini shift | 1 | 0.1410 | 0.1410 | 0.1410 | 0.1410 | 0.1410 | 0.1404 |
| emp sarcopterygii shift | 1 | 0.1758 | 0.1739 | 0.1975 | 0.2081 | 0.1753 | - (1 failed) |
| emp sarcopterygii shift_rc | 1 | 0.1786 | 0.1774 | 0.2205 | 0.2151 | 0.1764 | - (1 failed) |

### Main: per-case ranking of the graph version against each tool (orientation first, then entropy with |diff| <= 5e-4 a tie; a failed run loses)

| other tool | common cases | graph better | tie | graph worse |
|---|---|---|---|---|
| 0.1.0 vg | 142 | 7 | 130 | 5 |
| MARS | 142 | 76 | 66 | 0 |
| circuclust | 142 | 10 | 127 | 5 |
| circuclust id0.3 | 142 | 7 | 128 | 7 |
| anvi'o | 142 | 65 | 75 | 2 |

### Largest empirical cases: wall time (s) / peak RSS (MB)

| case | n | graph | 0.1.0 vg | MARS | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|---|---|
| emp_mammalia_shift_r0 | 111 | 11.3 / 125 | 995.8 / 1137 | 5939.9 / 1834 | 41.8 / 1930 | 42.4 / 1710 | 47.9 / 378 |
| emp_eutheria_shift_r0 | 115 | 10.8 / 129 | 627.6 / 677 | 5898.0 / 1823 | 38.7 / 1111 | 39.0 / 1398 | 29.8 / 360 |
| emp_eutheria_shift_rc_r0 | 115 | 12.2 / 129 | 635.1 / 749 | 6382.8 / 2093 | 40.7 / 1193 | 41.4 / 1254 | 42.0 / 350 |
| emp_tetrapoda_shift_r0 | 123 | 20.5 / 242 | 878.8 / 926 | 8317.9 / 2260 | 124.7 / 2463 | 124.0 / 2810 | 2.1 / 380 (failed) |
| emp_haplorrhini_shift_r0 | 134 | 8.2 / 126 | 389.7 / 642 | 5160.0 / 1260 | 42.5 / 1474 | 44.1 / 1431 | 39.6 / 377 |
| emp_sarcopterygii_shift_r0 | 136 | 21.1 / 291 | 1507.6 / 1383 | 10960.8 / 2588 | 121.7 / 2597 | 122.8 / 2362 | 2.3 / 374 (failed) |
| emp_sarcopterygii_shift_rc_r0 | 136 | 21.1 / 256 | 1468.7 / 1328 | 9772.8 / 2920 | 118.4 / 2432 | 116.8 / 2485 | 2.2 / 342 (failed) |

### Graph size (pandia_graph)

| set | cases | median nodes | median bp | max bp | total bp | unplaced seqs | partial seqs | cases >1 component |
|---|---|---|---|---|---|---|---|---|
| simulated | 80 | 18670 | 26636 | 51101 | 2157985 | 0 | 1 | 0 |
| empirical | 62 | 16829 | 27812 | 147733 | 2344393 | 0 | 52 | 0 |

### Main: cases where the graph version is worse than 0.1.0 vg

Criteria: lower orientation accuracy; entropy higher by more than 5e-4; on simulations, mean start error higher by more than 1 bp; or a failed run.

| case | vs | orient (graph / other) | entropy (graph / other) | start err mean (graph / other) | SP (graph / other) |
|---|---|---|---|---|---|
| sim_n10_d0.3_shift_rc_r2 | 0.1.0 vg | 1.000 / 1.000 | 0.2559 / 0.2559 | 3.0 / 0.0 | 0.9598 / 0.9601 |
| emp_mammals22_shift_rc_r0 | 0.1.0 vg | 1.000 / 1.000 | 0.1952 / 0.1945 | NA / NA | NA / NA |
| emp_eutheria_shift_r0 | 0.1.0 vg | 1.000 / 1.000 | 0.1487 / 0.1480 | NA / NA | NA / NA |
| emp_tetrapoda_shift_r0 | 0.1.0 vg | 1.000 / 1.000 | 0.1786 / 0.1768 | NA / NA | NA / NA |
| emp_sarcopterygii_shift_r0 | 0.1.0 vg | 1.000 / 1.000 | 0.1758 / 0.1739 | NA / NA | NA / NA |
| emp_sarcopterygii_shift_rc_r0 | 0.1.0 vg | 1.000 / 1.000 | 0.1786 / 0.1774 | NA / NA | NA / NA |

## Held-out simulations: 80 cases

### Held-out: run time and memory (80 cases, -t 4)

| tool | cases run | failed | total wall (s) | median wall (s) | max wall (s) | total CPU (s) | median peak RSS (MB) | max peak RSS (MB) |
|---|---|---|---|---|---|---|---|---|
| graph | 80 | 0 | 96.9 | 0.97 | 4.1 | 192.5 | 30 | 62 |
| circuclust | 80 | 0 | 278.4 | 2.03 | 19.6 | 411.1 | 116 | 1158 |
| circuclust id0.3 | 80 | 0 | 273.9 | 2.04 | 20.7 | 408.4 | 119 | 1241 |
| anvi'o | 80 | 27 | 411.7 | 4.63 | 18.1 | 530.2 | 363 | 384 |

Wall-time ratios on the cases both tools ran (tool / graph; >1 means the graph version is faster):

| tool | common cases | sum ratio | median per-case ratio |
|---|---|---|---|
| circuclust | 80 | 2.87 | 1.98 |
| circuclust id0.3 | 80 | 2.83 | 1.90 |
| anvi'o | 80 | 4.25 | 5.26 |

### Held-out: orientation accuracy (mean per group; failed runs count 0)

| group | cases | graph | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|
| sim n10 d0.02 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.05 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.1 shift | 5 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.2 shift | 5 | 1.000 | 1.000 | 1.000 | 0.540 |
| sim n10 d0.3 shift | 5 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n10 d0.4 shift | 5 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n10 d0.02 shift_rc | 5 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.05 shift_rc | 5 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.1 shift_rc | 5 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n10 d0.2 shift_rc | 5 | 1.000 | 1.000 | 1.000 | 0.980 |
| sim n10 d0.3 shift_rc | 5 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n10 d0.4 shift_rc | 5 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n25 d0.02 shift | 3 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n25 d0.1 shift | 3 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n25 d0.3 shift | 3 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n25 d0.1 shift_rc | 3 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n50 d0.02 shift | 2 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n50 d0.1 shift | 2 | 1.000 | 1.000 | 1.000 | 1.000 |
| sim n50 d0.3 shift | 2 | 1.000 | 1.000 | 1.000 | 0.000 |
| sim n50 d0.1 shift_rc | 2 | 1.000 | 1.000 | 1.000 | 1.000 |
| **all** | 80 | 1.0000 | 1.0000 | 1.0000 | 0.6575 |

### Held-out: start error on simulations (true-alignment columns; per-sequence mean / max over the group; correctly oriented sequences)

| group | cases | graph | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|
| sim n10 d0.02 shift | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.5 / 5 |
| sim n10 d0.05 shift | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.5 / 7 |
| sim n10 d0.1 shift | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 7.3 / 44 |
| sim n10 d0.2 shift | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 17.5 / 74 |
| sim n10 d0.3 shift | 5 | 0.2 / 2 | 0.1 / 6 | 0.1 / 6 | - |
| sim n10 d0.4 shift | 5 | 0.0 / 0 | 0.1 / 1 | 0.1 / 1 | - |
| sim n10 d0.02 shift_rc | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.2 / 10 |
| sim n10 d0.05 shift_rc | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.3 / 8 |
| sim n10 d0.1 shift_rc | 5 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 2.3 / 26 |
| sim n10 d0.2 shift_rc | 5 | 0.0 / 0 | 0.6 / 29 | 0.6 / 29 | 60.9 / 812 |
| sim n10 d0.3 shift_rc | 5 | 0.0 / 0 | 2.1 / 33 | 2.1 / 33 | - |
| sim n10 d0.4 shift_rc | 5 | 0.3 / 3 | 1.3 / 26 | 1.3 / 26 | - |
| sim n25 d0.02 shift | 3 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 0.1 / 6 |
| sim n25 d0.1 shift | 3 | 0.0 / 1 | 0.0 / 0 | 0.0 / 0 | 8.1 / 85 |
| sim n25 d0.3 shift | 3 | 0.0 / 0 | 0.1 / 7 | 0.1 / 7 | - |
| sim n25 d0.1 shift_rc | 3 | 0.0 / 0 | 0.5 / 9 | 0.5 / 9 | 6.0 / 41 |
| sim n50 d0.02 shift | 2 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 1.2 / 24 |
| sim n50 d0.1 shift | 2 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 6.8 / 246 |
| sim n50 d0.3 shift | 2 | 0.0 / 0 | 0.1 / 4 | 0.1 / 4 | - |
| sim n50 d0.1 shift_rc | 2 | 0.0 / 0 | 0.0 / 0 | 0.0 / 0 | 4.9 / 108 |
| **all sim** | 80 | 0.02 / 3 | 0.21 / 33 | 0.21 / 33 | 7.06 / 812 |

SP score (sum-of-pairs vs the true alignment, mean per group):

| group | cases | graph | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|
| sim n10 d0.02 shift | 5 | 0.9991 | 0.9991 | 0.9991 | 0.9990 |
| sim n10 d0.05 shift | 5 | 0.9976 | 0.9976 | 0.9976 | 0.9975 |
| sim n10 d0.1 shift | 5 | 0.9940 | 0.9940 | 0.9940 | 0.9935 |
| sim n10 d0.2 shift | 5 | 0.9814 | 0.9814 | 0.9814 | 0.9792 |
| sim n10 d0.3 shift | 5 | 0.9604 | 0.9604 | 0.9604 | NA |
| sim n10 d0.4 shift | 5 | 0.9463 | 0.9463 | 0.9463 | NA |
| sim n10 d0.02 shift_rc | 5 | 0.9994 | 0.9993 | 0.9993 | 0.9993 |
| sim n10 d0.05 shift_rc | 5 | 0.9974 | 0.9974 | 0.9974 | 0.9974 |
| sim n10 d0.1 shift_rc | 5 | 0.9941 | 0.9941 | 0.9941 | 0.9939 |
| sim n10 d0.2 shift_rc | 5 | 0.9830 | 0.9830 | 0.9830 | 0.9771 |
| sim n10 d0.3 shift_rc | 5 | 0.9658 | 0.9658 | 0.9658 | NA |
| sim n10 d0.4 shift_rc | 5 | 0.9413 | 0.9413 | 0.9413 | NA |
| sim n25 d0.02 shift | 3 | 0.9992 | 0.9992 | 0.9992 | 0.9992 |
| sim n25 d0.1 shift | 3 | 0.9943 | 0.9943 | 0.9943 | 0.9935 |
| sim n25 d0.3 shift | 3 | 0.9648 | 0.9648 | 0.9648 | NA |
| sim n25 d0.1 shift_rc | 3 | 0.9936 | 0.9933 | 0.9933 | 0.9927 |
| sim n50 d0.02 shift | 2 | 0.9990 | 0.9990 | 0.9990 | 0.9989 |
| sim n50 d0.1 shift | 2 | 0.9939 | 0.9939 | 0.9939 | 0.9934 |
| sim n50 d0.3 shift | 2 | 0.9656 | 0.9658 | 0.9658 | NA |
| sim n50 d0.1 shift_rc | 2 | 0.9929 | 0.9929 | 0.9929 | 0.9925 |

### Held-out: weighted column entropy of the MAFFT MSA (mstatx wentropy; mean per group, lower is better)

| group | cases | graph | circuclust | circuclust id0.3 | anvi'o |
|---|---|---|---|---|---|
| sim n10 d0.02 shift | 5 | 0.0303 | 0.0303 | 0.0303 | 0.0303 |
| sim n10 d0.05 shift | 5 | 0.0671 | 0.0671 | 0.0671 | 0.0672 |
| sim n10 d0.1 shift | 5 | 0.1176 | 0.1176 | 0.1176 | 0.1182 |
| sim n10 d0.2 shift | 5 | 0.1770 | 0.1770 | 0.1770 | 0.1764 (2 failed) |
| sim n10 d0.3 shift | 5 | 0.2415 | 0.2415 | 0.2415 | - (5 failed) |
| sim n10 d0.4 shift | 5 | 0.2681 | 0.2681 | 0.2681 | - (5 failed) |
| sim n10 d0.02 shift_rc | 5 | 0.0273 | 0.0273 | 0.0273 | 0.0273 |
| sim n10 d0.05 shift_rc | 5 | 0.0677 | 0.0677 | 0.0677 | 0.0677 |
| sim n10 d0.1 shift_rc | 5 | 0.1145 | 0.1145 | 0.1145 | 0.1148 |
| sim n10 d0.2 shift_rc | 5 | 0.1811 | 0.1811 | 0.1811 | 0.1858 |
| sim n10 d0.3 shift_rc | 5 | 0.2127 | 0.2127 | 0.2127 | - (5 failed) |
| sim n10 d0.4 shift_rc | 5 | 0.2803 | 0.2801 | 0.2801 | - (5 failed) |
| sim n25 d0.02 shift | 3 | 0.0351 | 0.0351 | 0.0351 | 0.0351 |
| sim n25 d0.1 shift | 3 | 0.1288 | 0.1288 | 0.1288 | 0.1299 |
| sim n25 d0.3 shift | 3 | 0.2598 | 0.2598 | 0.2598 | - (3 failed) |
| sim n25 d0.1 shift_rc | 3 | 0.1307 | 0.1308 | 0.1308 | 0.1316 |
| sim n50 d0.02 shift | 2 | 0.0416 | 0.0416 | 0.0416 | 0.0418 |
| sim n50 d0.1 shift | 2 | 0.1340 | 0.1340 | 0.1340 | 0.1347 |
| sim n50 d0.3 shift | 2 | 0.2533 | 0.2533 | 0.2533 | - (2 failed) |
| sim n50 d0.1 shift_rc | 2 | 0.1427 | 0.1427 | 0.1427 | 0.1431 |

### Held-out: per-case ranking of the graph version against each tool (orientation first, then entropy with |diff| <= 5e-4 a tie; a failed run loses)

| other tool | common cases | graph better | tie | graph worse |
|---|---|---|---|---|
| circuclust | 80 | 1 | 78 | 1 |
| circuclust id0.3 | 80 | 1 | 78 | 1 |
| anvi'o | 80 | 46 | 34 | 0 |

### Graph size (pandia_graph)

| set | cases | median nodes | median bp | max bp | total bp | unplaced seqs | partial seqs | cases >1 component |
|---|---|---|---|---|---|---|---|---|
| simulated | 80 | 17989 | 26276 | 49109 | 2161445 | 0 | 0 | 0 |

## Notes on the cases where the graph version is worse than 0.1.0

- **emp_tetrapoda_shift_r0.** Entropy 0.1786 against 0.1768. No genome is misoriented; MAFFT's
  alignment is sensitive to where the circle is opened, which explains the higher entropy.
- **emp_sarcopterygii_shift_rc_r0.** 0.1786 against 0.1774.
- **emp_sarcopterygii_shift_r0.** 0.1758 against 0.1739.
- **emp_mammals22_shift_rc_r0 and emp_eutheria_shift_r0.** Higher by 7e-4 and 6e-4.
- **sim_n10_d0.3_shift_rc_r2 (main).** Mean start error 3.0 bp against 0.0 for 0.1.0.
- **Wins against 0.1.0.** emp_suina_shift_partial r1 and r4 (entropy lower by 0.0056 and 0.0152) and
  five animals10 cases (lower by 5e-4 to 2.4e-3).
- **circuclust.**
  - The graph version wins on mammalia, tetrapoda and both sarcopterygii cases. In
    sarcopterygii_shift_rc, circuclust (id 0.5) misorients 7 genomes.
  - It loses on 5 cases by at most 1.5e-3: suina_shift_partial r1 and r2, animals10 r0 and rc_r1, and
    sim_n10_d0.4_shift_rc_r0.

## Raw records

`cpp/tests/graph_benchmark_results/{main,heldout}.jsonl` hold one record per case of `pandia_graph`.
These are the `results_msa.jsonl` records written by `graph_bench_msa.py`: the `run_benchmark.py` record
plus the MSA metrics and their source. The per-case directories, which hold the outputs, GFA and
evaluation JSON, were in `/dev/shm` and were not kept.
