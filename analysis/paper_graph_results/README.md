# Paper results of the graph version

Every Pandia result of the manuscript, re-run with the graph version (branch `graph`, commit 34c6e87,
`pandia 0.2.0-dev`, built with CMake in Release mode; `ctest` 7/7 passed) on the stored inputs of the
manuscript's experiments, with the same options. The results of the other tools (MARS, circuclust, anvi'o,
rotate) are the stored ones and were not re-run. Run on 2026-12-20, 8-CPU host.

Numbers, tables and figures: `analysis/paper_cpp.py` on a `bench_runs` tree with the layout below.

## Contents

| path | what |
|---|---|
| `main/results.jsonl` | main benchmark, 142 cases (tool `pandia_graph`), complete records incl. MSA metrics |
| `main/results_timing.jsonl` | the same runs as written by `run_benchmark.py` during timing (no MSA metrics) |
| `main/results_overlap_removed.jsonl` | first timing of 55 cases, replaced by a re-run (see How it was run) |
| `heldout/`, `scaling/` | held-out simulations (80 cases), scaling (n = 10..640), same two files |
| `stress/d*_s*/` | deep divergence: `eval_graph.json`, `time_graph.txt` (wall s, max RSS kB, rc), `pandia.report.tsv` |
| `sarco_raw/` | Sarcopterygii as deposited: `eval.json` (MSA), `run.log` (`/usr/bin/time -v`), run.json, report |
| `supp/results_masked_msa_pandia_graph.jsonl` | masked-alphabet entropies of the 62 empirical outputs (Table S2) |
| `paper_out/` | `numbers.json`, `numbers.md`, `tables/`, `supp_tables/tableS1-S5.tex`, `figures/`, `supp_rotate_numbers.txt` |
| `scripts/` | scripts, plans and status logs of the runs (paths refer to `/dev/shm/bench_graph`) |

## How it was run

- Mirror: `/dev/shm/bench_graph/bench_runs` holds symbolic links to every directory of `bench_runs` (stored
  runs) and new directories for the graph runs: `pandia_graph/`, `heldout_graph/`, `scaling_graph/`,
  `sarco_raw_graph/`, `stress/d*_s*/{out_graph,eval_graph.json,time_graph.txt}` (each stress directory links the
  stored files), `supp_graph/`. Inputs and truth files were copied from the stored runs, so the graph version ran
  on exactly the inputs of the stored results of the other tools.
- `scripts/chain_graph.sh` (timed runs, one Pandia job at a time):
  - main: `run_benchmark.py plan_main_graph.json pandia_graph --tools pandia_graph --jobs 1 --threads 4`;
  - held-out: `plan_heldout_graph.json`, `--only '^sim_n10_.*_r[5-9]$|^sim_n25_.*_r[3-5]$|^sim_n50_.*_r[23]$'`;
  - scaling: `plan_scaling_graph.json` (n = 10..640, depth 0.1, R+RC);
  - deep divergence: `pandia -i man.fasta -o out_graph/pandia -t 1` under `/usr/bin/time -f "%e %M"`, then
    `evaluate.py --true-aln` (no MSA), as in `bench_runs/chain7.sh`;
  - Sarcopterygii as deposited: `pandia -i sarcopterygii.fasta -t 4` under `/usr/bin/time -v`.
  The plans are copies of `bench/plan_pandia_cpp.json`, `plan_heldout.json`, `plan_scaling_cpp.json` with
  `"msa": false` (no MAFFT during timing) and `"drop_gfa": false`.
- `scripts/retime_overlap.sh`: 55 main cases (sim n=10 R: 30, n=10 R+RC: 12, n=25: 12, n=50: 1) were timed while an analysis
  process (two single-threaded Python runs, 80 s) ran by mistake. They were re-run after the chain; the outputs
  were byte-identical and the total wall time of the 55 cases changed from 57.0 s to 56.8 s. The re-run times are
  the ones reported.
- `scripts/msa_graph.sh` (after all timing): MSA metrics with `cpp/tests/graph_bench_msa.py` (MAFFT
  `--retree 2 --maxiterate 0 --thread 4`, MstatX wentropy). An output byte-identical to a stored output of the
  same case takes the stored metrics, which come from the same evaluation of the same file (field `msa_source`
  of the records); all others were aligned here. Masked entropies for Table S2: `seed_masked.py` (outputs
  identical to a stored output) and `analysis/rotate_masked_msa.py --pandia-tool pandia_graph` (the others).
- `scripts/make_paper_out.sh`: `paper_cpp.py` and `supp_rotate.py`.

## Timing

- The graph runs were timed one job at a time (four threads), with MAFFT after all timed runs. The stored times
  of the other tools come from passes with two concurrent jobs and overlapping MAFFT evaluations, so the ratios
  against them are indicative.
