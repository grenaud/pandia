#!/bin/bash
# MSA metrics of the graph runs, after all timed runs (TIMING_DONE). Two streams of MAFFT --thread 4.
# An output byte-identical to a stored output of the same case gets the stored metrics.
set -u
B=/dev/shm/bench_graph
R=$B/bench_runs
G=/home/gabriel/projects/pandia/pandia-graph
S=/home/gabriel/projects/pandia/bench_runs
source /home/gabriel/projects/pandia/env/activate.sh
unset MAFFT_BINARIES
PY=/home/gabriel/projects/pandia/env/mamba/envs/pandia/bin/python
MSA=$G/cpp/tests/graph_bench_msa.py
ST=$B/msa_graph.status
[ -f $B/TIMING_DONE ] || { echo "timing not done" >&2; exit 1; }
echo "msa start $(date)" >> $ST
finalize() {  # results.jsonl (timing, no MSA) -> results_timing.jsonl; results_msa.jsonl -> results.jsonl
  local d=$1
  if [ "$(wc -l < $d/results_msa.jsonl)" -eq "$(wc -l < $d/results.jsonl)" ]; then
    mv $d/results.jsonl $d/results_timing.jsonl && mv $d/results_msa.jsonl $d/results.jsonl
    echo "finalized $d $(date)" >> $ST
  else
    echo "NOT finalized $d (record counts differ)" >> $ST
  fi
}
stream1() {
  $PY -I $MSA $R/pandia_graph $S/pandia_cpp pandia_cpp > $R/pandia_graph/msa.log 2>&1; echo "main msa rc=$? $(date)" >> $ST
  finalize $R/pandia_graph
  $PY -I $MSA $R/heldout_graph $S/heldout pandia_cpp > $R/heldout_graph/msa.log 2>&1; echo "heldout msa rc=$? $(date)" >> $ST
  finalize $R/heldout_graph
}
stream2() {
  d=$R/sarco_raw_graph
  ln -sfn $S/sarco_raw_cpp/eval_deposited.json $d/eval_deposited.json
  if cmp -s $d/pandia.fasta $S/sarco_raw_cpp/pandia.fasta; then
    cp $S/sarco_raw_cpp/eval.json $d/eval.json; echo "identical to stored output; stored eval.json" > $d/eval.log
  else
    $PY -I $G/bench/evaluate.py $d/pandia.fasta /home/gabriel/projects/pandia/bench_data/empirical/sarcopterygii.fasta \
        --msa --threads 4 --json $d/eval.json > $d/eval.log 2>&1
  fi
  echo "sarco eval rc=$? $(date)" >> $ST
  $PY -I $MSA $R/scaling_graph $S/scaling_cpp pandia_cpp > $R/scaling_graph/msa.log 2>&1; echo "scaling msa rc=$? $(date)" >> $ST
  finalize $R/scaling_graph
  # Supplementary Table S2: masked-alphabet entropies of the empirical outputs; outputs byte-identical to a
  # stored output reuse its stored values (seeded by seed_masked.py), the others are aligned here.
  $PY -I $B/seed_masked.py >> $ST 2>&1
  $PY -I $G/analysis/rotate_masked_msa.py $R/pandia_graph $R/rotate --pandia-tool pandia_graph --tools pandia \
      --out $R/supp_graph/results_masked_msa_pandia_graph.jsonl --workdir $R/supp_graph/masked --jobs 1 --threads 4 \
      > $R/supp_graph/masked_msa_pandia_graph.log 2>&1
  echo "masked msa rc=$? $(date)" >> $ST
}
stream1 &
stream2 &
wait
echo "msa all done $(date)" >> $ST
