#!/bin/bash
# Paper experiments for the graph version (branch graph, HEAD 34c6e87), one timed Pandia job at a time.
# Mirrors bench_runs/chain7.sh with the graph binary and the same inputs/options;
# MSA metrics (mafft/mstatx) are computed afterwards (msa_graph.sh), never during timing.
set -u
B=/dev/shm/bench_graph
R=$B/bench_runs
G=/home/gabriel/projects/pandia/pandia-graph
source /home/gabriel/projects/pandia/env/activate.sh
unset MAFFT_BINARIES
PY=/home/gabriel/projects/pandia/env/mamba/envs/pandia/bin/python
EXE=$B/build/pandia
export PANDIA_GRAPH=$EXE
RB=$G/bench/run_benchmark.py
EV=$G/bench/evaluate.py
D=/home/gabriel/projects/pandia
ST=$B/chain_graph.status
echo "chain_graph start $(date) $(git -C $G rev-parse --short HEAD) $($EXE --version) load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $ST

# 1. main benchmark (142 cases), -t 4, one job at a time
$PY -I $RB $B/plan_main_graph.json $R/pandia_graph --tools pandia_graph --jobs 1 --threads 4 --data-dir $D > $R/pandia_graph/run.log 2>&1
echo "main rc=$? $(date) load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $ST

# 2. held-out simulations (80 cases; same --only as chain7.sh), one job at a time
$PY -I $RB $B/plan_heldout_graph.json $R/heldout_graph --tools pandia_graph --jobs 1 --threads 4 --data-dir $D \
    --only '^sim_n10_.*_r[5-9]$|^sim_n25_.*_r[3-5]$|^sim_n50_.*_r[23]$' > $R/heldout_graph/run.log 2>&1
echo "heldout rc=$? $(date) load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $ST

# 3. scaling, n = 10..640, one job at a time
$PY -I $RB $B/plan_scaling_graph.json $R/scaling_graph --tools pandia_graph --jobs 1 --threads 4 --data-dir $D > $R/scaling_graph/run.log 2>&1
echo "scaling rc=$? $(date) load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $ST

# 4. deep-divergence suite (21 sets), one thread, as chain7.sh
for d in $R/stress/d*_s*; do
  mkdir -p $d/out_graph
  /usr/bin/time -f "%e %M" -o $d/time_graph.txt $EXE -i $d/man.fasta -o $d/out_graph/pandia -t 1 > $d/pandia_graph.log 2>&1
  echo "rc=$?" >> $d/time_graph.txt
  $PY -I $EV $d/out_graph/pandia.fasta $d/man.ref.fasta --true-aln $d/sim.true.fasta --json $d/eval_graph.json > /dev/null 2>&1
done
echo "stress done $(date) load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $ST

# 5. Sarcopterygii as deposited, 4 threads (evaluation with MSA later)
mkdir -p $R/sarco_raw_graph
/usr/bin/time -v $EXE -i $D/bench_data/empirical/sarcopterygii.fasta -o $R/sarco_raw_graph/pandia -t 4 > $R/sarco_raw_graph/run.log 2>&1
echo "sarco_raw rc=$? $(date) load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $ST

date > $B/TIMING_DONE
echo "chain_graph all timed runs done $(date)" >> $ST
