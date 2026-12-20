#!/bin/bash
# Re-time the main-benchmark cases whose timed run overlapped an analysis process started by mistake
# (09:19:00-09:20:20, two single-threaded python runs of paper_cpp.py). Their records are moved to
# results_overlap_removed.jsonl and the cases are run again (one job at a time, same plan); the outputs are
# checked against the first run (must be byte-identical). Then TIMING_DONE is written.
set -u
B=/dev/shm/bench_graph; R=$B/bench_runs; G=/home/gabriel/projects/pandia/pandia-graph
source /home/gabriel/projects/pandia/env/activate.sh; unset MAFFT_BINARIES
PY=/home/gabriel/projects/pandia/env/mamba/envs/pandia/bin/python
export PANDIA_GRAPH=$B/build/pandia
ST=$B/chain_graph.status
D=$R/pandia_graph
cases=$(for f in $D/*/pandia_graph/time.log; do t=$(stat -c %Y $f); \
  [ $t -ge $(date -d '2026-12-20 09:19:00' +%s) ] && [ $t -le $(date -d '2026-12-20 09:20:22' +%s) ] && basename $(dirname $(dirname $f)); done)
echo "retime cases: $(echo $cases | wc -w): $cases" >> $ST
mkdir -p $B/scratch/first_run
for c in $cases; do cp $D/$c/pandia_graph/pandia.fasta $B/scratch/first_run/$c.fasta; done
re="^($(echo $cases | tr ' ' '|'))$"
$PY - "$D" "$re" <<'PYEOF'
import json, re, sys
d, rx = sys.argv[1], re.compile(sys.argv[2])
L = open(f"{d}/results.jsonl").read().splitlines()
keep = [l for l in L if not rx.search(json.loads(l)["case"])]
drop = [l for l in L if rx.search(json.loads(l)["case"])]
open(f"{d}/results_overlap_removed.jsonl", "w").write("\n".join(drop) + "\n")
open(f"{d}/results.jsonl", "w").write("\n".join(keep) + "\n")
print(len(keep), "kept,", len(drop), "removed")
PYEOF
echo "retime start load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $ST
$PY -I $G/bench/run_benchmark.py $B/plan_main_graph.json $D --tools pandia_graph --jobs 1 --threads 4 \
    --data-dir /home/gabriel/projects/pandia --only "$re" > $D/run_retime.log 2>&1
echo "retime rc=$? $(date) load: $(cut -d' ' -f1-3 /proc/loadavg)" >> $ST
for c in $cases; do cmp -s $D/$c/pandia_graph/pandia.fasta $B/scratch/first_run/$c.fasta || echo "retime: output of $c differs from first run" >> $ST; done
rm -f $B/TIMING_DONE; date > $B/TIMING_DONE
echo "TIMING_DONE written $(date)" >> $ST
