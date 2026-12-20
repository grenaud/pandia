#!/bin/bash
# Numbers, tables and figures for the paper from the graph runs, and Supplementary Tables S1-S5.
# Cheap (about 2 min); run after msa_graph.sh.
set -eu
B=/dev/shm/bench_graph; R=$B/bench_runs; G=/home/gabriel/projects/pandia/pandia-graph
PY=/home/gabriel/projects/pandia/env/mamba/envs/pandia/bin/python
O=$B/paper_out
mkdir -p $O
$PY -I $G/analysis/paper_cpp.py --bench $R -o $O > $O/paper_cpp.log 2>&1
# Supplementary Tables S1, S2 (rotate comparison; rotate results are the stored ones)
$PY -I $G/analysis/supp_rotate.py --pandia-run $R/pandia_graph --pandia-tool pandia_graph \
    --pandia-msa $R/supp_graph/results_masked_msa_pandia_graph.jsonl --rotate-run $R/rotate --wall-digits 1 \
    --out $O/supp_rotate > $O/supp_rotate_numbers.txt
# supp_tables/tableS1..S5.tex in the format of the manuscript (table rows only)
mkdir -p $O/supp_tables
cp $O/supp_rotate_tableS1.tex $O/supp_tables/tableS1.tex
cp $O/supp_rotate_tableS2.tex $O/supp_tables/tableS2.tex
$PY -I - $O <<'PYEOF'
import sys
o = sys.argv[1]
for src, k in (("tab_sim_sp_start_tabular", 3), ("tab_runtime_tabular", 4), ("tab_heldout_tabular", 5)):
    L = open(f"{o}/tables/{src}.tex").read().splitlines()
    a = next(i for i, l in enumerate(L) if l.strip() == "\\midrule")
    b = next(i for i, l in enumerate(L) if l.strip() == "\\bottomrule")
    open(f"{o}/supp_tables/tableS{k}.tex", "w").write("\n".join(l.strip() for l in L[a + 1:b]) + "\n")
PYEOF
echo done
