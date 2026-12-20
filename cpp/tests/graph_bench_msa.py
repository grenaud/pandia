#!/usr/bin/env python3
"""MSA metrics (msa_len, msa_len_ratio, msa_gap_frac, wentropy, sp) for the timing runs of the graph
benchmark, computed with bench/evaluate.py exactly as run_benchmark.py does (MAFFT --retree 2
--maxiterate 0 --thread 4, mstatx wentropy). With STOREDDIR and STOREDTOOL, an output that is
byte-identical to a stored output of the same case (STOREDDIR/<case>/STOREDTOOL/pandia.fasta) gets
the stored metrics (STOREDDIR/results.jsonl), which come from the same evaluation of the same file;
every other output is evaluated here.
usage: graph_bench_msa.py NEWDIR [STOREDDIR STOREDTOOL]
       -> NEWDIR/results_msa.jsonl (one record per case and tool)"""
import filecmp, json, os, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bench"))
from evaluate import evaluate  # noqa: E402

if len(sys.argv) not in (2, 4):
    sys.exit(__doc__)
NEW = sys.argv[1]
STORED, STOOL = sys.argv[2:4] if len(sys.argv) == 4 else (None, None)
KEYS = ("msa_len", "msa_len_ratio", "msa_gap_frac", "wentropy", "sp")
stored = {}
if STORED:
    for line in open(os.path.join(STORED, "results.jsonl")):
        r = json.loads(line)
        if r["tool"] == STOOL:
            stored[r["case"]] = r
outp = os.path.join(NEW, "results_msa.jsonl")
done = set()
if os.path.exists(outp):
    for line in open(outp):
        r = json.loads(line)
        done.add((r["case"], r["tool"]))
recs = [json.loads(l) for l in open(os.path.join(NEW, "results.jsonl"))]
# cheap identical ones first, then by input size
for r in recs:
    if (r["case"], r["tool"]) in done:
        continue
    d = os.path.join(NEW, r["case"])
    out = os.path.join(d, r["tool"], "pandia.fasta")
    st = os.path.join(STORED, r["case"], STOOL, "pandia.fasta") if STORED else None
    rec = dict(r)
    if r.get("failed") or not os.path.exists(out):
        rec["msa_source"] = "failed"
    elif st and os.path.exists(st) and filecmp.cmp(out, st, shallow=False) and r["case"] in stored:
        s = stored[r["case"]]
        for k in KEYS:
            if k in s:
                rec[k] = s[k]
        rec["msa_source"] = "identical to stored output"
        # the stored evaluation also must agree on the non-MSA metrics
        for k in ("orient_acc", "start_err_mean", "valid"):
            if s.get(k) != r.get(k):
                rec["msa_source"] += f" (but {k} differs: {s.get(k)} vs {r.get(k)})"
    else:
        true_aln = os.path.join(d, "sim.true.fasta") if r["kind"] == "sim" and r["mode"] != "shift_partial" \
            else None
        ev = evaluate(out, os.path.join(d, "man.ref.fasta"), true_aln, msa=True, threads=4)
        for k in KEYS:
            if k in ev:
                rec[k] = ev[k]
        rec["msa_source"] = "computed"
        with open(os.path.join(d, f"eval_msa_{r['tool']}.json"), "w") as fh:
            json.dump(ev, fh, indent=1)
    with open(outp, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    print(r["case"], r["tool"], rec["msa_source"], rec.get("wentropy"), flush=True)
