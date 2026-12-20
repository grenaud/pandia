"""Seed supp_graph/results_masked_msa_pandia_graph.jsonl with the stored masked entropies of the empirical cases
whose graph output is byte-identical to the stored output (same masked file, same evaluation)."""
import filecmp, json, os
R = "/dev/shm/bench_graph/bench_runs"
S = "/home/gabriel/projects/pandia/bench_runs"
out = os.path.join(R, "supp_graph", "results_masked_msa_pandia_graph.jsonl")
stored = {}
for l in open(os.path.join(R, "supp_cpp", "results_masked_msa_pandia_cpp.jsonl")):
    r = json.loads(l)
    stored[r["case"]] = r
done = set()
if os.path.exists(out):
    done = {json.loads(l)["case"] for l in open(out)}
k = 0
with open(out, "a") as fh:
    for c in sorted(stored):
        new = os.path.join(R, "pandia_graph", c, "pandia_graph", "pandia.fasta")
        old = os.path.join(S, "pandia_cpp", c, "pandia_cpp", "pandia.fasta")
        if c in done or not os.path.exists(new) or not filecmp.cmp(new, old, shallow=False):
            continue
        r = dict(stored[c], tool="pandia_graph", msa_source="identical to stored output")
        fh.write(json.dumps(r) + "\n")
        k += 1
print(f"seed_masked: {k} of {len(stored)} empirical cases reuse the stored masked entropy")
