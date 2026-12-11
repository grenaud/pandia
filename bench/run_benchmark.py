#!/usr/bin/env python3
"""Benchmark panthous against MARS.

usage: run_benchmark.py PLAN.json OUTDIR [--jobs 2] [--threads 4] [--only REGEX]

PLAN.json:
{
  "root": "bench_data/sim_root.fasta",
  "empirical_dir": "bench_data/empirical",
  "tools": ["panthous", "mars"],
  "timeout_s": 10800,
  "cases": [
     {"kind": "sim", "n": 10, "depth": 0.05, "mode": "shift_rc", "reps": 5},
     {"kind": "emp", "dataset": "suina", "mode": "shift", "reps": 5}
  ]
}
Every (case, rep) gets a directory OUTDIR/<case_id>/ with the input, truth, tool
outputs and evaluations; results are appended to OUTDIR/results.jsonl. Finished
(case, tool) pairs are skipped, so the script can be re-run to resume.
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time

BENCH = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(os.path.dirname(BENCH), "src")
sys.path.insert(0, BENCH)
sys.path.insert(0, SRC)
from evaluate import evaluate  # noqa: E402

LOCK = threading.Lock()


def case_list(plan):
    out = []
    for c in plan["cases"]:
        for rep in range(c.get("reps", 1)):
            if c["kind"] == "sim":
                cid = f"sim_n{c['n']}_d{c['depth']}_{c['mode']}_r{rep}"
            else:
                cid = f"emp_{c['dataset']}_{c['mode']}_r{rep}"
            seed = int(hashlib.sha256(cid.encode()).hexdigest()[:8], 16)
            out.append(dict(c, rep=rep, id=cid, seed=seed))
    return out


def sh(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)} failed:\n{r.stdout[-2000:]}\n{r.stderr[-3000:]}")
    return r


def prepare(case, plan, outdir):
    d = os.path.join(outdir, case["id"])
    os.makedirs(d, exist_ok=True)
    inp = os.path.join(d, "input.fasta")
    if os.path.exists(inp):
        return d
    py = sys.executable
    if case["kind"] == "sim":
        sh([py, os.path.join(BENCH, "simulate.py"), os.path.join(d, "sim"), str(case["n"]), str(case["depth"]),
            str(case["seed"] % 2_000_000_000), plan["root"]])
        src = os.path.join(d, "sim.ref.fasta")
    else:
        src = os.path.join(plan["empirical_dir"], f"{case['dataset']}.fasta")
    sh([py, os.path.join(BENCH, "manipulate.py"), src, os.path.join(d, "man"), case["mode"], str(case["seed"])])
    os.rename(os.path.join(d, "man.fasta"), inp)
    return d


def timed(cmd, log, timeout):
    t0 = time.time()
    full = ["/usr/bin/time", "-v"] + cmd
    try:
        with open(log, "w") as fh:
            r = subprocess.run(full, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout)
        rc = r.returncode
    except subprocess.TimeoutExpired:
        rc = "timeout"
    wall = time.time() - t0
    rss = None
    try:
        for line in open(log, errors="replace"):
            if "Maximum resident set size" in line:
                rss = int(line.split()[-1])
    except OSError:
        pass
    return rc, wall, rss


def run_tool(tool, d, threads, timeout, vg):
    inp = os.path.join(d, "input.fasta")
    od = os.path.join(d, tool)
    os.makedirs(od, exist_ok=True)
    log = os.path.join(od, "time.log")
    if tool == "panthous":
        cmd = [sys.executable, "-m", "panthous", inp, "-o", od, "-t", str(threads), "--vg", vg]
        out = os.path.join(od, "rotated.fasta")
    elif tool == "mars":
        out = os.path.join(od, "rotated.fasta")
        cmd = ["mars", "-a", "DNA", "-i", inp, "-o", out, "-m", "0", "-T", str(threads)]
    elif tool == "input":
        return inp, 0, 0.0, None
    else:
        raise ValueError(tool)
    rc, wall, rss = timed(cmd, log, timeout)
    return out, rc, wall, rss


def done_set(results):
    s = set()
    if os.path.exists(results):
        for line in open(results):
            try:
                r = json.loads(line)
                s.add((r["case"], r["tool"]))
            except Exception:  # noqa: BLE001
                pass
    return s


def job(case, tool, plan, outdir, threads, results, vg):
    d = prepare(case, plan, outdir)
    ref = os.path.join(d, "man.ref.fasta")
    true_aln = os.path.join(d, "sim.true.fasta") if case["kind"] == "sim" else None
    out, rc, wall, rss = run_tool(tool, d, threads, plan.get("timeout_s", 10800), vg)
    rec = {"case": case["id"], "tool": tool, "kind": case["kind"], "mode": case["mode"], "rep": case["rep"],
           "n": case.get("n"), "depth": case.get("depth"), "dataset": case.get("dataset"),
           "rc": rc, "wall_s": round(wall, 2), "max_rss_kb": rss}
    if rc == 0 and os.path.exists(out) and os.path.getsize(out) > 0:
        try:
            ev = evaluate(out, ref, true_aln, msa=plan.get("msa", True), threads=threads)
            rec.update({k: v for k, v in ev.items() if k != "per_seq"})
            with open(os.path.join(d, f"eval_{tool}.json"), "w") as fh:
                json.dump(ev, fh, indent=1)
        except Exception as e:  # noqa: BLE001
            rec["eval_error"] = str(e)[-500:]
    else:
        rec["failed"] = True
    if tool == "panthous":
        gfa = os.path.join(d, tool, "graph.gfa")
        if plan.get("drop_gfa", True) and os.path.exists(gfa):
            os.remove(gfa)
    with LOCK:
        with open(results, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
    print(f"{case['id']:40s} {tool:9s} rc={rc} {wall:8.1f}s "
          f"orient={rec.get('orient_acc', 'NA')} sp={rec.get('sp', 'NA')} went={rec.get('wentropy', 'NA')}",
          flush=True)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("plan")
    ap.add_argument("outdir")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--only")
    ap.add_argument("--vg", default=os.environ.get("PANTHOUS_VG", "vg"))
    a = ap.parse_args()
    plan = json.load(open(a.plan))
    os.makedirs(a.outdir, exist_ok=True)
    results = os.path.join(a.outdir, "results.jsonl")
    done = done_set(results)
    tools = plan.get("tools", ["panthous", "mars"]) + ["input"]
    cases = case_list(plan)
    if a.only:
        cases = [c for c in cases if re.search(a.only, c["id"])]
    # prepare inputs serially (cheap), then run tool jobs in parallel; slow MARS jobs first
    for c in cases:
        prepare(c, plan, a.outdir)
    todo = [(c, t) for c in cases for t in tools if (c["id"], t) not in done]
    todo.sort(key=lambda ct: (ct[1] == "input", -(ct[0].get("n") or 0)))
    print(f"{len(cases)} cases, {len(todo)} jobs to run", flush=True)
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(job, c, t, plan, a.outdir, a.threads, results, a.vg) for c, t in todo]
        for f in cf.as_completed(futs):
            try:
                f.result()
            except Exception as e:  # noqa: BLE001
                print("JOB ERROR:", e, flush=True)


if __name__ == "__main__":
    main()
