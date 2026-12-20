#!/usr/bin/env python3
"""Benchmark pandia against MARS (and, in the supplementary comparisons, rotate and circuclust).

usage: run_benchmark.py PLAN.json OUTDIR [--jobs 2] [--threads 4] [--only REGEX] [--data-dir DIR]

PLAN.json:
{
  "root": "bench_data/sim_root.fasta",
  "empirical_dir": "bench_data/empirical",
  "tools": ["pandia", "mars"],
  "timeout_s": 10800,
  "cases": [
     {"kind": "sim", "n": 10, "depth": 0.05, "mode": "shift_rc", "reps": 5},
     {"kind": "emp", "dataset": "suina", "mode": "shift", "reps": 5}
  ]
}
Relative "root" and "empirical_dir" paths are resolved against --data-dir (default: the
repository root, the parent of bench/); absolute paths are used as they are.
Every (case, rep) gets a directory OUTDIR/<case_id>/ with the input, truth, tool
outputs (pandia/pandia.fasta, pandia/pandia.report.tsv, ...; mars/rotated.fasta) and
evaluations; results are appended to OUTDIR/results.jsonl. Finished (case, tool) pairs
are skipped, so the script can be re-run to resume.
"""
import argparse
import concurrent.futures as cf
import hashlib
import csv
import json
import os
import re
import signal
import shutil
import subprocess
import sys
import threading
import time

BENCH = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(BENCH)
SRC = os.path.join(REPO, "src")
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


def _group_rss_kb(pgid):
    """Sum of RSS (kB) over all processes in a process group (Linux /proc)."""
    tot = 0
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            with open(f"/proc/{pid}/stat") as fh:
                st = fh.read()
            fields = st[st.rindex(")") + 2:].split()
            if int(fields[2]) != pgid:          # field 5 (pgrp)
                continue
            with open(f"/proc/{pid}/status") as fh:
                for line in fh:
                    if line.startswith("VmRSS:"):
                        tot += int(line.split()[1])
                        break
        except (OSError, ValueError):
            pass
    return tot


def timed(cmd, log, timeout):
    """Run cmd in its own process group under /usr/bin/time -v. Returns
    (returncode|'timeout', wall_s, peak summed RSS of the process tree in kB, cpu_s)."""
    t0 = time.time()
    full = ["/usr/bin/time", "-v"] + cmd
    peak = [0]
    with open(log, "w") as fh:
        # child pythons import the pandia next to this harness, not whatever is installed
        env = dict(os.environ, PYTHONPATH=SRC + os.pathsep + os.environ.get("PYTHONPATH", ""))
        p = subprocess.Popen(full, stdout=fh, stderr=subprocess.STDOUT, start_new_session=True, env=env)
        stop = threading.Event()

        def sampler():
            while not stop.is_set():
                peak[0] = max(peak[0], _group_rss_kb(p.pid))
                stop.wait(0.2)
        th = threading.Thread(target=sampler, daemon=True)
        th.start()
        try:
            rc = p.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            rc = "timeout"
        stop.set()
        th.join()
    wall = time.time() - t0
    cpu = 0.0
    try:
        for line in open(log, errors="replace"):
            if "User time (seconds)" in line or "System time (seconds)" in line:
                cpu += float(line.split()[-1])
    except (OSError, ValueError):
        pass
    return rc, wall, peak[0] or None, round(cpu, 2)


plan_rotate_configs = {}
plan_circuclust_configs = {}


def run_tool(tool, d, threads, timeout, vg):
    inp = os.path.join(d, "input.fasta")
    od = os.path.join(d, tool)
    os.makedirs(od, exist_ok=True)
    log = os.path.join(od, "time.log")
    # never evaluate the output of an earlier attempt (pandia writes <od>/pandia.*, MARS
    # <od>/rotated.fasta; report.tsv/run.json are the names of earlier pandia versions)
    for f in ("rotated.fasta", "report.tsv", "run.json",
              "pandia.fasta", "pandia.report.tsv", "pandia.run.json"):
        if os.path.exists(os.path.join(od, f)):
            os.remove(os.path.join(od, f))
    if tool == "pandia":
        cmd = [sys.executable, "-m", "pandia", "-i", inp, "-o", os.path.join(od, "pandia"),
               "-t", str(threads), "--vg", vg]
        out = os.path.join(od, "pandia.fasta")
    elif tool == "pandia_cpp":
        # vg-free C++ reimplementation (cpp/); same outputs and report columns, prefix "pandia"
        exe = os.environ.get("PANDIA_CPP",
                             os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cpp", "bin", "pandia"))
        cmd = [exe, "-i", inp, "-o", os.path.join(od, "pandia"), "-t", str(threads)]
        out = os.path.join(od, "pandia.fasta")
    elif tool == "pandia_graph":
        # Pandia 2.0.0: C++ pipeline on the in-house variation graph; same outputs and
        # report columns as pandia_cpp, plus pandia.gfa
        exe = os.environ.get("PANDIA_GRAPH",
                             os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "cpp", "bin", "pandia"))
        cmd = [exe, "-i", inp, "-o", os.path.join(od, "pandia"), "-t", str(threads)]
        out = os.path.join(od, "pandia.fasta")
    elif tool in ("mars", "mars_exact"):
        out = os.path.join(od, "rotated.fasta")
        cmd = ["mars", "-a", "DNA", "-i", inp, "-o", out, "-m", "1" if tool == "mars_exact" else "0",
               "-T", str(threads)]
    elif tool.startswith("rotate"):
        # rotate (Durbin et al. 2023) rotates every record to start at a user-supplied anchor
        # string, searched on both strands; records without exactly one hit are dropped.
        # The anchor and mismatch budget come from the plan: "rotate_configs": {tool: [anchor, m]}
        anchor, mm = plan_rotate_configs[tool]
        out = os.path.join(od, "rotated.fasta")
        cmd = ["rotate", "-s", anchor, "-m", str(mm), "-o", out, inp]
    elif tool.startswith("circuclust"):
        # circuclust v2.0 (Edgar): UCLUST-style clustering with circular global alignment on both
        # strands. With -rotated, every cluster member is rotated (and reverse-complemented if it
        # hits the minus strand) to start where it aligns to the start of its centroid, the longest
        # sequence. Members of different clusters are not brought into a common frame.
        # (-rotate, which aligns all sequences to the first one, aborts on mitogenome-sized input:
        # "ViterbiFastMem, seqs too long".)
        out = os.path.join(od, "rotated.fasta")
        # minimum identity from the plan: "circuclust_configs": {tool: id}; default 0.5
        min_id = plan_circuclust_configs.get(tool, 0.5)
        cmd = ["circuclust", "-cluster", inp, "-id", str(min_id), "-threads", str(threads),
               "-rotated", out, "-tsvout", os.path.join(od, "hits.tsv")]
    elif tool == "anvio":
        # anvi'o v9 anvi-reorient-genomes (Eren & Henoch): every genome is rotated and, if needed,
        # reverse-complemented to match one automatically selected reference, itself rotated to a
        # conserved start; see bench/anvio_reorient.py (one FASTA per genome, output in input order)
        out = os.path.join(od, "rotated.fasta")
        cmd = [sys.executable, os.path.join(BENCH, "anvio_reorient.py"), inp, out, "--threads", str(threads)]
    elif tool == "input":
        return inp, 0, 0.0, None, 0.0
    else:
        raise ValueError(tool)
    rc, wall, rss, cpu = timed(cmd, log, timeout)
    return out, rc, wall, rss, cpu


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
    # the true alignment does not describe partially inverted sequences: no column truth then
    true_aln = os.path.join(d, "sim.true.fasta") if case["kind"] == "sim" and case["mode"] != "shift_partial" \
        else None
    out, rc, wall, rss, cpu = run_tool(tool, d, threads, plan.get("timeout_s", 10800), vg)
    rec = {"case": case["id"], "tool": tool, "kind": case["kind"], "mode": case["mode"], "rep": case["rep"],
           "n": case.get("n"), "depth": case.get("depth"), "dataset": case.get("dataset"),
           "rc": rc, "wall_s": round(wall, 2), "cpu_s": cpu, "max_rss_kb": rss,
           "threads": threads}
    # pandia exits 2 when some sequence could not be placed in the graph: the output is still
    # complete (those sequences are rotated by k-mer voting) and is evaluated like any other
    ok_rc = (0, 2) if tool in ("pandia", "pandia_cpp", "pandia_graph") else (0,)
    if tool in ("pandia", "pandia_cpp", "pandia_graph") and rc in ok_rc:
        rep = os.path.join(d, tool, "pandia.report.tsv")
        try:
            with open(rep) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
            notes = [(r.get("note") or "") for r in rows]
            rec["unplaced"] = sum(r.get("placed") != "True" for r in rows)
            rec["partial"] = sum("partial alignment" in n for n in notes)
            rec["components"] = len({r.get("component") for r in rows if r.get("placed") == "True"})
            rec["start_flags"] = sum("start disagrees" in n for n in notes)
        except (OSError, csv.Error) as e:
            rec["report_error"] = str(e)[-300:]
        if tool == "pandia_graph":
            try:
                with open(os.path.join(d, tool, "pandia.run.json")) as fh:
                    g = json.load(fh).get("graph", {})
                rec.update({f"graph_{k}": g[k] for k in ("nodes", "edges", "bp") if k in g})
            except (OSError, ValueError) as e:
                rec["report_error"] = str(e)[-300:]
    if rc in ok_rc and os.path.exists(out) and os.path.getsize(out) > 0:
        try:
            ev = evaluate(out, ref, true_aln, msa=plan.get("msa", True), threads=threads)
            rec.update({k: v for k, v in ev.items() if k != "per_seq"})
            # write then rename: a fresh file even if the old name is a hard link to another run
            ej = os.path.join(d, f"eval_{tool}.json")
            with open(ej + ".tmp", "w") as fh:
                json.dump(ev, fh, indent=1)
            os.replace(ej + ".tmp", ej)
        except Exception as e:  # noqa: BLE001
            rec["eval_error"] = str(e)[-500:]
    else:
        rec["failed"] = True
    if tool in ("pandia", "pandia_graph"):
        gfa = os.path.join(d, tool, "pandia.gfa")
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
    ap.add_argument("--tools", help="comma-separated subset of tools to run (e.g. pandia)")
    ap.add_argument("--vg", default=os.environ.get("PANDIA_VG", "vg"))
    ap.add_argument("--data-dir", default=REPO,
                    help="directory against which relative 'root' and 'empirical_dir' plan paths are "
                         "resolved (default: the repository root, the parent of bench/)")
    a = ap.parse_args()
    plan = json.load(open(a.plan))
    plan_rotate_configs.update(plan.get("rotate_configs", {}))
    plan_circuclust_configs.update(plan.get("circuclust_configs", {}))
    for key in ("root", "empirical_dir"):
        if key in plan and not os.path.isabs(plan[key]):
            plan[key] = os.path.join(os.path.abspath(a.data_dir), plan[key])
    os.makedirs(a.outdir, exist_ok=True)
    results = os.path.join(a.outdir, "results.jsonl")
    done = done_set(results)
    tools = plan.get("tools", ["pandia", "mars"]) + ["input"]
    if a.tools:
        want = [t.strip() for t in a.tools.split(",") if t.strip()]
        bad = [t for t in want if t not in tools]
        if bad:
            ap.error(f"unknown tool(s): {','.join(bad)}")
        tools = [t for t in tools if t in want]
    cases = case_list(plan)
    if a.only:
        cases = [c for c in cases if re.search(a.only, c["id"])]
    # prepare inputs serially (cheap), then run tool jobs; largest n first.
    # Use --jobs 1 for timing-quality runs (evaluation then never overlaps a timed run).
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
