#!/usr/bin/env python3
"""Numbers, tables and figures for the Results of the manuscript (C++ Pandia, MARS, circuclust and anvi'o).

Pandia is version 2.0.0 (the variation-graph version, tool pandia_graph); its run directories are given in
LAYOUT below. Inside the script and in numbers.json, Pandia is the tool key "pandia".

Tools (results.jsonl "tool" field) and where they come from, relative to --bench (bench_runs):
  pandia           pandia_graph/results.jsonl (tool pandia_graph)              (main benchmark, 142 cases)
  mars, input      full/results.jsonl; the MARS cases of mars_rerun/results.jsonl replace the same cases
  circuclust       circuclust/results.jsonl (circuclust v2.0, -id 0.5)
  circuclust_id03  circuclust/results.jsonl (-id 0.3)
  anvio            anvio/results.jsonl (anvi'o v9 anvi-reorient-genomes, defaults, reference chosen automatically);
                   per case anvio/<case>/anvio/{anvio_status.tsv, anvio.log}: per-genome status and number of
                   output records, and the anvi'o log (the last line matching "Error" is the abort message)
Optional blocks, each skipped with a message when its input does not exist yet (<P> = Pandia's file tag,
'graph'):
  scaling          circuclust, circuclust_id03, anvio from scaling_cpp/results.jsonl (anvio logs in
                   scaling_cpp/<case>/anvio/), MARS from scaling/results.jsonl, Pandia from
                   scaling_graph/results.jsonl
  deep divergence  stress/d<depth>_s<seed>/{eval_<P>.json, time_<P>.txt, out_<P>/pandia.report.tsv,
                   eval_cc0.5.json, eval_cc0.3.json, time_cc0.5.txt, time_cc0.3.txt,
                   eval_anvio.json, time_anvio.txt, out_anvio/{anvio_status.tsv, anvio.log}}
  Sarcopterygii    sarco_raw_<P>/{pandia.run.json, pandia.report.tsv, run.log, eval.json,
  as deposited     eval_deposited.json}
  held-out sims    circuclust, circuclust_id03, anvio from heldout/results.jsonl (anvio logs in
                   heldout/<case>/anvio/); Pandia from heldout_graph/results.jsonl
anvi'o runs that abort (rc != 0, no output) are failed runs like any other: they lose every pairwise
comparison, are left out of the means, count as not correctly oriented, and are drawn as crosses in the
figures. Genomes anvi'o leaves out of a completed run count as invalid (not correctly oriented).
The Python/vg runs (full_v3, tool "pandia") are not used.

Per-case ranking (as defined in the paper): orientation accuracy first; if equal, weighted column
entropy, differences <= 5e-4 counting as ties; a failed output loses. A case with no record at all for
a tool (a run still pending) is left out of the counts and listed under "missing", unless
--missing-loses is given.

Outputs in OUTDIR: numbers.json, numbers.md, tables/*.tex, figures/*.{pdf,png}.

usage: paper_cpp.py [--bench DIR] [-o OUTDIR] [--missing-loses] [--no-figures]
example (from the project root):
  env/mamba/envs/pandia/bin/python pandia-graph/analysis/paper_cpp.py --bench bench_runs -o paper_out
"""
import argparse
import collections
import csv
import glob
import json
import math
import os
import re
import statistics as st
import sys

TIE = 5e-4          # entropy differences up to this value are ties
SP_EQ = 1e-9        # SP scores closer than this are equal
TOOLS = ["pandia", "circuclust", "circuclust_id03", "mars", "anvio"]
SHORT = {"pandia": "P", "circuclust": "C", "circuclust_id03": "C3", "mars": "M", "anvio": "A", "input": "in"}
NAME = {"pandia": "Pandia", "circuclust": "circuclust (id 0.5)", "circuclust_id03": "circuclust (id 0.3)",
        "mars": "MARS", "anvio": "anvi'o", "input": "raw input"}
PAIRS = [("pandia", "mars"), ("pandia", "circuclust"), ("pandia", "circuclust_id03"),
         ("circuclust", "mars"), ("circuclust", "circuclust_id03"),
         ("pandia", "anvio"), ("circuclust_id03", "anvio"), ("anvio", "mars")]
MODE_TEX = {"shift": "R", "shift_rc": "R+RC", "shift_partial": "R+PI"}
EMP_ORDER = ["suina", "apes6", "animals10", "hominoidea", "mammals22", "mammalia", "eutheria", "tetrapoda",
             "haplorrhini", "sarcopterygii"]
EMP_TEX = {"suina": "Suina", "apes6": "Apes6", "animals10": "Animals10", "hominoidea": "Hominoidea",
           "mammals22": "Mammals22", "mammalia": "Mammalia", "eutheria": "Eutheria", "tetrapoda": "Tetrapoda",
           "haplorrhini": "Haplorrhini", "sarcopterygii": "Sarcopterygii"}
MODES = ["shift", "shift_rc", "shift_partial"]
# Where the Pandia runs are (relative to --bench). "tool" is the tool name in results.jsonl and the per-case
# subdirectory (<case>/<tool>/pandia.*, <case>/eval_<tool>.json); "tag" is the file tag of the deep-divergence
# runs (stress/*/eval_<tag>.json, time_<tag>.txt, out_<tag>/).
LAYOUT = {"tool": "pandia_graph", "main": "pandia_graph", "heldout": "heldout_graph",
          "scaling": "scaling_graph", "tag": "graph", "sarco": "sarco_raw_graph",
          "timing": "one job at a time, four threads, MAFFT evaluation after all timed runs"}
PL = LAYOUT
WARN = []


def warn(msg):
    WARN.append(msg)
    print("NOTE:", msg, file=sys.stderr)


# ----------------------------------------------------------------------------------------------- loading

def load(path, tools):
    """{tool: {case: record}} for the given tools; each record gets '_dir' = its run directory and '_sub' =
    its tool name on disk. The tool key "pandia" stands for the records of PL["tool"] (pandia_graph)."""
    out = {t: {} for t in tools}
    key = {t: t for t in tools if t != "pandia"}
    if "pandia" in tools:
        key[PL["tool"]] = "pandia"
    if not os.path.exists(path):
        return out
    d = os.path.dirname(path)
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            if r.get("tool") in key:
                r["_dir"] = d
                r["_sub"] = r["tool"]
                out[key[r["tool"]]][r["case"]] = r
    return out


def fill_n(T, tools, refs):
    """A failed run that was never evaluated can lack 'n' (number of genomes; e.g. an aborted anvi'o run on an
    empirical set): take it from the same case of the first reference tool that has it."""
    for t in tools:
        for c, r in T.get(t, {}).items():
            if r.get("n") is None:
                for ref in refs:
                    if (T.get(ref, {}).get(c) or {}).get("n") is not None:
                        r["n"] = T[ref][c]["n"]
                        break


def failed(r):
    return (r is None or r.get("failed") or r.get("wentropy") is None or r.get("orient_acc") is None
            or r.get("eval_error"))


def mean(xs):
    xs = [x for x in xs if x is not None and not (isinstance(x, float) and math.isnan(x))]
    return st.mean(xs) if xs else None


def quantiles(xs):
    xs = sorted(xs)
    if not xs:
        return None
    def q(p):
        k = (len(xs) - 1) * p
        lo, hi = math.floor(k), math.ceil(k)
        return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)
    return {"n": len(xs), "min": xs[0], "q25": q(0.25), "median": q(0.5), "q75": q(0.75), "max": xs[-1],
            "mean": st.mean(xs)}


def rnd(x, nd=6):
    if isinstance(x, float):
        return round(x, nd)
    if isinstance(x, dict):
        return {k: rnd(v, nd) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rnd(v, nd) for v in x]
    return x


def size_class(r):
    return "small" if (r.get("n") or 0) <= 50 else "large"


def kind_mode(r):
    return f"{r['kind']} {MODE_TEX[r['mode']]}"


def group_key(r):
    if r["kind"] == "sim":
        return (0, r["n"], MODES.index(r["mode"]), r["depth"])
    return (1, EMP_ORDER.index(r["dataset"]) if r["dataset"] in EMP_ORDER else 99, MODES.index(r["mode"]),
            r["dataset"])


def group_label(r):
    if r["kind"] == "sim":
        return f"sim n={r['n']} d={r['depth']} {MODE_TEX[r['mode']]}"
    return f"{EMP_TEX.get(r['dataset'], r['dataset'])} {MODE_TEX[r['mode']]}"


def read_json(p):
    try:
        with open(p) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def read_report(p):
    try:
        with open(p) as fh:
            return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
    except OSError:
        return None


def read_truth(p):
    rows = read_report(p)
    return {r["name"]: r for r in rows} if rows else {}


# ------------------------------------------------------------------------------------------- per sequence

def eval_json(tool, rec):
    if rec is None:
        return None
    return read_json(os.path.join(rec["_dir"], rec["case"], f"eval_{rec.get('_sub', tool)}.json"))


def misoriented(ev):
    """Names of sequences counted as wrongly oriented (or invalid) by evaluate.py."""
    if not ev or "per_seq" not in ev:
        return None
    ps = ev["per_seq"]
    strands = {n: (1 if p["strand"] == "+" else -1) * p["db_orient"] for n, p in ps.items() if p.get("valid")}
    vals = list(strands.values())
    modal = 1 if vals.count(1) >= vals.count(-1) else -1
    return sorted(n for n, p in ps.items() if not p.get("valid") or strands[n] != modal)


def flipped_vs_input(ev, truth):
    """(number of sequences whose output strand differs from their input strand, number evaluated)."""
    if not ev or "per_seq" not in ev or not truth:
        return None
    k = m = 0
    for n, p in ev["per_seq"].items():
        if not p.get("valid") or n not in truth:
            continue
        in_strand = "-" if truth[n]["rc"] == "1" else "+"
        m += 1
        k += p["strand"] != in_strand
    return k, m


def circuclust_clusters(path):
    """{centroid: [members incl. centroid]} from circuclust -tsvout hits.tsv (C / H lines)."""
    cl = collections.OrderedDict()
    try:
        with open(path) as fh:
            for line in fh:
                f = [x.split()[0] if x.strip() else x for x in line.rstrip("\n").split("\t")]  # names: first word
                if f[0] == "C":
                    cl.setdefault(f[1], []).insert(0, f[1])
                elif f[0] == "H":
                    cl.setdefault(f[2], []).append(f[1])
    except OSError:
        return None
    return cl


# -------------------------------------------------------------------------------------------- anvi'o

def anvio_status(run_dir):
    """[(name, status, n_output_records)] from the wrapper's anvio_status.tsv, or None if absent."""
    rows = read_report(os.path.join(run_dir, "anvio_status.tsv"))
    if rows is None:
        return None
    return [(x["name"], x.get("status") or "NA", int(x["n_records"]) if (x.get("n_records") or "").isdigit() else 0)
            for x in rows]


def anvio_error(run_dir):
    """Last line of anvio.log that contains 'Error' ('' if none; None if there is no log)."""
    last = ""
    try:
        with open(os.path.join(run_dir, "anvio.log"), errors="replace") as fh:
            for line in fh:
                if "Error" in line:
                    last = line.strip()
    except OSError:
        return None
    return last


def anvio_block(items):
    """anvi'o run outcomes. items: dicts with case, group, n, failed, run_dir, orient_acc, eval (evaluate.py JSON).

    Aborted runs (no output) are tallied by group and by the last 'Error' line of anvio.log. On completed runs:
    genomes left out of the output (anvio_status.tsv n_records != 1), the per-genome status of anvi'o's final
    report, and genomes written in the wrong orientation (valid but not in the modal orientation)."""
    out = {"runs": len(items), "completed": 0, "aborted": 0, "aborted_by_group": collections.OrderedDict(),
           "aborted_cases": [], "abort_errors": collections.Counter(), "aborted_wall_s_range": None,
           "completed_error_lines": collections.Counter(), "status_missing": [],
           "runs_with_omitted_genomes": 0, "omitted_genomes": 0, "omitted_by_status": collections.Counter(),
           "omitted_detail": [], "genomes_in_completed_runs": 0, "status_counts_completed": collections.Counter(),
           "status_outcome": {}, "cases_orient_lt1": 0, "cases_with_misoriented_written_genome": 0,
           "misoriented_written_genomes": 0, "status_of_misoriented_written": collections.Counter(),
           "misoriented_detail": []}
    walls = []
    for it in items:
        g = out["aborted_by_group"].setdefault(it["group"], {"runs": 0, "aborted": 0})
        g["runs"] += 1
        d = it["run_dir"]
        err = anvio_error(d)
        if it["failed"]:
            out["aborted"] += 1
            g["aborted"] += 1
            out["aborted_cases"].append(it["case"])
            out["abort_errors"][err or ("no anvio.log" if err is None else "no line matching Error")] += 1
            if it.get("wall_s") is not None:
                walls.append(it["wall_s"])
            continue
        out["completed"] += 1
        if err:
            out["completed_error_lines"][err] += 1
        stt = anvio_status(d)
        if stt is None:
            out["status_missing"].append(it["case"])
            stt = []
        smap = {n: s for n, s, _ in stt}
        out["genomes_in_completed_runs"] += len(stt)
        out["status_counts_completed"].update(s for _, s, _ in stt)
        om = [[n, s, k] for n, s, k in stt if k != 1]
        if om:
            out["runs_with_omitted_genomes"] += 1
            out["omitted_genomes"] += len(om)
            out["omitted_by_status"].update(s for _, s, _ in om)
            out["omitted_detail"].append({"case": it["case"], "n": it["n"], "omitted": om})
        if it.get("orient_acc") is not None and it["orient_acc"] < 1 - 1e-12:
            out["cases_orient_lt1"] += 1
        ev = it.get("eval")
        mis = misoriented(ev)
        if mis is None:
            continue
        ps = ev["per_seq"]
        wrong = sorted(n for n in mis if ps[n].get("valid"))
        for n, p in ps.items():
            if not p.get("valid"):
                continue
            so = out["status_outcome"].setdefault(smap.get(n, "?"), {"genomes": 0, "misoriented": 0,
                                                                     "with_start_err": 0, "start_err_le10": 0})
            so["genomes"] += 1
            so["misoriented"] += n in wrong
            if n not in wrong and p.get("start_err") is not None:
                so["with_start_err"] += 1
                so["start_err_le10"] += p["start_err"] <= 10
        if wrong:
            out["cases_with_misoriented_written_genome"] += 1
            out["misoriented_written_genomes"] += len(wrong)
            out["status_of_misoriented_written"].update(smap.get(n, "?") for n in wrong)
            out["misoriented_detail"].append({"case": it["case"], "n": it["n"], "misoriented": wrong,
                                              "status": [smap.get(n, "?") for n in wrong]})
    out["aborted_by_group"] = collections.OrderedDict((k, v) for k, v in out["aborted_by_group"].items() if v["aborted"])
    out["aborted_wall_s_range"] = [min(walls), max(walls)] if walls else None
    out["cases_not_correctly_oriented_incl_aborted"] = out["aborted"] + out["cases_orient_lt1"]
    for k in ("abort_errors", "completed_error_lines", "omitted_by_status", "status_counts_completed",
              "status_of_misoriented_written"):
        out[k] = dict(out[k].most_common())
    return out


def anvio_items(recs, cases, sub="anvio"):
    """anvio_block items from results.jsonl records (main benchmark, held-out, scaling)."""
    items = []
    for c in cases:
        r = recs.get(c)
        if r is None:
            continue
        items.append({"case": c, "group": group_label(r), "n": r.get("n"), "failed": bool(failed(r)),
                      "run_dir": os.path.join(r["_dir"], c, sub), "orient_acc": r.get("orient_acc"),
                      "wall_s": r.get("wall_s"), "eval": None if failed(r) else eval_json("anvio", r)})
    return items


# -------------------------------------------------------------------------------------------- ranking

def compare(a, b):
    """Paper ranking. Returns (winner in {'a','b','tie'}, criterion, detail)."""
    fa, fb = failed(a), failed(b)
    if fa or fb:
        if fa and fb:
            return "tie", "both failed", {}
        return ("b" if fa else "a"), "failure", {}
    oa, ob = a["orient_acc"], b["orient_acc"]
    if abs(oa - ob) > 1e-12:
        return ("a" if oa > ob else "b"), "orientation", {"a": oa, "b": ob}
    ea, eb = a["wentropy"], b["wentropy"]
    det = {"a": ea, "b": eb, "diff": ea - eb}
    if abs(ea - eb) <= TIE:
        return "tie", "entropy tie", det
    return ("a" if ea < eb else "b"), "entropy", det


def ranking(T, ta, tb, cases, missing_loses):
    res = {"tool_a": ta, "tool_b": tb, "a_wins": 0, "b_wins": 0, "ties": 0,
           "a_wins_by": collections.Counter(), "b_wins_by": collections.Counter(), "missing": [],
           "by_kind_mode": collections.defaultdict(lambda: collections.Counter()),
           "a_won": [], "b_won": [], "tie_cases": collections.Counter()}
    for c in cases:
        a, b = T[ta].get(c), T[tb].get(c)
        if (a is None or b is None) and not missing_loses:
            res["missing"].append({"case": c, "missing": [t for t, r in ((ta, a), (tb, b)) if r is None]})
            continue
        ref = a or b
        w, crit, det = compare(a, b)
        km = kind_mode(ref)
        if w == "tie":
            res["ties"] += 1
            res["by_kind_mode"][km]["tie"] += 1
            res["tie_cases"][km] += 1
            continue
        key = "a" if w == "a" else "b"
        res[f"{key}_wins"] += 1
        res[f"{key}_wins_by"][crit] += 1
        res["by_kind_mode"][km][f"{key}_wins"] += 1
        item = {"case": c, "criterion": crit}
        if crit == "orientation":
            item.update({f"orient_{SHORT[ta]}": det["a"], f"orient_{SHORT[tb]}": det["b"]})
        elif crit == "entropy":
            item.update({f"went_{SHORT[ta]}": det["a"], f"went_{SHORT[tb]}": det["b"]})
        res[f"{key}_won"].append(item)
    res["by_kind_mode"] = {k: dict(v) for k, v in sorted(res["by_kind_mode"].items())}
    res["a_wins_by"], res["b_wins_by"] = dict(res["a_wins_by"]), dict(res["b_wins_by"])
    res["tie_cases"] = dict(res["tie_cases"])
    # entropy ties: the largest |difference| among them
    tied = [abs(T[ta][c]["wentropy"] - T[tb][c]["wentropy"]) for c in cases
            if T[ta].get(c) and T[tb].get(c) and not failed(T[ta][c]) and not failed(T[tb][c])
            and compare(T[ta][c], T[tb][c])[1] == "entropy tie"]
    res["max_abs_entropy_diff_among_ties"] = max(tied) if tied else None
    res["decided"] = res["a_wins"] + res["b_wins"] + res["ties"]
    return res


# -------------------------------------------------------------------------------------- main benchmark

def per_group(T, cases, tools):
    G = collections.OrderedDict()
    for c in sorted(cases, key=lambda c: group_key(T["input"].get(c) or next(T[t][c] for t in tools if c in T[t]))):
        r = T["input"].get(c) or next(T[t][c] for t in tools if c in T[t])
        G.setdefault(group_label(r), {"key": group_key(r), "rec": r, "cases": []})["cases"].append(c)
    out = collections.OrderedDict()
    for g, d in G.items():
        r0 = d["rec"]
        row = {"kind": r0["kind"], "n": r0["n"], "depth": r0["depth"], "dataset": r0["dataset"],
               "mode": r0["mode"], "reps": len(d["cases"]), "cases": d["cases"]}
        for t in tools + ["input"]:
            rs = [T[t].get(c) for c in d["cases"]]
            ok = [x for x in rs if not failed(x)]
            row[t] = {"n_records": sum(x is not None for x in rs), "n_ok": len(ok),
                      "orient_acc": mean([x["orient_acc"] for x in ok]),
                      "sp": mean([x.get("sp") for x in ok]),
                      "wentropy": mean([x["wentropy"] for x in ok]),
                      "start_err_mean": mean([x.get("start_err_mean") for x in ok]),
                      "start_within10": mean([x.get("start_within10") for x in ok]),
                      "msa_len_ratio": mean([x.get("msa_len_ratio") for x in ok]),
                      "wall_s": mean([x.get("wall_s") for x in rs if x]) if t != "input" else None,
                      "max_rss_mb": mean([(x.get("max_rss_kb") or 0) / 1024 for x in rs if x and x.get("max_rss_kb")])
                      if t != "input" else None,
                      # the same over completed runs only (an aborted run's time says nothing about the method)
                      "wall_s_ok": mean([x.get("wall_s") for x in ok]) if t != "input" else None,
                      "max_rss_mb_ok": mean([x["max_rss_kb"] / 1024 for x in ok if x.get("max_rss_kb")])
                      if t != "input" else None}
        out[g] = row
    return out


def orientation_block(T, cases, tools):
    res = {}
    for t in tools + ["input"]:
        rs = [T[t][c] for c in cases if c in T[t] and not failed(T[t][c])]
        bad = [r for r in rs if r["orient_acc"] < 1 - 1e-12]
        nseq = sum(round(r["n"] * (1 - r["orient_acc"])) for r in rs)
        flips = [0, 0]
        for r in rs:
            ev = eval_json(t, r) if t != "input" else None
            truth = read_truth(os.path.join(r["_dir"], r["case"], "man.truth.tsv"))
            fv = flipped_vs_input(ev, truth) if ev else None
            if fv:
                flips[0] += fv[0]
                flips[1] += fv[1]
        nfail = sum(1 for c in cases if c in T[t] and failed(T[t][c]))
        res[t] = {"cases_evaluated": len(rs), "cases_orient_lt1": len(bad), "cases_failed": nfail,
                  "cases_not_correctly_oriented_incl_failed": len(bad) + nfail,
                  "cases_orient_lt1_by_kind_mode": dict(collections.Counter(kind_mode(r) for r in bad)),
                  "misoriented_sequences": nseq, "sequences_total": sum(r["n"] for r in rs),
                  "orient_acc_min": min((r["orient_acc"] for r in rs), default=None),
                  "cases": [{"case": r["case"], "n": r["n"], "orient_acc": r["orient_acc"],
                             "misoriented": round(r["n"] * (1 - r["orient_acc"]))} for r in bad]}
        if t != "input":
            res[t]["sequences_flipped_relative_to_input"] = flips[0]
            res[t]["sequences_with_eval"] = flips[1]
    # MARS and circuclust per kind/mode orientation range
    for t in tools:
        per = collections.defaultdict(list)
        for c in cases:
            r = T[t].get(c)
            if r and not failed(r):
                per[kind_mode(r)].append(r["orient_acc"])
        res[t]["orient_acc_range_by_kind_mode"] = {k: [min(v), max(v)] for k, v in sorted(per.items())}
    return res


def circuclust_block(T, cases, tool):
    out = {"cases": 0, "cases_multi_cluster": 0, "clusters_max": 0, "detail": [], "hits_missing": 0,
           "misoriented_total": 0, "misoriented_outside_largest": 0, "outside_largest_total": 0,
           "cases_misoriented_single_cluster": []}
    for c in cases:
        r = T[tool].get(c)
        if r is None:
            continue
        cl = circuclust_clusters(os.path.join(r["_dir"], c, tool, "hits.tsv"))
        if cl is None:
            out["hits_missing"] += 1
            continue
        out["cases"] += 1
        sizes = sorted(((len(m), k) for k, m in cl.items()), reverse=True)
        largest = cl[sizes[0][1]]
        outside = sorted(set(x for m in cl.values() for x in m) - set(largest))
        mis = misoriented(eval_json(tool, r)) or []
        out["clusters_max"] = max(out["clusters_max"], len(cl))
        out["misoriented_total"] += len(mis)
        out["outside_largest_total"] += len(outside)
        out["misoriented_outside_largest"] += len(set(mis) & set(outside))
        if len(cl) > 1 or mis:
            out["detail"].append({"case": c, "n": r["n"], "clusters": len(cl),
                                  "cluster_sizes": [s for s, _ in sizes], "outside_largest": outside,
                                  "misoriented": mis, "misoriented_outside_largest": sorted(set(mis) & set(outside)),
                                  "orient_acc": r.get("orient_acc"), "wentropy": r.get("wentropy"),
                                  "wentropy_pandia": (T["pandia"].get(c) or {}).get("wentropy"),
                                  "wentropy_input": (T["input"].get(c) or {}).get("wentropy")})
        if len(cl) > 1:
            out["cases_multi_cluster"] += 1
        elif mis:
            out["cases_misoriented_single_cluster"].append(c)
    return out


def start_block(T, cases, tools):
    res = {}
    for t in tools:
        rs = [T[t][c] for c in cases if c in T[t] and not failed(T[t][c]) and T[t][c].get("start_err_mean") is not None]
        if not rs:
            continue
        e = [r["start_err_mean"] for r in rs]
        nseq = sum(r["n"] for r in rs)
        res[t] = {"cases": len(rs), "start_err_mean_per_case": quantiles(e),
                  "cases_zero": sum(x == 0 for x in e), "cases_le1": sum(x <= 1 for x in e),
                  "cases_le5": sum(x <= 5 for x in e),
                  "cases_all_within10": sum(r["start_within10"] >= 1 - 1e-12 for r in rs),
                  "frac_sequences_within10": sum(r["start_within10"] * r["n"] for r in rs) / nseq,
                  "frac_sequences_within100": sum(r["start_within100"] * r["n"] for r in rs) / nseq,
                  "start_err_median_max": max(r["start_err_median"] for r in rs),
                  "by_mode": {MODE_TEX[m]: {"cases": len(v), "mean_of_case_means": mean([r["start_err_mean"] for r in v]),
                                            "max_case_mean": max(r["start_err_mean"] for r in v),
                                            "frac_within10": sum(r["start_within10"] * r["n"] for r in v) / sum(r["n"] for r in v)}
                              for m in MODES for v in [[r for r in rs if r["mode"] == m]] if v},
                  "worst": [{"case": r["case"], "start_err_mean": r["start_err_mean"],
                             "start_err_median": r["start_err_median"], "start_within10": r["start_within10"],
                             "orient_acc": r["orient_acc"]}
                            for r in sorted(rs, key=lambda r: -r["start_err_mean"])[:6]]}
    return res


def sp_block(T, cases, ref, others):
    res = {}
    for t in others:
        rows = [(c, T[ref][c]["sp"], T[t][c]["sp"], T[ref][c]["mode"]) for c in cases
                if c in T[ref] and c in T[t] and not failed(T[ref][c]) and not failed(T[t][c])
                and T[ref][c].get("sp") is not None and T[t][c].get("sp") is not None]
        if not rows:
            continue
        hi = [(c, p - o, m) for c, p, o, m in rows if p - o > SP_EQ]
        lo = [(c, o - p, m) for c, p, o, m in rows if o - p > SP_EQ]
        res[t] = {"cases": len(rows), "ref_higher": len(hi), "ref_lower": len(lo),
                  "equal": len(rows) - len(hi) - len(lo),
                  "ref_higher_by_mode": dict(collections.Counter(MODE_TEX[m] for _, _, m in hi)),
                  "ref_lower_by_mode": dict(collections.Counter(MODE_TEX[m] for _, _, m in lo)),
                  "max_ref_higher": max(hi, key=lambda x: x[1])[:2] if hi else None,
                  "max_ref_lower": max(lo, key=lambda x: x[1])[:2] if lo else None,
                  "max_ref_higher_R_only": max([x for x in hi if x[2] == "shift"], key=lambda x: x[1])[:2]
                  if any(x[2] == "shift" for x in hi) else None,
                  "ref_lower_cases": sorted((c, d) for c, d, _ in lo),
                  "mean_diff_ref_minus_tool": st.mean(p - o for _, p, o, _ in rows)}
        for t2 in [t]:
            res[t2]["sp_range_by_mode"] = {MODE_TEX[m]: [min(o for _, _, o, mm in rows if mm == m),
                                                        max(o for _, _, o, mm in rows if mm == m)]
                                           for m in MODES if any(mm == m for *_, mm in rows)}
    rows = [T[ref][c] for c in cases if c in T[ref] and not failed(T[ref][c]) and T[ref][c].get("sp") is not None]
    res[ref + "_sp_range_by_mode"] = {MODE_TEX[m]: [min(r["sp"] for r in rows if r["mode"] == m),
                                                    max(r["sp"] for r in rows if r["mode"] == m)]
                                      for m in MODES if any(r["mode"] == m for r in rows)}
    return res


def worse_than_input(T, cases, tools):
    res = {}
    for t in tools:
        strict, beyond = [], []
        for c in cases:
            r, i = T[t].get(c), T["input"].get(c)
            if failed(r) or failed(i):
                continue
            d = r["wentropy"] - i["wentropy"]
            if d > 0:
                item = {"case": c, "group": group_label(r), "went": r["wentropy"], "went_input": i["wentropy"],
                        "orient_acc": r["orient_acc"]}
                strict.append(item)
                if d > TIE:
                    beyond.append(item)
        res[t] = {"cases_higher_than_input": len(strict), "cases_higher_than_input_beyond_tie": len(beyond),
                  "by_kind_mode": dict(collections.Counter(kind_mode(T[t][x["case"]]) for x in strict)),
                  "cases": strict}
    return res


def runtime_block(T, cases, tools, ref="pandia"):
    res = {"note": "Wall times come from separate passes on the same host: MARS in an earlier pass under a "
                   "different concurrent load; circuclust and anvi'o two jobs x four threads each; Pandia ("
                   + PL["tool"] + ") " + PL["timing"] + "; ratios are indicative."}
    if any(failed(T[t][c]) for t in tools for c in cases if c in T[t]):
        res["note_failed"] = ("the totals and ranges include failed runs (an aborted anvi'o run stops after a few "
                              "seconds); 'completed_only' repeats them over the completed runs of that tool.")
    for t in tools:
        rs = [T[t][c] for c in cases if c in T[t]]
        res[t] = {"cases": len(rs), "wall_h_total": sum(r["wall_s"] for r in rs) / 3600,
                  "cpu_h_total": sum((r.get("cpu_s") or 0) for r in rs) / 3600}
        for cls in ("small", "large"):
            sub = [r for r in rs if size_class(r) == cls]
            if not sub:
                continue
            w = [r["wall_s"] for r in sub]
            m = [r["max_rss_kb"] / 1024 for r in sub if r.get("max_rss_kb")]
            res[t][cls] = {"cases": len(sub), "n_range": [min(r["n"] for r in sub), max(r["n"] for r in sub)],
                           "wall_s_min": min(w), "wall_s_max": max(w),
                           "wall_s_max_case": max(sub, key=lambda r: r["wall_s"])["case"],
                           "rss_mb_min": min(m) if m else None, "rss_mb_max": max(m) if m else None,
                           "rss_mb_max_case": max(sub, key=lambda r: r.get("max_rss_kb") or 0)["case"]}
        res[t]["large_sets_wall_s"] = {c: T[t][c]["wall_s"] for c in cases if c in T[t] and size_class(T[t][c]) == "large"}
        res[t]["large_sets_rss_mb"] = {c: (T[t][c].get("max_rss_kb") or 0) / 1024 for c in cases
                                       if c in T[t] and size_class(T[t][c]) == "large"}
        ok = [r for r in rs if not failed(r)]
        if len(ok) < len(rs):
            co = res[t]["completed_only"] = {"cases": len(ok), "failed": len(rs) - len(ok),
                                             "wall_h_total": sum(r["wall_s"] for r in ok) / 3600,
                                             "cpu_h_total": sum((r.get("cpu_s") or 0) for r in ok) / 3600}
            for cls in ("small", "large"):
                sub = [r for r in ok if size_class(r) == cls]
                if sub:
                    m = [r["max_rss_kb"] / 1024 for r in sub if r.get("max_rss_kb")]
                    co[cls] = {"cases": len(sub), "wall_s_min": min(r["wall_s"] for r in sub),
                               "wall_s_max": max(r["wall_s"] for r in sub),
                               "wall_s_max_case": max(sub, key=lambda r: r["wall_s"])["case"],
                               "rss_mb_min": min(m) if m else None, "rss_mb_max": max(m) if m else None}
            if t != ref:
                okc = [r["case"] for r in ok if r["case"] in T[ref] and T[ref][r["case"]]["wall_s"] > 0]
                rat = {c: T[t][c]["wall_s"] / T[ref][c]["wall_s"] for c in okc}
                co["wall_ratio_vs_" + ref] = quantiles(list(rat.values()))
                co["wall_ratio_by_size_class"] = {cls: quantiles([v for c, v in rat.items()
                                                                  if size_class(T[ref][c]) == cls])
                                                  for cls in ("small", "large")}
                co["rss_ratio_vs_" + ref] = quantiles([T[t][c]["max_rss_kb"] / T[ref][c]["max_rss_kb"] for c in okc
                                                       if T[t][c].get("max_rss_kb") and T[ref][c].get("max_rss_kb")])
        if t == ref:
            continue
        both = [c for c in cases if c in T[t] and c in T[ref] and T[ref][c]["wall_s"] > 0]
        ratio = {c: T[t][c]["wall_s"] / T[ref][c]["wall_s"] for c in both}
        mem = {c: T[t][c]["max_rss_kb"] / T[ref][c]["max_rss_kb"] for c in both
               if T[t][c].get("max_rss_kb") and T[ref][c].get("max_rss_kb")}
        q = quantiles(list(ratio.values()))
        if q:
            q["min_case"] = min(ratio, key=ratio.get)
            q["max_case"] = max(ratio, key=ratio.get)
        res[t]["wall_ratio_vs_" + ref] = q
        res[t]["wall_ratio_by_size_class"] = {cls: quantiles([v for c, v in ratio.items() if size_class(T[ref][c]) == cls])
                                              for cls in ("small", "large")}
        res[t]["cases_faster_than_" + ref] = sorted(c for c, v in ratio.items() if v < 1)
        res[t]["cases_less_memory_than_" + ref] = sorted(c for c, v in mem.items() if v < 1)
        res[t]["rss_ratio_vs_" + ref] = quantiles(list(mem.values()))
    return res


def flags_block(T, cases, base):
    P = T["pandia"]
    res = {"start_flags_total": 0, "cases_with_start_flags": [], "partial_alignment_records": 0,
           "cases_with_partial": 0, "partial_max_per_case": 0, "partial_max_cases": [],
           "cases_components_gt1": [], "unplaced_total": 0, "cases_with_unplaced": [],
           "note_counts": collections.Counter(), "inversion_flags_outside_RPI": [],
           "suina_RPI": [], "animals10_NC_040161.1": [], "report_missing": [], "flipped_total": 0,
           "start_snap_bp": {}}
    for c in cases:
        r = P.get(c)
        if r is None:
            continue
        d = os.path.join(r["_dir"], c, r["_sub"])
        rep = read_report(os.path.join(d, "pandia.report.tsv"))
        run = read_json(os.path.join(d, "pandia.run.json")) or {}
        if rep is None:
            res["report_missing"].append(c)
            continue
        notes = {x["name"]: x.get("note") or "" for x in rep}
        sflag = [n for n, v in notes.items() if "start disagrees" in v or "orientation disagrees" in v]
        part = [n for n, v in notes.items() if "partial alignment" in v]
        inv = [n for n, v in notes.items() if "possible partial inversion" in v]
        comps = {x.get("component") for x in rep if x.get("placed") == "True"}
        unpl = [x["name"] for x in rep if x.get("placed") != "True"]
        for v in notes.values():
            for piece in v.split(";"):
                piece = piece.strip()
                if piece:
                    res["note_counts"][re.sub(r"[-+~]?\d[\d.,]*", "#", piece)] += 1
        res["start_flags_total"] += len(sflag)
        if sflag:
            res["cases_with_start_flags"].append({"case": c, "records": sflag})
        res["partial_alignment_records"] += len(part)
        if part:
            res["cases_with_partial"] += 1
            if len(part) > res["partial_max_per_case"]:
                res["partial_max_per_case"], res["partial_max_cases"] = len(part), [c]
            elif len(part) == res["partial_max_per_case"]:
                res["partial_max_cases"].append(c)
        if len(comps) > 1:
            res["cases_components_gt1"].append({"case": c, "components": len(comps)})
        res["unplaced_total"] += len(unpl)
        if unpl:
            res["cases_with_unplaced"].append({"case": c, "records": unpl})
        res["flipped_total"] += run.get("n_flipped") or 0
        if run.get("start_snap_bp"):
            res["start_snap_bp"][c] = run["start_snap_bp"]
        if r["mode"] == "shift_partial":
            truth = read_truth(os.path.join(r["_dir"], c, "man.truth.tsv"))
            true_inv = sorted(n for n, x in truth.items() if x.get("inversions", ".") not in (".", ""))
            res["suina_RPI"].append({"case": c, "flagged": sorted(inv), "truly_inverted": true_inv,
                                     "true_positive": len(set(inv) & set(true_inv)),
                                     "false_positive": sorted(set(inv) - set(true_inv)),
                                     "missed": sorted(set(true_inv) - set(inv))})
        elif inv:
            res["inversion_flags_outside_RPI"].append({"case": c, "records": sorted(inv)})
        if r.get("dataset") == "animals10":
            res["animals10_NC_040161.1"].append({"case": c, "note": notes.get("NC_040161.1", "")})
    res["note_counts"] = dict(res["note_counts"].most_common())
    s = res["suina_RPI"]
    res["suina_RPI_summary"] = {"cases": len(s), "flagged": sum(len(x["flagged"]) for x in s),
                                "truly_inverted": sum(len(x["truly_inverted"]) for x in s),
                                "true_positive": sum(x["true_positive"] for x in s),
                                "false_positive": sum(len(x["false_positive"]) for x in s),
                                "missed": sum(len(x["missed"]) for x in s)}
    a = res["animals10_NC_040161.1"]
    res["animals10_NC_040161.1_flagged_inversion"] = sum("partial inversion" in x["note"] for x in a)
    res["animals10_NC_040161.1_cases"] = len(a)
    res["cases_with_start_snap"] = len(res["start_snap_bp"])
    return res


# -------------------------------------------------------------------------------------- pending blocks

def fit_power(ns, ys):
    pts = [(math.log(n), math.log(y)) for n, y in zip(ns, ys) if n > 0 and y and y > 0]
    if len(pts) < 2:
        return None
    mx, my = st.mean(p[0] for p in pts), st.mean(p[1] for p in pts)
    sxx = sum((x - mx) ** 2 for x, _ in pts)
    b = sum((x - mx) * (y - my) for x, y in pts) / sxx
    return {"exponent": b, "prefactor": math.exp(my - b * mx), "points": len(pts)}


def scaling_block(bench):
    p_cpp = os.path.join(bench, "scaling_cpp", "results.jsonl")          # circuclust, anvi'o
    p_pan = os.path.join(bench, PL["scaling"], "results.jsonl")         # Pandia
    p_mars = os.path.join(bench, "scaling", "results.jsonl")
    if not os.path.exists(p_pan):
        warn(f"scaling: {p_pan} not found; scaling block skipped")
        return None
    S = {**load(p_pan, ["pandia"]), **load(p_cpp, ["circuclust", "circuclust_id03", "anvio"])}
    S["mars"] = load(p_mars, ["mars"])["mars"]
    fill_n(S, ["anvio"], ["pandia"])
    res = {"per_n": {}, "fits": {}, "source": {"pandia": p_pan, "circuclust_anvio": p_cpp, "mars": p_mars}}
    for t, recs in S.items():
        rs = sorted(recs.values(), key=lambda r: r["n"])
        res["per_n"][t] = [{"n": r["n"], "wall_s": r["wall_s"], "cpu_s": r.get("cpu_s"),
                            "rss_mb": (r.get("max_rss_kb") or 0) / 1024, "failed": bool(failed(r)),
                            "orient_acc": r.get("orient_acc"), "sp": r.get("sp"),
                            "start_err_mean": r.get("start_err_mean"), "start_within10": r.get("start_within10"),
                            "unplaced": r.get("unplaced"), "components": r.get("components"),
                            "partial": r.get("partial"), "start_flags": r.get("start_flags")} for r in rs]
        ok = [r for r in rs if r.get("rc") in (0, 2) and r["wall_s"] > 0]
        res["fits"][t] = {"all_n": fit_power([r["n"] for r in ok], [r["wall_s"] for r in ok]),
                          "n_le_160": fit_power([r["n"] for r in ok if r["n"] <= 160],
                                                [r["wall_s"] for r in ok if r["n"] <= 160]),
                          "rss_all_n": fit_power([r["n"] for r in ok], [r.get("max_rss_kb") for r in ok])}
        if ok:
            res["fits"][t]["wall_s_per_genome_range"] = [min(r["wall_s"] / r["n"] for r in ok),
                                                         max(r["wall_s"] / r["n"] for r in ok)]
    if S["pandia"]:
        Pn = {r["n"]: r for r in S["pandia"].values()}
        res["ratios_vs_pandia"] = {t: {n: S[t][c]["wall_s"] / Pn[S[t][c]["n"]]["wall_s"]
                                           for c in S[t] for n in [S[t][c]["n"]] if n in Pn and Pn[n]["wall_s"] > 0
                                           and not failed(S[t][c])}      # an aborted run has no meaningful time
                                       for t in S if t != "pandia"}
    missing_n = sorted({10, 20, 40, 80, 160, 320, 640} - {r["n"] for r in S["pandia"].values()})
    if missing_n:
        warn(f"scaling: pandia has no record yet for n = {missing_n}")
    missing_a = sorted({r["n"] for r in S["pandia"].values()} - {r["n"] for r in S["anvio"].values()})
    if missing_a:
        warn(f"scaling: anvio has no record yet for n = {missing_a}")
    fa = sorted(r["n"] for r in S["anvio"].values() if failed(r))
    if fa:
        res["anvio_failed_n"] = fa
    return res, S


def parse_time_txt(p):
    """'<wall_s> [<maxrss_kb>]' then 'rc=N' -> (wall_s, rss_kb, rc)."""
    try:
        txt = open(p).read().split()
    except OSError:
        return None
    wall = rss = rc = None
    nums = []
    for tok in txt:
        if tok.startswith("rc="):
            rc = tok[3:]
        else:
            try:
                nums.append(float(tok))
            except ValueError:
                pass
    if nums:
        wall = nums[0]
    if len(nums) > 1:
        rss = nums[1]
    return wall, rss, rc


def stress_block(bench):
    dirs = sorted(glob.glob(os.path.join(bench, "stress", "d*_s*")))
    tag_p = PL["tag"]
    have = [d for d in dirs if os.path.exists(os.path.join(d, f"eval_{tag_p}.json"))]
    if not have:
        warn(f"deep divergence: no {bench}/stress/d*_s*/eval_{tag_p}.json yet; block skipped")
        return None
    res = {"cases": [], "dirs_total": len(dirs), "dirs_with_pandia": len(have)}
    for d in dirs:
        m = re.match(r"d([\d.]+)_s(\d+)$", os.path.basename(d))
        row = {"case": os.path.basename(d), "depth": float(m.group(1)), "seed": int(m.group(2))}
        for tag, ev, tm in (("pandia", f"eval_{tag_p}.json", f"time_{tag_p}.txt"),
                            ("circuclust", "eval_cc0.5.json", "time_cc0.5.txt"),
                            ("circuclust_id03", "eval_cc0.3.json", "time_cc0.3.txt"),
                            ("anvio", "eval_anvio.json", "time_anvio.txt")):
            e = read_json(os.path.join(d, ev))
            t = parse_time_txt(os.path.join(d, tm))
            if tag == "anvio" and t and (t[2] not in (None, "0") or e is None or not e.get("n")):
                # anvi'o ran but aborted (rc != 0, no output to evaluate): a failed run, not a pending one
                row[tag] = {"failed": True, "n": None, "valid": None, "orient_acc": None, "start_err_mean": None,
                            "start_err_median": None, "start_err_max": None, "start_within10": None,
                            "start_within100": None, "wall_s": t[0], "rss_kb": t[1], "rc": t[2]}
                continue
            if e is None:
                row[tag] = None
                continue
            ps = e.get("per_seq", {})
            errs = [p["start_err"] for p in ps.values() if "start_err" in p]
            row[tag] = {"n": e.get("n"), "valid": e.get("valid"), "orient_acc": e.get("orient_acc"),
                        "start_err_mean": e.get("start_err_mean"), "start_err_median": e.get("start_err_median"),
                        "start_err_max": max(errs) if errs else None,
                        "start_within10": e.get("start_within10"), "start_within100": e.get("start_within100"),
                        "wall_s": t[0] if t else None, "rss_kb": t[1] if t else None, "rc": t[2] if t else None}
            if tag == "anvio":
                row[tag]["failed"] = False
        rep = read_report(os.path.join(d, f"out_{tag_p}", "pandia.report.tsv"))
        if rep is not None and row.get("pandia"):
            row["pandia"]["components"] = len({x.get("component") for x in rep if x.get("placed") == "True"})
            row["pandia"]["unplaced"] = sum(x.get("placed") != "True" for x in rep)
            row["pandia"]["start_flags"] = sum("disagrees" in (x.get("note") or "") for x in rep)
            row["pandia"]["partial"] = sum("partial alignment" in (x.get("note") or "") for x in rep)
        res["cases"].append(row)
    for tag in ("pandia", "circuclust", "circuclust_id03", "anvio"):
        rows = [r[tag] for r in res["cases"] if r.get(tag)]
        if not rows:
            if tag == "anvio":
                warn("deep divergence: no anvio results yet (time_anvio.txt / eval_anvio.json)")
            continue
        res[tag + "_summary"] = {
            "cases": len(rows), "orient_acc_lt1": sum((x["orient_acc"] or 0) < 1 - 1e-12 for x in rows),
            "start_err_mean_range": [min(x["start_err_mean"] for x in rows if x["start_err_mean"] is not None),
                                     max(x["start_err_mean"] for x in rows if x["start_err_mean"] is not None)]
            if any(x["start_err_mean"] is not None for x in rows) else None,
            "cases_start_err_mean_le5": sum((x["start_err_mean"] or 0) <= 5 for x in rows if x["start_err_mean"] is not None),
            "start_err_max_overall": max((x["start_err_max"] or 0) for x in rows),
            "wall_s_range": [min(x["wall_s"] for x in rows if x["wall_s"] and not x.get("failed")),
                             max(x["wall_s"] for x in rows if x["wall_s"] and not x.get("failed"))]
            if any(x["wall_s"] and not x.get("failed") for x in rows) else None,
            "components_gt1": sum((x.get("components") or 1) > 1 for x in rows),
            "per_depth": {str(dp): {"cases": len(v), "orient_acc_mean": mean([x["orient_acc"] for x in v]),
                                    "start_err_mean_mean": mean([x["start_err_mean"] for x in v]),
                                    "start_err_mean_max": max((x["start_err_mean"] or 0) for x in v)}
                          for dp in sorted({r["depth"] for r in res["cases"]})
                          for v in [[r[tag] for r in res["cases"] if r["depth"] == dp and r.get(tag)]] if v}}
        if tag == "anvio":
            # failed runs count as not correctly oriented (orient_acc_lt1 above) and are left out of the means
            res[tag + "_summary"]["failed"] = sum(bool(x.get("failed")) for x in rows)
            res[tag + "_summary"]["failed_by_depth"] = dict(collections.Counter(
                str(r["depth"]) for r in res["cases"] if (r.get(tag) or {}).get("failed")))
            if len(rows) < len(res["cases"]):
                warn(f"deep divergence: {len(res['cases']) - len(rows)} of {len(res['cases'])} cases have no anvio "
                     "result yet")
    if len(have) < len(dirs):
        warn(f"deep divergence: {len(dirs) - len(have)} of {len(dirs)} cases have no pandia evaluation yet")
    return res


def time_v_log(p):
    out = {}
    try:
        for line in open(p):
            line = line.strip()
            if line.startswith("Elapsed (wall clock) time"):
                v = line.split("):", 1)[1].strip() if "):" in line else line.rsplit(" ", 1)[1]
                parts = [float(x) for x in v.split(":")]
                s = 0.0
                for x in parts:
                    s = s * 60 + x
                out["wall_s"] = s
            elif line.startswith("Maximum resident set size"):
                out["max_rss_kb"] = int(line.rsplit(":", 1)[1])
            elif line.startswith("User time"):
                out["user_s"] = float(line.rsplit(":", 1)[1])
            elif line.startswith("System time"):
                out["sys_s"] = float(line.rsplit(":", 1)[1])
            elif line.startswith("Exit status"):
                out["exit_status"] = int(line.rsplit(":", 1)[1])
    except OSError:
        return None
    return out


def sarco_block(bench):
    d = os.path.join(bench, PL["sarco"])
    if not os.path.isdir(d):
        warn(f"Sarcopterygii as deposited: {d} not found; block skipped")
        return None
    res = {"dir": d}
    res["time"] = time_v_log(os.path.join(d, "run.log"))
    run = read_json(os.path.join(d, "pandia.run.json")) or {}
    res["run_json"] = {k: run.get(k) for k in ("n_sequences", "n_placed", "n_flipped", "n_components",
                                               "n_start_flags", "start_snap_bp", "elapsed_s")}
    rep = read_report(os.path.join(d, "pandia.report.tsv"))
    if rep:
        notes = {x["name"]: x.get("note") or "" for x in rep}
        res["report"] = {"records": len(rep), "placed": sum(x.get("placed") == "True" for x in rep),
                         "components": len({x.get("component") for x in rep if x.get("placed") == "True"}),
                         "flipped": sorted(x["name"] for x in rep if x.get("strand") == "-"),
                         "start_flagged": sorted(n for n, v in notes.items() if "disagrees" in v),
                         "partial_alignment": sum("partial alignment" in v for v in notes.values()),
                         "inversion_flagged": sorted(n for n, v in notes.items() if "partial inversion" in v)}
    ev, dep = read_json(os.path.join(d, "eval.json")), read_json(os.path.join(d, "eval_deposited.json"))
    if ev:
        minority = sorted(n for n, p in ev.get("per_seq", {}).items() if p.get("db_orient") == -1)
        res["output"] = {k: ev.get(k) for k in ("n", "valid", "orient_acc", "wentropy", "msa_len", "msa_len_ratio")}
        res["minority_strand_records"] = minority
        res["minority_strand_records_reverse_complemented"] = sorted(
            n for n in minority if ev["per_seq"][n].get("strand") == "-")
    if dep:
        res["deposited"] = {k: dep.get(k) for k in ("n", "orient_acc", "wentropy", "msa_len", "msa_len_ratio")}
    if not ev or not dep:
        warn("Sarcopterygii as deposited: eval.json or eval_deposited.json missing")
    return res


# -------------------------------------------------------------------------------------- formatting

def ff(x, nd=3, dash="--"):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return dash
    return f"{x:.{nd}f}"


def fwall(x):
    if x is None:
        return "--"
    if x < 10:
        return f"{x:.1f}"
    return f"{x:,.0f}".replace(",", "{,}")


def tex_group(row):
    if row["kind"] == "sim":
        return f"sim $n{{=}}{row['n']}$, $d{{=}}{row['depth']}$"
    return EMP_TEX.get(row["dataset"], row["dataset"])


def write_table(path, caption, label, colspec, head, rows, size="\\small", sep="4pt", float_spec="tbp"):
    body = [head, "\\midrule"]
    prev_kind = None
    for kind, cells in rows:
        if prev_kind is not None and kind != prev_kind:
            body.append("\\midrule")
        prev_kind = kind
        body.append("    " + " & ".join(cells) + " \\\\")
    tab = ["\\begin{tabular}{" + colspec + "}", "\\toprule"] + body + ["\\bottomrule", "\\end{tabular}"]
    with open(path.replace(".tex", "_tabular.tex"), "w") as fh:
        fh.write("\n".join(tab) + "\n")
    full = [f"\\begin{{table}}[{float_spec}]", "\\centering", f"\\caption{{{caption}}}", f"\\label{{{label}}}",
            size, f"\\setlength{{\\tabcolsep}}{{{sep}}}"] + tab + ["\\end{table}"]
    with open(path, "w") as fh:
        fh.write("\n".join(full) + "\n")


def fail_mark(r, t, txt):
    """Table cell for tool t in group row r: a cross if every run of the group failed, a dagger if some did."""
    d = r[t]
    if t == "input" or not d["n_records"]:
        return txt
    if d["n_ok"] == 0:
        return "$\\times$"
    if d["n_ok"] < d["n_records"]:
        return txt + "$^{\\dagger}$"
    return txt


FAIL_NOTE = ("For anvi'o, means are over the completed runs; $^{\\dagger}$, some runs of the group aborted; "
             "$\\times$, all runs aborted.")


def tables(G, outdir):
    os.makedirs(outdir, exist_ok=True)
    T4 = ["pandia", "circuclust", "circuclust_id03", "mars", "anvio"]
    ab = " & ".join(SHORT[t] for t in T4)
    k = len(T4)
    # (a) orientation and entropy
    rows = []
    for g, r in G.items():
        cells = [tex_group(r), MODE_TEX[r["mode"]], str(r["reps"])]
        cells += [fail_mark(r, t, ff(r[t]["orient_acc"])) for t in T4]
        cells += [fail_mark(r, t, ff(r[t]["wentropy"])) for t in T4 + ["input"]]
        rows.append((r["kind"], cells))
    head = (f" & & & \\multicolumn{{{k}}}{{c}}{{orientation accuracy}} & "
            f"\\multicolumn{{{k + 1}}}{{c}}{{weighted column entropy}} \\\\\n"
            f"\\cmidrule(lr){{4-{3 + k}}}\\cmidrule(lr){{{4 + k}-{4 + 2 * k}}}\n"
            f"group & mode & reps & {ab} & {ab} & in \\\\")
    write_table(os.path.join(outdir, "tab_summary.tex"),
                "Results per group of replicates (means over replicates). Mode: R, rotation; R+RC, rotation and "
                "reverse complement with probability 0.5; R+PI, partial inversions followed by rotation and reverse "
                "complement. sim: simulated; $n$: number of genomes; $d$: tree depth; reps: replicates. Orientation "
                "accuracy: fraction of sequences in the modal orientation. Entropy: weighted column entropy of the "
                "MAFFT alignment (lower is better). P, \\pandia{}; C, circuclust with a minimum identity of 0.5; "
                "C3, circuclust with a minimum identity of 0.3; M, MARS; A, anvi'o (anvi-reorient-genomes, default "
                "settings, reference chosen automatically); in, unprocessed input. " + FAIL_NOTE,
                "tab:summary", "llr" + "r" * (2 * k + 1), head, rows, size="\\footnotesize", sep="3pt",
                float_spec="p")
    # (b) SP and start error (simulations)
    rows = []
    for g, r in G.items():
        if r["kind"] != "sim":
            continue
        cells = [tex_group(r), MODE_TEX[r["mode"]], str(r["reps"])]
        cells += [fail_mark(r, t, ff(r[t]["sp"], 4)) for t in T4 + ["input"]]
        cells += [fail_mark(r, t, ff(r[t]["start_err_mean"], 1) if (r[t]["start_err_mean"] or 0) < 100
                            else fwall(r[t]["start_err_mean"])) for t in T4]
        rows.append((r["kind"], cells))
    head = (f" & & & \\multicolumn{{{k + 1}}}{{c}}{{SP score}} & \\multicolumn{{{k}}}{{c}}{{start error}} \\\\\n"
            f"\\cmidrule(lr){{4-{4 + k}}}\\cmidrule(lr){{{5 + k}-{4 + 2 * k}}}\n"
            f"group & mode & reps & {ab} & in & {ab} \\\\")
    write_table(os.path.join(outdir, "tab_sim_sp_start.tex"),
                "Simulated data per group of replicates (means over replicates). SP: sum-of-pairs score of the MAFFT "
                "alignment against the true alignment. Start error: circular distance, in columns of the true "
                "alignment, between the start of each correctly oriented sequence and the consensus start column, "
                "averaged over sequences. Tool abbreviations and marks as in Table~\\ref{tab:summary}.",
                "tab:sim-sp-start", "llr" + "r" * (2 * k + 1), head, rows, size="\\footnotesize", sep="3pt")
    # (c) wall time and memory (completed runs; identical to all runs for a tool without failures)
    rows = []
    for g, r in G.items():
        cells = [tex_group(r), MODE_TEX[r["mode"]], str(r["reps"])]
        cells += [fail_mark(r, t, fwall(r[t]["wall_s_ok"])) for t in T4]
        cells += [fail_mark(r, t, fwall(r[t]["max_rss_mb_ok"])) for t in T4]
        rows.append((r["kind"], cells))
    head = (f" & & & \\multicolumn{{{k}}}{{c}}{{wall time (s)}} & \\multicolumn{{{k}}}{{c}}{{peak memory (MB)}} \\\\\n"
            f"\\cmidrule(lr){{4-{3 + k}}}\\cmidrule(lr){{{4 + k}-{3 + 2 * k}}}\n"
            f"group & mode & reps & {ab} & {ab} \\\\")
    write_table(os.path.join(outdir, "tab_runtime.tex"),
                "Wall time and peak resident memory per group of replicates (means over the completed runs; four "
                "threads). \\pandia{} ran one job at a time, circuclust and anvi'o two; MARS ran in an earlier pass "
                "under a different load, so the comparison is indicative. An aborted anvi'o run stopped after a few "
                "seconds and is not included. Tool abbreviations and marks as in Table~\\ref{tab:summary}.",
                "tab:runtime", "llr" + "r" * (2 * k), head, rows, size="\\footnotesize", sep="3pt")


def table_heldout(G, outdir):
    """Held-out simulations per group of replicates (Supplementary Table S5): orientation accuracy, weighted
    column entropy, SP score and mean start error for P, C, C3 and A. The raw input was not evaluated on the
    held-out cases (heldout/results.jsonl has no 'input' records), so it has no column."""
    os.makedirs(outdir, exist_ok=True)
    T4 = ["pandia", "circuclust", "circuclust_id03", "anvio"]
    ab = " & ".join(SHORT[t] for t in T4)
    k = len(T4)
    rows = []
    for g, r in G.items():
        # all held-out groups are simulated: n and d get columns of their own to keep the table narrow
        cells = [str(r["n"]), str(r["depth"]), MODE_TEX[r["mode"]], str(r["reps"])]
        cells += [fail_mark(r, t, ff(r[t]["orient_acc"])) for t in T4]
        cells += [fail_mark(r, t, ff(r[t]["wentropy"])) for t in T4]
        cells += [fail_mark(r, t, ff(r[t]["sp"], 4)) for t in T4]
        cells += [fail_mark(r, t, ff(r[t]["start_err_mean"], 1) if (r[t]["start_err_mean"] or 0) < 100
                            else fwall(r[t]["start_err_mean"])) for t in T4]
        rows.append((r["kind"], cells))
    head = (f" & & & & \\multicolumn{{{k}}}{{c}}{{orientation accuracy}} & \\multicolumn{{{k}}}{{c}}{{entropy}} & "
            f"\\multicolumn{{{k}}}{{c}}{{SP score}} & \\multicolumn{{{k}}}{{c}}{{start error}} \\\\\n"
            + "".join(f"\\cmidrule(lr){{{5 + i * k}-{4 + (i + 1) * k}}}" for i in range(4)) + "\n"
            f"$n$ & $d$ & mode & reps & {ab} & {ab} & {ab} & {ab} \\\\")
    write_table(os.path.join(outdir, "tab_heldout.tex"),
                "Held-out simulations per group of replicates (means over replicates). $n$: number of genomes; "
                "$d$: tree depth. Orientation accuracy, "
                "weighted column entropy, SP score and start error as in Tables~\\ref{tab:summary} "
                "and~\\ref{tab:sim-sp-start}. Genomes that anvi'o did not write count as not correctly oriented. "
                "The raw input was not evaluated on these cases. Tool abbreviations and marks as in "
                "Table~\\ref{tab:summary}.",
                "tab:heldout", "rllr" + "r" * (4 * k), head, rows, size="\\scriptsize", sep="2.5pt")


# ------------------------------------------------------------------------------------------- figures

# anvi'o purple #75399a: with the other four colors, worst all-pairs deutan dE stays at the pre-existing
# gray/green pair (11.6) in dataviz validate_palette.js --pairs all (purple #8e5cc4 fell to 5.1 against Pandia blue)
COL = {"pandia": "#257de0", "mars": "#f47230", "circuclust": "#00b894", "circuclust_id03": "#00b894",
       "anvio": "#75399a", "input": "#7a7a7a"}
MARK = {"pandia": "o", "mars": "s", "circuclust": "D", "circuclust_id03": "D", "anvio": "v", "input": "^"}
LS = {"pandia": "-", "mars": "-", "circuclust": "-", "circuclust_id03": (0, (3, 1.5)),
      "anvio": (0, (5, 1.5, 1.2, 1.5)), "input": "-"}
FAIL_MARK = "x"      # failed (aborted) runs are drawn as crosses in the tool's color
HOLLOW = {"mars", "circuclust_id03"}
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": 8, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
        "ytick.color": TEXT2, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "legend.frameon": False, "lines.linewidth": 2, "lines.markersize": 5, "pdf.fonttype": 42,
    })
    return plt


def _save(plt, fig, outdir, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def _line(ax, tool, xs, ys, z=2, label=True):
    hollow = tool in HOLLOW
    ax.plot(xs, ys, color=COL[tool], marker=MARK[tool], linestyle=LS[tool], label=NAME[tool] if label else None,
            zorder=z, linewidth=1.6 if tool in ("circuclust_id03", "anvio") else 2,
            markersize=7 if hollow else 5, markerfacecolor="white" if hollow else COL[tool],
            markeredgecolor=COL[tool] if hollow else "white", markeredgewidth=1.4 if hollow else 0.8)
    if tool == "anvio":
        # anvi'o mostly coincides with Pandia: its line stays below Pandia's, its markers are drawn on top
        ax.plot(xs, ys, color=COL[tool], marker=MARK[tool], linestyle="none", zorder=20, markersize=5.5,
                markerfacecolor=COL[tool], markeredgecolor="white", markeredgewidth=0.6)


FIG_TOOLS = ["mars", "anvio", "circuclust_id03", "circuclust", "pandia"]       # drawing order: Pandia on top
LEG_ORDER = ["Pandia", "circuclust (id 0.5)", "circuclust (id 0.3)", "MARS", "anvi'o", "raw input",
             "anvi'o aborted (failed/total runs)"]


def _fail_handle(tool="anvio"):
    from matplotlib.lines import Line2D
    return Line2D([], [], linestyle="none", marker=FAIL_MARK, color=COL[tool], markersize=5.5, markeredgewidth=1.4,
                  label=f"{NAME[tool]} aborted (failed/total runs)")


def _fail_marks(ax, tool, pts, y=0.045, counts=True):
    """Failed runs of `tool`: a cross at the bottom of the axes (x in data units, y in axes units) for each x in
    pts = [(x, failed, total)], with 'failed/total' above it when counts is set."""
    import matplotlib.transforms as mtrans
    tr = mtrans.blended_transform_factory(ax.transData, ax.transAxes)
    for x, k, tot in pts:
        ax.plot([x], [y], linestyle="none", marker=FAIL_MARK, color=COL[tool], markersize=5.5, markeredgewidth=1.4,
                transform=tr, zorder=9, clip_on=False)
        if counts:
            ax.text(x, y + 0.035, f"{k}/{tot}", transform=tr, ha="center", va="bottom", fontsize=5.5,
                    color=COL[tool], zorder=9)


def fig_sim(T, outdir, n=10):
    plt = _plt()
    modes = [("shift", "rotated (R)"), ("shift_rc", "rotated + reverse-complemented (R+RC)")]
    metrics = [("orient_acc", "orientation accuracy"), ("sp", "SP score vs true alignment")]
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 4.8), sharex=True, sharey="row")
    # identical values are offset horizontally (in depth units) so that coinciding series stay visible
    nudge = {"pandia": -0.007, "circuclust": 0.0, "circuclust_id03": 0.007, "mars": 0.0, "anvio": 0.02,
             "input": 0.0}
    any_fail = False
    for ci, (mode, mtitle) in enumerate(modes):
        for ri, (key, ylab) in enumerate(metrics):
            ax = axes[ri][ci]
            for z, tool in enumerate(["input"] + FIG_TOOLS):
                if key == "orient_acc" and tool == "input":
                    continue
                by = collections.defaultdict(list)
                recs = [r for r in T[tool].values() if r["kind"] == "sim" and r["n"] == n and r["mode"] == mode]
                for r in recs:
                    if not failed(r) and r.get(key) is not None:
                        by[r["depth"]].append(r[key])
                # failed runs: a gap in the line where every run of a depth failed, crosses in the top row
                fails = collections.Counter(r["depth"] for r in recs if tool != "input" and failed(r))
                tot = collections.Counter(r["depth"] for r in recs)
                if fails and ri == 0:
                    _fail_marks(ax, tool, [(x + nudge[tool], fails[x], tot[x]) for x in sorted(fails)])
                    any_fail = True
                xs = sorted(by)
                if not xs:
                    continue
                xl = sorted(set(xs) | set(x for x in fails if x not in by))
                _line(ax, tool, [x + nudge[tool] for x in xl], [st.mean(by[x]) if x in by else math.nan for x in xl],
                      z=2 + z)
                for x in xs:
                    ax.scatter([x + nudge[tool]] * len(by[x]), by[x], s=5, color=COL[tool], alpha=0.35, linewidths=0, zorder=1)
            if ri == 0:
                ax.set_title(mtitle, color=TEXT, fontsize=8.5)
                ax.set_ylim(0, 1.05)
            else:
                ax.set_xlabel("tree depth (substitutions / site, root to tip)")
            if ci == 0:
                ax.set_ylabel(ylab)
    h, lab = [], []
    for ax in axes.flat:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in lab:
                h.append(hh)
                lab.append(ll)
    if any_fail:
        fh = _fail_handle()
        h.append(fh)
        lab.append(fh.get_label())
    order = [lab.index(x) for x in LEG_ORDER if x in lab]
    ncol = len(order) if len(order) <= 5 else (len(order) + 1) // 2
    fig.legend([h[i] for i in order], [lab[i] for i in order], loc="upper center", ncol=ncol,
               bbox_to_anchor=(0.5, 1.0), handlelength=3.4, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0, 1, 0.95 if ncol == len(order) else 0.91))
    _save(plt, fig, outdir, "fig_sim")


def fig_emp(T, outdir, cases):
    plt = _plt()
    from matplotlib.lines import Line2D
    rows = []
    for ds in EMP_ORDER:
        for mode in MODES:
            cs = [c for c in cases if c in T["input"] and T["input"][c]["kind"] == "emp"
                  and T["input"][c]["dataset"] == ds and T["input"][c]["mode"] == mode]
            if not cs:
                continue
            vals, ties, fails = {}, {}, {}
            for tool in ["input"] + TOOLS:
                v = [T[tool][c]["wentropy"] for c in cs if c in T[tool] and not failed(T[tool][c])]
                if v:
                    vals[tool] = st.mean(v)
                k = sum(1 for c in cs if c in T[tool] and failed(T[tool][c])) if tool != "input" else 0
                if k:
                    fails[tool] = (k, sum(c in T[tool] for c in cs))
            for tool in TOOLS[1:]:
                res = [compare(T["pandia"].get(c), T[tool].get(c))[0] for c in cs
                       if c in T["pandia"] and c in T[tool]]
                ties[tool] = bool(res) and all(x == "tie" for x in res)
            if "pandia" in vals:
                rows.append((f"{EMP_TEX[ds]}  {MODE_TEX[mode]}", vals, ties, fails))
    off = {"pandia": 0.0, "circuclust": 0.22, "circuclust_id03": -0.22, "mars": 0.0, "anvio": 0.44, "input": 0.0}
    fig, ax = plt.subplots(figsize=(6.0, 0.36 * len(rows) + 1.2))
    for yi, (lab, vals, ties, fails) in enumerate(rows):
        y = len(rows) - 1 - yi
        lo, hi = min(vals.values()), max(vals.values())
        ax.plot([lo, hi], [y, y], color=GRID, linewidth=1.2, zorder=1)
        for tool in ["input", "mars", "anvio", "circuclust_id03", "circuclust", "pandia"]:
            if tool in fails:
                # failed runs: a cross in the tool's slot at the left end of the row, with the count
                k, tot = fails[tool]
                ax.plot([lo], [y + off[tool]], linestyle="none", marker=FAIL_MARK, color=COL[tool], markersize=5,
                        markeredgewidth=1.3, zorder=7)
                ax.annotate(f"{NAME[tool]} aborted" + (f" ({k}/{tot})" if tot > 1 else ""), (lo, y + off[tool]),
                            xytext=(5, 0), textcoords="offset points", va="center", fontsize=6, color=COL[tool])
            if tool not in vals:
                continue
            hollow = tool in HOLLOW
            size = {"mars": 62, "circuclust_id03": 30, "circuclust": 26, "pandia": 30, "anvio": 36, "input": 30}[tool]
            ax.scatter(vals[tool], y + off[tool], marker=MARK[tool], s=size,
                       zorder={"pandia": 6, "circuclust": 5, "circuclust_id03": 5, "mars": 3, "anvio": 5,
                               "input": 4}[tool],
                       facecolors="white" if hollow else COL[tool], edgecolors=COL[tool] if hollow else "white",
                       linewidths=1.3 if hollow else 0.8)
        tied = [SHORT[t] for t in ("circuclust", "circuclust_id03", "mars", "anvio") if ties.get(t)]
        if tied:
            ax.text(1.01, y, "= " + ", ".join(tied), transform=ax.get_yaxis_transform(), va="center",
                    fontsize=6.5, color=TEXT2)
    ax.text(1.01, len(rows) - 0.45, "ties with Pandia", transform=ax.get_yaxis_transform(), va="bottom",
            fontsize=6.5, color=TEXT2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in reversed(rows)])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("weighted column entropy of the MAFFT alignment (lower is better)")
    handles = []
    for tool in ["pandia", "circuclust", "circuclust_id03", "mars", "anvio", "input"]:
        hollow = tool in HOLLOW
        handles.append(Line2D([], [], linestyle="none", marker=MARK[tool], color=COL[tool],
                              markersize=7 if tool == "mars" else 5.5,
                              markerfacecolor="white" if hollow else COL[tool],
                              markeredgecolor=COL[tool] if hollow else "white", markeredgewidth=1.3 if hollow else 0.8,
                              label=NAME[tool]))
    if any(r[3] for r in rows):
        handles.append(_fail_handle())
    ax.legend(handles=handles, loc="lower center", ncol=(len(handles) + 1) // 2, bbox_to_anchor=(0.5, 1.03),
              handletextpad=0.3, columnspacing=1.1)
    fig.tight_layout()
    _save(plt, fig, outdir, "fig_emp")
    return True


def fig_scaling(S, outdir):
    plt = _plt()
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.7))
    ns_all = set()
    any_fail = False
    for z, tool in enumerate(FIG_TOOLS):
        # an anvi'o run that aborted is drawn as a cross at the time and memory it used before stopping
        fl = sorted((r for r in S.get(tool, {}).values() if tool == "anvio" and failed(r) and r.get("wall_s")),
                    key=lambda r: r["n"])
        for ax, yv in ((axes[0], lambda r: r["wall_s"]), (axes[1], lambda r: (r.get("max_rss_kb") or 0) / 1024)):
            if fl:
                ax.plot([r["n"] for r in fl], [yv(r) for r in fl], linestyle="none", marker=FAIL_MARK,
                        color=COL[tool], markersize=5.5, markeredgewidth=1.4, zorder=9)
        if fl:
            ns_all |= {r["n"] for r in fl}
            any_fail = True
        rs = sorted((r for r in S.get(tool, {}).values() if r.get("rc") in (0, 2) and not (tool == "anvio" and failed(r))),
                    key=lambda r: r["n"])
        if not rs:
            continue
        ns = [r["n"] for r in rs]
        ns_all |= set(ns)
        _line(axes[0], tool, ns, [r["wall_s"] for r in rs], z=2 + z)
        _line(axes[1], tool, ns, [(r.get("max_rss_kb") or 0) / 1024 for r in rs], z=2 + z, label=False)
    for ax in axes:
        ax.set_xscale("log", base=2)
        ax.xaxis.set_major_locator(FixedLocator(sorted(ns_all)))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_xlabel("number of genomes")
    axes[0].set_yscale("log")
    axes[0].yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axes[1].set_ylim(bottom=0)
    axes[0].set_ylabel("wall time (s, 4 threads)")
    axes[1].set_ylabel("peak memory (MB)")
    h, lab = axes[0].get_legend_handles_labels()
    if any_fail:
        fh = _fail_handle()
        h.append(fh)
        lab.append(fh.get_label())
    order = [lab.index(x) for x in LEG_ORDER if x in lab]
    ncol = len(order) if len(order) <= 5 else (len(order) + 1) // 2
    fig.legend([h[i] for i in order], [lab[i] for i in order], loc="upper center", ncol=ncol,
               bbox_to_anchor=(0.5, 1.06 if ncol == len(order) else 1.13), handlelength=2.6)
    fig.tight_layout()
    _save(plt, fig, outdir, "fig_scaling")


def fig_deep(D, outdir):
    plt = _plt()
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.6))
    tools = [("anvio", 0.03), ("circuclust_id03", 0.012), ("circuclust", -0.012), ("pandia", 0.0)]
    any_fail = False
    for tool, dx in tools:
        fl = collections.Counter(r["depth"] for r in D["cases"] if (r.get(tool) or {}).get("failed"))
        if fl:
            tot = collections.Counter(r["depth"] for r in D["cases"] if r.get(tool))
            _fail_marks(axes[1], tool, [(d + dx, fl[d], tot[d]) for d in sorted(fl)])
            any_fail = True
        pts = [(r["depth"], r[tool]) for r in D["cases"] if r.get(tool) and not r[tool].get("failed")]
        if not pts:
            continue
        hollow = tool in HOLLOW
        kw = dict(marker=MARK[tool], color=COL[tool], linestyle="none",
                  markerfacecolor="white" if hollow else COL[tool], markeredgecolor=COL[tool] if hollow else "white",
                  markeredgewidth=1.2 if hollow else 0.6, markersize=6 if hollow else 5, label=NAME[tool],
                  zorder={"pandia": 5, "anvio": 6}.get(tool, 3))
        if tool == "anvio":
            kw["markersize"] = 5.5
        axes[0].plot([d + dx for d, _ in pts], [x["start_err_mean"] if x["start_err_mean"] is not None else math.nan
                                                for _, x in pts], **kw)
        kw["label"] = None
        axes[1].plot([d + dx for d, _ in pts], [x["orient_acc"] for _, x in pts], **kw)
    from matplotlib.ticker import FuncFormatter
    axes[0].set_yscale("symlog", linthresh=1)
    axes[0].set_ylim(bottom=-0.1)
    axes[0].yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axes[0].set_ylabel("mean start error (columns)")
    axes[1].set_ylabel("orientation accuracy")
    axes[1].set_ylim(0, 1.05)
    for ax in axes:
        ax.set_xlabel("tree depth (substitutions / site, root to tip)")
    h, lab = axes[0].get_legend_handles_labels()
    if any_fail:
        fh = _fail_handle()
        h.append(fh)
        lab.append(fh.get_label())
    order = [lab.index(x) for x in LEG_ORDER if x in lab]
    ncol = len(order) if len(order) <= 5 else (len(order) + 1) // 2
    fig.legend([h[i] for i in order], [lab[i] for i in order], loc="upper center", ncol=ncol,
               bbox_to_anchor=(0.5, 1.06 if ncol == len(order) else 1.13))
    fig.tight_layout()
    _save(plt, fig, outdir, "fig_deep")


# ------------------------------------------------------------------------------------------ numbers.md

def md(N):
    L = [f"# Numbers for the Results (Pandia [{N['pandia_version']['tool']}] vs circuclust vs MARS vs anvi'o)", ""]
    if WARN:
        L += ["## Notes on missing inputs", ""] + [f"- {w}" for w in WARN] + [""]
    m = N["main"]
    L += [f"Main benchmark: {m['cases_total']} cases; records: " +
          ", ".join(f"{t} {v}" for t, v in m["records"].items()), ""]
    L += ["## 1. Per-case ranking (orientation, then entropy; |diff| <= 5e-4 tie; failure loses)", ""]
    for key, r in m["ranking"].items():
        a, b = SHORT[r["tool_a"]], SHORT[r["tool_b"]]
        L.append(f"- **{NAME[r['tool_a']]} vs {NAME[r['tool_b']]}**: {a} wins {r['a_wins']} "
                 f"({r['a_wins_by']}), {b} wins {r['b_wins']} ({r['b_wins_by']}), ties {r['ties']} "
                 f"(by kind/mode {r['tie_cases']}); max |entropy diff| among ties "
                 f"{ff(r['max_abs_entropy_diff_among_ties'], 5)}; missing {len(r['missing'])}")
        L.append(f"  - by kind/mode: {r['by_kind_mode']}")
        if r["b_won"]:
            L.append(f"  - cases won by {b}: " + "; ".join(
                f"{x['case']} [{x['criterion']}: " + ", ".join(f"{k}={ff(v, 4)}" for k, v in x.items()
                                                                if k not in ("case", "criterion")) + "]"
                for x in r["b_won"]))
        nf = sum(x["criterion"] == "failure" for x in r["a_won"])
        if nf:
            L.append(f"  - cases won by {a} because {NAME[r['tool_b']]} failed: {nf}")
        ent = [x for x in r["a_won"] if x["criterion"] not in ("orientation", "failure")]
        if ent:
            L.append(f"  - cases won by {a} on entropy: " + "; ".join(
                f"{x['case']} [" + ", ".join(f"{k}={ff(v, 4)}" for k, v in x.items()
                                             if k not in ("case", "criterion")) + "]" for x in ent))
        if r["missing"]:
            L.append(f"  - missing records: {r['missing']}")
    L += ["", "## 2. Per-group means (see tables/tab_summary.tex etc.)", ""]
    ab = "/".join(SHORT[t] for t in TOOLS)
    hdr = (f"| group | reps | orient {ab} | went {ab}/in | SP {ab}/in | serr {ab} | wall {ab} | RSS MB {ab} | "
           f"failed {ab} |")
    L += [hdr, "|" + "---|" * 9]
    L.append("(means over completed runs; wall and RSS include failed runs, as in numbers.json 'wall_s'/'max_rss_mb')")
    for g, r in m["groups"].items():
        T4 = TOOLS
        L.append(f"| {g} | {r['reps']} | " + "/".join(ff(r[t]["orient_acc"]) for t in T4) + " | " +
                 "/".join(ff(r[t]["wentropy"]) for t in T4 + ["input"]) + " | " +
                 "/".join(ff(r[t]["sp"], 4) for t in T4 + ["input"]) + " | " +
                 "/".join(ff(r[t]["start_err_mean"], 1) for t in T4) + " | " +
                 "/".join(ff(r[t]["wall_s"], 1) for t in T4) + " | " +
                 "/".join(ff(r[t]["max_rss_mb"], 0) for t in T4) + " | " +
                 "/".join(str(r[t]["n_records"] - r[t]["n_ok"]) for t in T4) + " |")
    L += ["", "## 3. Orientation", ""]
    for t, o in m["orientation"].items():
        L.append(f"- **{NAME[t]}**: cases with orient_acc < 1: {o['cases_orient_lt1']} of {o['cases_evaluated']} "
                 f"{o['cases_orient_lt1_by_kind_mode']}; misoriented sequences {o['misoriented_sequences']} of "
                 f"{o['sequences_total']}; min orient_acc {ff(o['orient_acc_min'])}"
                 + (f"; failed runs {o['cases_failed']} (not correctly oriented incl. failed: "
                    f"{o['cases_not_correctly_oriented_incl_failed']})" if o.get("cases_failed") else ""))
        if "sequences_flipped_relative_to_input" in o:
            L.append(f"  - output strand differs from input strand for {o['sequences_flipped_relative_to_input']} of "
                     f"{o['sequences_with_eval']} sequences")
        if t != "input":
            L.append(f"  - orient_acc range by kind/mode: {rnd(o['orient_acc_range_by_kind_mode'], 3)}")
        if o["cases"] and t in ("pandia", "circuclust", "circuclust_id03", "anvio"):
            L.append("  - cases: " + "; ".join(f"{x['case']} ({x['misoriented']}/{x['n']})" for x in o["cases"]))
    for t, cb in m["circuclust_clusters"].items():
        L.append(f"- **{NAME[t]} clusters**: {cb['cases']} cases read; {cb['cases_multi_cluster']} with > 1 cluster "
                 f"(max {cb['clusters_max']}); sequences outside the largest cluster {cb['outside_largest_total']}; "
                 f"misoriented {cb['misoriented_total']}, of which outside the largest cluster "
                 f"{cb['misoriented_outside_largest']}; misoriented with a single cluster: "
                 f"{cb['cases_misoriented_single_cluster']}")
        for x in cb["detail"]:
            L.append(f"  - {x['case']}: clusters {x['cluster_sizes']}, outside largest {len(x['outside_largest'])}, "
                     f"misoriented {len(x['misoriented'])} (outside largest {len(x['misoriented_outside_largest'])}),"
                     f" orient {ff(x['orient_acc'])}, entropy {ff(x['wentropy'], 4)} (P {ff(x['wentropy_pandia'], 4)}, "
                     f"input {ff(x['wentropy_input'], 4)})")
    L += ["", "## 4. Start accuracy (simulated cases; start error over correctly oriented sequences)", ""]
    for t, s in m["start"].items():
        q = s["start_err_mean_per_case"]
        L.append(f"- **{NAME[t]}**: {s['cases']} cases; per-case mean start error min {ff(q['min'], 2)}, median "
                 f"{ff(q['median'], 2)}, max {ff(q['max'], 2)}; cases at 0: {s['cases_zero']}, <=1: {s['cases_le1']},"
                 f" <=5: {s['cases_le5']}; all sequences within 10 columns in {s['cases_all_within10']} cases; "
                 f"fraction of sequences within 10: {ff(s['frac_sequences_within10'], 4)}, within 100: "
                 f"{ff(s['frac_sequences_within100'], 4)}")
        L.append(f"  - by mode: {rnd(s['by_mode'], 3)}")
        L.append("  - worst: " + "; ".join(f"{x['case']} (mean {ff(x['start_err_mean'], 1)}, w10 "
                                            f"{ff(x['start_within10'], 2)})" for x in s["worst"][:4]))
    L += ["", "## 5. SP (simulated), pandia vs each tool", ""]
    for t, s in m["sp"].items():
        if t.endswith("_by_mode"):
            L.append(f"- pandia SP range by mode: {rnd(s, 4)}")
            continue
        L.append(f"- **vs {NAME[t]}**: P higher {s['ref_higher']} {s['ref_higher_by_mode']}, lower {s['ref_lower']} "
                 f"{s['ref_lower_by_mode']}, equal {s['equal']}; max P higher {rnd(s['max_ref_higher'], 5)} (R only: "
                 f"{rnd(s['max_ref_higher_R_only'], 5)}); max P lower {rnd(s['max_ref_lower'], 5)}; mean diff "
                 f"{ff(s['mean_diff_ref_minus_tool'], 4)}; tool SP range by mode {rnd(s['sp_range_by_mode'], 3)}")
    L += ["", "## 6. Output aligns worse than the raw input (higher wentropy)", ""]
    for t, s in m["worse_than_input"].items():
        L.append(f"- **{NAME[t]}**: {s['cases_higher_than_input']} cases (beyond 5e-4: "
                 f"{s['cases_higher_than_input_beyond_tie']}) {s['by_kind_mode']}")
        for x in s["cases"][:20]:
            L.append(f"  - {x['case']}: {ff(x['went'], 4)} vs input {ff(x['went_input'], 4)} (orient {ff(x['orient_acc'])})")
    L += ["", "## 7. Run time and memory", "", m["runtime"]["note"], ""]
    for t in TOOLS:
        s = m["runtime"].get(t)
        if not s:
            continue
        L.append(f"- **{NAME[t]}**: total wall {ff(s['wall_h_total'], 2)} h, CPU {ff(s['cpu_h_total'], 2)} h")
        for cls in ("small", "large"):
            if cls in s:
                c = s[cls]
                L.append(f"  - {cls} ({c['cases']} cases, n {c['n_range']}): wall {ff(c['wall_s_min'], 1)}-"
                         f"{ff(c['wall_s_max'], 1)} s (max {c['wall_s_max_case']}); RSS {ff(c['rss_mb_min'], 0)}-"
                         f"{ff(c['rss_mb_max'], 0)} MB (max {c['rss_mb_max_case']})")
        co = s.get("completed_only")
        if co:
            L.append(f"  - completed runs only ({co['cases']}; {co['failed']} failed): total wall "
                     f"{ff(co['wall_h_total'], 2)} h, CPU {ff(co['cpu_h_total'], 2)} h; " +
                     "; ".join(f"{cls} wall {ff(co[cls]['wall_s_min'], 1)}-{ff(co[cls]['wall_s_max'], 1)} s, RSS "
                               f"{ff(co[cls]['rss_mb_min'], 0)}-{ff(co[cls]['rss_mb_max'], 0)} MB"
                               for cls in ("small", "large") if cls in co))
            q = co.get("wall_ratio_vs_pandia")
            if q:
                L.append(f"  - completed runs only: wall ratio {t}/pandia median {ff(q['median'], 1)}, IQR "
                         f"{ff(q['q25'], 1)}-{ff(q['q75'], 1)}, range {ff(q['min'], 1)}-{ff(q['max'], 1)}; RSS ratio "
                         f"median {ff((co.get('rss_ratio_vs_pandia') or {}).get('median'), 1)}")
        L.append(f"  - large sets wall s: {rnd(s['large_sets_wall_s'], 1)}")
        L.append(f"  - large sets RSS MB: {rnd(s['large_sets_rss_mb'], 0)}")
        if "wall_ratio_vs_pandia" in s:
            q = s["wall_ratio_vs_pandia"]
            L.append(f"  - wall ratio {t}/pandia: median {ff(q['median'], 1)}, IQR {ff(q['q25'], 1)}-"
                     f"{ff(q['q75'], 1)}, range {ff(q['min'], 1)} ({q['min_case']}) - {ff(q['max'], 1)} "
                     f"({q['max_case']}); by size class " +
                     ", ".join(f"{k}: median {ff(v['median'], 1)} range {ff(v['min'], 1)}-{ff(v['max'], 1)}"
                               for k, v in s["wall_ratio_by_size_class"].items() if v))
            L.append(f"  - cases where {t} is faster than pandia: {len(s['cases_faster_than_pandia'])} "
                     f"{s['cases_faster_than_pandia'][:10]}; uses less memory: "
                     f"{len(s['cases_less_memory_than_pandia'])}; RSS ratio median "
                     f"{ff((s['rss_ratio_vs_pandia'] or {}).get('median'), 1)}")
    f = m["flags"]
    L += ["", "## 8. pandia report flags", "",
          f"- start flags (orientation/start disagrees with k-mer evidence): {f['start_flags_total']} records in "
          f"{len(f['cases_with_start_flags'])} cases {f['cases_with_start_flags']}",
          f"- partial alignments: {f['partial_alignment_records']} records in {f['cases_with_partial']} cases; max "
          f"{f['partial_max_per_case']} per case ({f['partial_max_cases']})",
          f"- components > 1: {f['cases_components_gt1']}; unplaced: {f['unplaced_total']} {f['cases_with_unplaced']}",
          f"- sequences reverse-complemented by pandia (run.json n_flipped, summed): {f['flipped_total']}",
          f"- start snapping applied in {f['cases_with_start_snap']} cases",
          f"- note types: {f['note_counts']}",
          f"- Suina R+PI: {f['suina_RPI_summary']}"]
    for x in f["suina_RPI"]:
        L.append(f"  - {x['case']}: flagged {len(x['flagged'])}, truly inverted {len(x['truly_inverted'])}, TP "
                 f"{x['true_positive']}, FP {x['false_positive']}, missed {x['missed']}")
    L.append(f"- inversion flags outside R+PI: {f['inversion_flags_outside_RPI']}")
    L.append(f"- Animals10 NC_040161.1 flagged as possible partial inversion in "
             f"{f['animals10_NC_040161.1_flagged_inversion']} of {f['animals10_NC_040161.1_cases']} cases")
    L += ["", "## 9. Pending blocks", ""]
    sc = N.get("scaling")
    if sc:
        L.append("### Scaling")
        for t, rows in sc["per_n"].items():
            if not rows:
                L.append(f"- {NAME[t]}: no records yet")
                continue
            L.append(f"- {NAME[t]}: " + "; ".join(f"n={r['n']}: {ff(r['wall_s'], 1)} s, {ff(r['rss_mb'], 0)} MB, "
                                                  f"orient {ff(r['orient_acc'])}, SP {ff(r['sp'], 3)}"
                                                  + (" FAILED" if r["failed"] else "") for r in rows))
            fz = sc["fits"].get(t, {})
            L.append(f"  - exponent all n {ff((fz.get('all_n') or {}).get('exponent'), 2)}, n<=160 "
                     f"{ff((fz.get('n_le_160') or {}).get('exponent'), 2)}; RSS exponent "
                     f"{ff((fz.get('rss_all_n') or {}).get('exponent'), 2)}; s/genome {rnd(fz.get('wall_s_per_genome_range'), 2)}")
        if sc.get("ratios_vs_pandia"):
            L.append(f"- wall ratios vs pandia: {rnd(sc['ratios_vs_pandia'], 1)}")
    else:
        L.append("- scaling: not available yet")
    D = N.get("deep")
    if D:
        L.append("### Deep divergence")
        for tag in ("pandia", "circuclust", "circuclust_id03", "anvio"):
            if tag + "_summary" in D:
                L.append(f"- {NAME[tag]}: {rnd(D[tag + '_summary'], 3)}")
        for r in D["cases"]:
            if not any(r.get(t) for t in ("pandia", "circuclust", "circuclust_id03", "anvio")):
                L.append(f"  - {r['case']}: no results yet")
                continue
            L.append(f"  - {r['case']}: " + "; ".join(
                (f"{SHORT[t]} FAILED (rc {r[t]['rc']}, {ff(r[t]['wall_s'], 1)} s)" if r[t].get("failed") else
                 f"{SHORT[t]} orient {ff(r[t]['orient_acc'])}, serr mean {ff(r[t]['start_err_mean'], 1)} max "
                 f"{r[t]['start_err_max']}, wall {ff(r[t]['wall_s'], 1)}"
                 + (f", comps {r[t].get('components')}" if t == "pandia" else ""))
                for t in ("pandia", "circuclust", "circuclust_id03", "anvio") if r.get(t)))
    else:
        L.append("- deep divergence: not available yet")
    sr = N.get("sarco_raw")
    L.append("### Sarcopterygii as deposited" if sr else "- Sarcopterygii as deposited: not available yet")
    if sr:
        tm, rj, rp = sr.get("time") or {}, sr.get("run_json") or {}, sr.get("report") or {}
        o, dpo = sr.get("output") or {}, sr.get("deposited") or {}
        L.append(f"- wall {ff(tm.get('wall_s'), 1)} s, peak RSS {ff((tm.get('max_rss_kb') or 0) / 1024, 0)} MB "
                 f"(/usr/bin/time -v), exit {tm.get('exit_status')}; user+sys "
                 f"{ff((tm.get('user_s') or 0) + (tm.get('sys_s') or 0), 1)} s")
        L.append(f"- placed {rp.get('placed')}/{rp.get('records')}, components {rp.get('components')}, flipped "
                 f"{rp.get('flipped')}, start-flagged {rp.get('start_flagged')}, partial alignments "
                 f"{rp.get('partial_alignment')}, inversion-flagged {rp.get('inversion_flagged')}; run.json {rj}")
        L.append(f"- minority-strand records {sr.get('minority_strand_records')}, reverse-complemented by Pandia: "
                 f"{sr.get('minority_strand_records_reverse_complemented')}")
        L.append(f"- MSA of output: entropy {ff(o.get('wentropy'), 4)}, {o.get('msa_len')} columns, orient "
                 f"{ff(o.get('orient_acc'))}; as deposited: entropy {ff(dpo.get('wentropy'), 4)}, "
                 f"{dpo.get('msa_len')} columns")
    ho = N.get("heldout")
    if ho:
        L.append("### Held-out simulations")
        L.append(f"- cases {ho['cases_total']}; records {ho['records']}")
        for k, r in ho["ranking"].items():
            L.append(f"- {k}: a wins {r['a_wins']} {r['a_wins_by']}, b wins {r['b_wins']} {r['b_wins_by']}, ties {r['ties']}")
        for t, s in ho["start"].items():
            q = s["start_err_mean_per_case"]
            L.append(f"- start {NAME[t]}: per-case mean max {ff(q['max'], 2)}, cases at 0 {s['cases_zero']}/{s['cases']},"
                     f" frac within 10 {ff(s['frac_sequences_within10'], 4)}")
        L.append(f"- pandia main vs held-out start: {rnd(ho['pandia_start_main_vs_heldout'], 4)}")
        for t, o in ho["orientation"].items():
            L.append(f"- orientation {NAME[t]}: cases < 1: {o['cases_orient_lt1']}, misoriented {o['misoriented_sequences']}")
        for t, s in ho["sp"].items():
            if not t.endswith("_by_mode"):
                L.append(f"- SP vs {NAME[t]}: P higher {s['ref_higher']}, lower {s['ref_lower']}, equal {s['equal']}")
    else:
        L.append("- held-out simulations: not available yet")
    A = N.get("anvio") or {}
    L += ["", "## 10. anvi'o runs (anvi-reorient-genomes v9, defaults, reference chosen automatically)", "",
          "Aborted: rc != 0 and no output (a failed run). Omitted genomes: genomes of a completed run with no single "
          "output record (anvio_status.tsv n_records != 1); evaluate.py counts them as invalid. Misoriented "
          "written genome: valid but not in the modal orientation. Statuses from anvi'o's final report.", ""]
    for part in ("main", "heldout", "scaling", "stress"):
        b = A.get(part)
        if not b:
            L.append(f"- {part}: not available yet")
            continue
        L.append(f"- **{part}**: {b['runs']} runs, {b['completed']} completed, {b['aborted']} aborted "
                 f"(wall of aborted runs {rnd(b['aborted_wall_s_range'], 1)} s); not correctly oriented incl. aborted "
                 f"{b['cases_not_correctly_oriented_incl_aborted']} (completed with orient_acc < 1: "
                 f"{b['cases_orient_lt1']})")
        if b["aborted"]:
            L.append("  - aborted by group: " + "; ".join(f"{g} {v['aborted']}/{v['runs']}"
                                                         for g, v in b["aborted_by_group"].items()))
            L.append(f"  - abort messages (last line of anvio.log matching 'Error'): {b['abort_errors']}")
        if b["completed_error_lines"]:
            L.append(f"  - completed runs with an Error line in anvio.log: {b['completed_error_lines']}")
        L.append(f"  - completed runs with omitted genomes: {b['runs_with_omitted_genomes']}, genomes omitted "
                 f"{b['omitted_genomes']} {b['omitted_by_status']}" +
                 ("; " + "; ".join(f"{x['case']}: {[o[0] + ' ' + o[1] for o in x['omitted']]}"
                                   for x in b["omitted_detail"]) if b["omitted_detail"] else ""))
        L.append(f"  - status of the {b['genomes_in_completed_runs']} genomes in completed runs: "
                 f"{b['status_counts_completed']}")
        L.append(f"  - completed runs with a misoriented written genome: {b['cases_with_misoriented_written_genome']}"
                 f" ({b['misoriented_written_genomes']} genomes; status {b['status_of_misoriented_written']})" +
                 ("; " + "; ".join(f"{x['case']} {x['misoriented']}" for x in b["misoriented_detail"][:10])
                  if b["misoriented_detail"] else ""))
        L.append("  - by status (valid genomes): " + "; ".join(
            f"{k}: {v['genomes']} genomes, misoriented {v['misoriented']}, start error <= 10 in "
            f"{v['start_err_le10']}/{v['with_start_err']}" for k, v in b["status_outcome"].items()))
        if b["status_missing"]:
            L.append(f"  - anvio_status.tsv missing: {b['status_missing']}")
    return "\n".join(L) + "\n"


# ------------------------------------------------------------------------------------------------ main

def analyze_main(T, cases, missing_loses):
    out = {"cases_total": len(cases), "records": {t: sum(c in T[t] for c in cases) for t in TOOLS + ["input"]},
           "failed": {t: sorted(c for c in cases if c in T[t] and failed(T[t][c])) for t in TOOLS}}
    out["ranking"] = {f"{a}_vs_{b}": ranking(T, a, b, cases, missing_loses) for a, b in PAIRS}
    out["groups"] = per_group(T, cases, TOOLS)
    out["orientation"] = orientation_block(T, cases, TOOLS)
    out["circuclust_clusters"] = {t: circuclust_block(T, cases, t) for t in ("circuclust", "circuclust_id03")}
    out["start"] = start_block(T, cases, TOOLS)
    out["sp"] = sp_block(T, cases, "pandia", ["circuclust", "circuclust_id03", "mars", "anvio"])
    out["worse_than_input"] = worse_than_input(T, cases, TOOLS)
    out["runtime"] = runtime_block(T, cases, TOOLS)
    out["flags"] = flags_block(T, cases, None)
    # alignment length relative to mean sequence length, sim R+RC
    out["msa_len_ratio_sim_RRC"] = {t: mean([T[t][c].get("msa_len_ratio") for c in cases if c in T[t]
                                             and T[t][c]["kind"] == "sim" and T[t][c]["mode"] == "shift_rc"])
                                    for t in TOOLS + ["input"]}
    return out


def analyze_heldout(bench, T_main, main_cases, missing_loses):
    p = os.path.join(bench, "heldout", "results.jsonl")                 # circuclust, anvi'o, input
    p_pan = os.path.join(bench, PL["heldout"], "results.jsonl")         # Pandia
    if not os.path.exists(p) or not os.path.exists(p_pan):
        warn(f"held-out simulations: {p} or {p_pan} not found; block skipped")
        return None
    H = {**load(p_pan, ["pandia"]), **load(p, ["circuclust", "circuclust_id03", "anvio", "input"])}
    fill_n(H, ["anvio"], ["input", "pandia"])
    cases = sorted(set().union(*[set(v) for v in H.values()]))
    tools = ["pandia", "circuclust", "circuclust_id03", "anvio"]
    if not H["anvio"]:
        warn(f"held-out simulations: no anvio records in {p}")
    out = {"source": {"pandia": p_pan, "others": p}, "cases_total": len(cases), "records": {t: len(H[t]) for t in H},
           "failed": {t: sorted(c for c in cases if c in H[t] and failed(H[t][c])) for t in tools}}
    out["ranking"] = {f"{a}_vs_{b}": ranking(H, a, b, cases, missing_loses)
                      for a, b in [("pandia", "circuclust"), ("pandia", "circuclust_id03"),
                                   ("circuclust", "circuclust_id03"), ("pandia", "anvio"),
                                   ("circuclust_id03", "anvio")]}
    out["orientation"] = {t: v for t, v in orientation_block(H, cases, tools).items() if t in tools}
    out["start"] = start_block(H, cases, tools)
    out["sp"] = sp_block(H, cases, "pandia", ["circuclust", "circuclust_id03", "anvio"])
    main_sim = [c for c in main_cases if c in T_main["pandia"] and T_main["pandia"][c]["kind"] == "sim"]
    ms = start_block(T_main, main_sim, ["pandia"]).get("pandia")
    hs = out["start"].get("pandia")
    if ms and hs:
        out["pandia_start_main_vs_heldout"] = {
            "main": {"cases": ms["cases"], "mean_of_case_means": ms["start_err_mean_per_case"]["mean"],
                     "max_case_mean": ms["start_err_mean_per_case"]["max"], "cases_zero": ms["cases_zero"],
                     "frac_within10": ms["frac_sequences_within10"]},
            "heldout": {"cases": hs["cases"], "mean_of_case_means": hs["start_err_mean_per_case"]["mean"],
                        "max_case_mean": hs["start_err_mean_per_case"]["max"], "cases_zero": hs["cases_zero"],
                        "frac_within10": hs["frac_sequences_within10"]}}
    else:
        out["pandia_start_main_vs_heldout"] = None
    # group means (sim n/d/mode)
    out["groups"] = per_group(H, cases, tools)
    return out, H


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("--bench", default="bench_runs", help="directory with the benchmark runs (default: %(default)s)")
    ap.add_argument("-o", "--outdir", default="paper_out", help="output directory (default: %(default)s)")
    ap.add_argument("--missing-loses", action="store_true",
                    help="count a case without any record for a tool as lost by that tool")
    ap.add_argument("--no-figures", action="store_true", help="skip the figures")
    a = ap.parse_args()
    B = a.bench
    for sub in ("tables", "figures"):
        os.makedirs(os.path.join(a.outdir, sub), exist_ok=True)

    T = load(os.path.join(B, PL["main"], "results.jsonl"), ["pandia"])
    T.update(load(os.path.join(B, "full", "results.jsonl"), ["mars", "input"]))
    rerun = os.path.join(B, "mars_rerun", "results.jsonl")
    if os.path.exists(rerun):
        T["mars"].update(load(rerun, ["mars"])["mars"])
    T.update(load(os.path.join(B, "circuclust", "results.jsonl"), ["circuclust", "circuclust_id03"]))
    T.update(load(os.path.join(B, "anvio", "results.jsonl"), ["anvio"]))
    fill_n(T, ["anvio"], ["input", "pandia"])
    for t in TOOLS + ["input"]:
        if not T[t]:
            sys.exit(f"no records for {t}; check --bench ({B})")
    cases = sorted(T["input"], key=lambda c: (group_key(T["input"][c]), c))
    for t in TOOLS:
        miss = [c for c in cases if c not in T[t]]
        if miss:
            warn(f"{t}: no record for {len(miss)} of {len(cases)} main cases: {miss[:8]}"
                 + (" (counted as lost)" if a.missing_loses else " (left out of the pairwise counts)"))

    N = {"pandia_version": {"layout": "graph", **PL}, "main": analyze_main(T, cases, a.missing_loses)}
    sc = scaling_block(B)
    S = None
    if sc:
        N["scaling"], S = sc
    N["deep"] = stress_block(B)
    N["sarco_raw"] = sarco_block(B)
    ho = analyze_heldout(B, T, cases, a.missing_loses)
    N["heldout"], H = ho if ho else (None, None)
    # anvi'o: aborted runs, omitted genomes and per-genome status, per benchmark part
    N["anvio"] = {"main": anvio_block(anvio_items(T["anvio"], cases))}
    N["anvio"]["heldout"] = anvio_block(anvio_items(H["anvio"], sorted(H["anvio"]))) if H and H["anvio"] else None
    N["anvio"]["scaling"] = (anvio_block(anvio_items(S["anvio"], sorted(S["anvio"], key=lambda c: S["anvio"][c]["n"])))
                             if S and S.get("anvio") else None)
    D = N["deep"]
    st_items = [{"case": r["case"], "group": f"stress d={r['depth']}", "n": r["anvio"].get("n"),
                 "failed": bool(r["anvio"].get("failed")), "wall_s": r["anvio"].get("wall_s"),
                 "run_dir": os.path.join(B, "stress", r["case"], "out_anvio"),
                 "orient_acc": r["anvio"].get("orient_acc"),
                 "eval": read_json(os.path.join(B, "stress", r["case"], "eval_anvio.json"))}
                for r in (D["cases"] if D else []) if r.get("anvio")]
    N["anvio"]["stress"] = anvio_block(st_items) if st_items else None
    N["notes"] = WARN

    tables(N["main"]["groups"], os.path.join(a.outdir, "tables"))
    if N["heldout"]:
        table_heldout(N["heldout"]["groups"], os.path.join(a.outdir, "tables"))
    if not a.no_figures:
        fo = os.path.join(a.outdir, "figures")
        fig_sim(T, fo)
        fig_emp(T, fo, cases)
        if S and S.get("pandia"):
            fig_scaling(S, fo)
        else:
            print("NOTE: fig_scaling skipped (no Pandia scaling records)", file=sys.stderr)
        if N["deep"]:
            fig_deep(N["deep"], fo)
        else:
            print("NOTE: fig_deep skipped (no stress evaluations)", file=sys.stderr)

    # groups: drop the case lists from the JSON copy to keep it readable
    with open(os.path.join(a.outdir, "numbers.json"), "w") as fh:
        json.dump(rnd(N), fh, indent=1, default=str)
    with open(os.path.join(a.outdir, "numbers.md"), "w") as fh:
        fh.write(md(N))
    print("written to", a.outdir)


if __name__ == "__main__":
    main()
