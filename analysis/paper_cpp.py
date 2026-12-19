#!/usr/bin/env python3
"""Numbers, tables and figures for the Results of the manuscript (C++ Pandia, MARS and circuclust).

Tools (results.jsonl "tool" field) and where they come from, relative to --bench (bench_runs):
  pandia_cpp       pandia_cpp/results.jsonl                      (main benchmark, 142 cases)
  mars, input      full/results.jsonl; the MARS cases of mars_rerun/results.jsonl replace the same cases
  circuclust       circuclust/results.jsonl (circuclust v2.0, -id 0.5)
  circuclust_id03  circuclust/results.jsonl (-id 0.3)
Optional blocks, each skipped with a message when its input does not exist yet:
  scaling          scaling_cpp/results.jsonl (pandia_cpp, circuclust, circuclust_id03) and MARS from
                   scaling/results.jsonl
  deep divergence  stress/d<depth>_s<seed>/{eval_cpp.json, time_cpp.txt, out_cpp/pandia.report.tsv,
                   eval_cc0.5.json, eval_cc0.3.json, time_cc0.5.txt, time_cc0.3.txt}
  Sarcopterygii    sarco_raw_cpp/{pandia.run.json, pandia.report.tsv, run.log, eval.json,
  as deposited     eval_deposited.json}
  held-out sims    heldout/results.jsonl (pandia_cpp, circuclust, circuclust_id03)
The Python/vg runs (full_v3, tool "pandia") are not used.

Per-case ranking (as defined in the paper): orientation accuracy first; if equal, weighted column
entropy, differences <= 5e-4 counting as ties; a failed output loses. A case with no record at all for
a tool (a run still pending) is left out of the counts and listed under "missing", unless
--missing-loses is given.

Outputs in OUTDIR: numbers.json, numbers.md, tables/*.tex, figures/*.{pdf,png}.

usage: paper_cpp.py [--bench DIR] [-o OUTDIR] [--missing-loses] [--no-figures]
example (from the project root):
  env/mamba/envs/pandia/bin/python pandia-dev/analysis/paper_cpp.py --bench bench_runs -o paper_out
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
TOOLS = ["pandia_cpp", "circuclust", "circuclust_id03", "mars"]
SHORT = {"pandia_cpp": "P", "circuclust": "C", "circuclust_id03": "C3", "mars": "M", "input": "in"}
NAME = {"pandia_cpp": "Pandia", "circuclust": "circuclust (id 0.5)", "circuclust_id03": "circuclust (id 0.3)",
        "mars": "MARS", "input": "raw input"}
PAIRS = [("pandia_cpp", "mars"), ("pandia_cpp", "circuclust"), ("pandia_cpp", "circuclust_id03"),
         ("circuclust", "mars"), ("circuclust", "circuclust_id03")]
MODE_TEX = {"shift": "R", "shift_rc": "R+RC", "shift_partial": "R+PI"}
EMP_ORDER = ["suina", "apes6", "animals10", "hominoidea", "mammals22", "mammalia", "eutheria", "tetrapoda",
             "haplorrhini", "sarcopterygii"]
EMP_TEX = {"suina": "Suina", "apes6": "Apes6", "animals10": "Animals10", "hominoidea": "Hominoidea",
           "mammals22": "Mammals22", "mammalia": "Mammalia", "eutheria": "Eutheria", "tetrapoda": "Tetrapoda",
           "haplorrhini": "Haplorrhini", "sarcopterygii": "Sarcopterygii"}
MODES = ["shift", "shift_rc", "shift_partial"]
WARN = []


def warn(msg):
    WARN.append(msg)
    print("NOTE:", msg, file=sys.stderr)


# ----------------------------------------------------------------------------------------------- loading

def load(path, tools):
    """{tool: {case: record}} for the given tools; each record gets '_dir' = its run directory."""
    out = {t: {} for t in tools}
    if not os.path.exists(path):
        return out
    d = os.path.dirname(path)
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            if r.get("tool") in out:
                r["_dir"] = d
                out[r["tool"]][r["case"]] = r
    return out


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
    return read_json(os.path.join(rec["_dir"], rec["case"], f"eval_{tool}.json"))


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
        res[t] = {"cases_evaluated": len(rs), "cases_orient_lt1": len(bad),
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
                                  "wentropy_pandia_cpp": (T["pandia_cpp"].get(c) or {}).get("wentropy"),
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


def runtime_block(T, cases, tools, ref="pandia_cpp"):
    res = {"note": "MARS ran in an earlier pass under a different concurrent load; circuclust and pandia_cpp "
                   "ran two jobs x four threads each; ratios are indicative."}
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
    P = T["pandia_cpp"]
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
        d = os.path.join(r["_dir"], c, "pandia_cpp")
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
    p_cpp = os.path.join(bench, "scaling_cpp", "results.jsonl")
    p_mars = os.path.join(bench, "scaling", "results.jsonl")
    if not os.path.exists(p_cpp):
        warn(f"scaling: {p_cpp} not found; scaling block skipped")
        return None
    S = load(p_cpp, ["pandia_cpp", "circuclust", "circuclust_id03"])
    S["mars"] = load(p_mars, ["mars"])["mars"]
    res = {"per_n": {}, "fits": {}, "source": {"cpp": p_cpp, "mars": p_mars}}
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
    if S["pandia_cpp"]:
        Pn = {r["n"]: r for r in S["pandia_cpp"].values()}
        res["ratios_vs_pandia_cpp"] = {t: {n: S[t][c]["wall_s"] / Pn[S[t][c]["n"]]["wall_s"]
                                           for c in S[t] for n in [S[t][c]["n"]] if n in Pn and Pn[n]["wall_s"] > 0}
                                       for t in S if t != "pandia_cpp"}
    missing_n = sorted({10, 20, 40, 80, 160, 320, 640} - {r["n"] for r in S["pandia_cpp"].values()})
    if missing_n:
        warn(f"scaling: pandia_cpp has no record yet for n = {missing_n}")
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
    have = [d for d in dirs if os.path.exists(os.path.join(d, "eval_cpp.json"))]
    if not have:
        warn(f"deep divergence: no {bench}/stress/d*_s*/eval_cpp.json yet; block skipped")
        return None
    res = {"cases": [], "dirs_total": len(dirs), "dirs_with_cpp": len(have)}
    for d in dirs:
        m = re.match(r"d([\d.]+)_s(\d+)$", os.path.basename(d))
        row = {"case": os.path.basename(d), "depth": float(m.group(1)), "seed": int(m.group(2))}
        for tag, ev, tm in (("pandia_cpp", "eval_cpp.json", "time_cpp.txt"),
                            ("circuclust", "eval_cc0.5.json", "time_cc0.5.txt"),
                            ("circuclust_id03", "eval_cc0.3.json", "time_cc0.3.txt")):
            e = read_json(os.path.join(d, ev))
            t = parse_time_txt(os.path.join(d, tm))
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
        rep = read_report(os.path.join(d, "out_cpp", "pandia.report.tsv"))
        if rep is not None and row.get("pandia_cpp"):
            row["pandia_cpp"]["components"] = len({x.get("component") for x in rep if x.get("placed") == "True"})
            row["pandia_cpp"]["unplaced"] = sum(x.get("placed") != "True" for x in rep)
            row["pandia_cpp"]["start_flags"] = sum("disagrees" in (x.get("note") or "") for x in rep)
            row["pandia_cpp"]["partial"] = sum("partial alignment" in (x.get("note") or "") for x in rep)
        res["cases"].append(row)
    for tag in ("pandia_cpp", "circuclust", "circuclust_id03"):
        rows = [r[tag] for r in res["cases"] if r.get(tag)]
        if not rows:
            continue
        res[tag + "_summary"] = {
            "cases": len(rows), "orient_acc_lt1": sum((x["orient_acc"] or 0) < 1 - 1e-12 for x in rows),
            "start_err_mean_range": [min(x["start_err_mean"] for x in rows if x["start_err_mean"] is not None),
                                     max(x["start_err_mean"] for x in rows if x["start_err_mean"] is not None)]
            if any(x["start_err_mean"] is not None for x in rows) else None,
            "cases_start_err_mean_le5": sum((x["start_err_mean"] or 0) <= 5 for x in rows if x["start_err_mean"] is not None),
            "start_err_max_overall": max((x["start_err_max"] or 0) for x in rows),
            "wall_s_range": [min(x["wall_s"] for x in rows if x["wall_s"]), max(x["wall_s"] for x in rows if x["wall_s"])]
            if any(x["wall_s"] for x in rows) else None,
            "components_gt1": sum((x.get("components") or 1) > 1 for x in rows),
            "per_depth": {str(dp): {"cases": len(v), "orient_acc_mean": mean([x["orient_acc"] for x in v]),
                                    "start_err_mean_mean": mean([x["start_err_mean"] for x in v]),
                                    "start_err_mean_max": max((x["start_err_mean"] or 0) for x in v)}
                          for dp in sorted({r["depth"] for r in res["cases"]})
                          for v in [[r[tag] for r in res["cases"] if r["depth"] == dp and r.get(tag)]] if v}}
    if len(have) < len(dirs):
        warn(f"deep divergence: {len(dirs) - len(have)} of {len(dirs)} cases have no pandia_cpp evaluation yet")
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
    d = os.path.join(bench, "sarco_raw_cpp")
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


def tables(G, outdir):
    os.makedirs(outdir, exist_ok=True)
    T4 = ["pandia_cpp", "circuclust", "circuclust_id03", "mars"]
    # (a) orientation and entropy
    rows = []
    for g, r in G.items():
        cells = [tex_group(r), MODE_TEX[r["mode"]], str(r["reps"])]
        cells += [ff(r[t]["orient_acc"]) for t in T4]
        cells += [ff(r[t]["wentropy"]) for t in T4 + ["input"]]
        rows.append((r["kind"], cells))
    head = (" & & & \\multicolumn{4}{c}{orientation accuracy} & \\multicolumn{5}{c}{weighted column entropy} \\\\\n"
            "\\cmidrule(lr){4-7}\\cmidrule(lr){8-12}\n"
            "group & mode & reps & P & C & C3 & M & P & C & C3 & M & in \\\\")
    write_table(os.path.join(outdir, "tab_summary.tex"),
                "Results per group of replicates (means over replicates). Mode: R, rotation; R+RC, rotation and "
                "reverse complement with probability 0.5; R+PI, partial inversions followed by rotation and reverse "
                "complement. sim: simulated; $n$: number of genomes; $d$: tree depth; reps: replicates. Orientation "
                "accuracy: fraction of sequences in the modal orientation. Entropy: weighted column entropy of the "
                "MAFFT alignment (lower is better). P, \\pandia{}; C, circuclust with a minimum identity of 0.5; "
                "C3, circuclust with a minimum identity of 0.3; M, MARS; in, unprocessed input.",
                "tab:summary", "llrrrrrrrrrr", head, rows, size="\\footnotesize", sep="3.5pt", float_spec="p")
    # (b) SP and start error (simulations)
    rows = []
    for g, r in G.items():
        if r["kind"] != "sim":
            continue
        cells = [tex_group(r), MODE_TEX[r["mode"]], str(r["reps"])]
        cells += [ff(r[t]["sp"], 4) for t in T4 + ["input"]]
        cells += [ff(r[t]["start_err_mean"], 1) if (r[t]["start_err_mean"] or 0) < 100 else fwall(r[t]["start_err_mean"])
                  for t in T4]
        rows.append((r["kind"], cells))
    head = (" & & & \\multicolumn{5}{c}{SP score} & \\multicolumn{4}{c}{start error} \\\\\n"
            "\\cmidrule(lr){4-8}\\cmidrule(lr){9-12}\n"
            "group & mode & reps & P & C & C3 & M & in & P & C & C3 & M \\\\")
    write_table(os.path.join(outdir, "tab_sim_sp_start.tex"),
                "Simulated data per group of replicates (means over replicates). SP: sum-of-pairs score of the MAFFT "
                "alignment against the true alignment. Start error: circular distance, in columns of the true "
                "alignment, between the start of each correctly oriented sequence and the consensus start column, "
                "averaged over sequences. Tool abbreviations as in Table~\\ref{tab:summary}.",
                "tab:sim-sp-start", "llrrrrrrrrrr", head, rows, size="\\footnotesize", sep="3.5pt")
    # (c) wall time and memory
    rows = []
    for g, r in G.items():
        cells = [tex_group(r), MODE_TEX[r["mode"]], str(r["reps"])]
        cells += [fwall(r[t]["wall_s"]) for t in T4]
        cells += [fwall(r[t]["max_rss_mb"]) for t in T4]
        rows.append((r["kind"], cells))
    head = (" & & & \\multicolumn{4}{c}{wall time (s)} & \\multicolumn{4}{c}{peak memory (MB)} \\\\\n"
            "\\cmidrule(lr){4-7}\\cmidrule(lr){8-11}\n"
            "group & mode & reps & P & C & C3 & M & P & C & C3 & M \\\\")
    write_table(os.path.join(outdir, "tab_runtime.tex"),
                "Wall time and peak resident memory per group of replicates (means over replicates; four threads). "
                "\\pandia{} and circuclust ran two jobs at a time; MARS ran in an earlier pass under a different "
                "load, so the comparison is indicative. Tool abbreviations as in Table~\\ref{tab:summary}.",
                "tab:runtime", "llrrrrrrrrr", head, rows, size="\\footnotesize", sep="3.5pt")


# ------------------------------------------------------------------------------------------- figures

COL = {"pandia_cpp": "#257de0", "mars": "#f47230", "circuclust": "#00b894", "circuclust_id03": "#00b894",
       "input": "#7a7a7a"}
MARK = {"pandia_cpp": "o", "mars": "s", "circuclust": "D", "circuclust_id03": "D", "input": "^"}
LS = {"pandia_cpp": "-", "mars": "-", "circuclust": "-", "circuclust_id03": (0, (3, 1.5)), "input": "-"}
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
            zorder=z, linewidth=1.6 if tool == "circuclust_id03" else 2,
            markersize=7 if hollow else 5, markerfacecolor="white" if hollow else COL[tool],
            markeredgecolor=COL[tool] if hollow else "white", markeredgewidth=1.4 if hollow else 0.8)


FIG_TOOLS = ["mars", "circuclust_id03", "circuclust", "pandia_cpp"]       # drawing order: Pandia on top
LEG_ORDER = ["Pandia", "circuclust (id 0.5)", "circuclust (id 0.3)", "MARS", "raw input"]


def fig_sim(T, outdir, n=10):
    plt = _plt()
    modes = [("shift", "rotated (R)"), ("shift_rc", "rotated + reverse-complemented (R+RC)")]
    metrics = [("orient_acc", "orientation accuracy"), ("sp", "SP score vs true alignment")]
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 4.8), sharex=True, sharey="row")
    # identical values are offset horizontally (in depth units) so that coinciding series stay visible
    nudge = {"pandia_cpp": -0.007, "circuclust": 0.0, "circuclust_id03": 0.007, "mars": 0.0, "input": 0.0}
    for ci, (mode, mtitle) in enumerate(modes):
        for ri, (key, ylab) in enumerate(metrics):
            ax = axes[ri][ci]
            for z, tool in enumerate(["input"] + FIG_TOOLS):
                if key == "orient_acc" and tool == "input":
                    continue
                by = collections.defaultdict(list)
                for r in T[tool].values():
                    if r["kind"] == "sim" and r["n"] == n and r["mode"] == mode and not failed(r) and r.get(key) is not None:
                        by[r["depth"]].append(r[key])
                xs = sorted(by)
                if not xs:
                    continue
                _line(ax, tool, [x + nudge[tool] for x in xs], [st.mean(by[x]) for x in xs], z=2 + z)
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
    order = [lab.index(x) for x in LEG_ORDER if x in lab]
    fig.legend([h[i] for i in order], [lab[i] for i in order], loc="upper center", ncol=len(order),
               bbox_to_anchor=(0.5, 1.0), handlelength=3.4, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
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
            vals, ties = {}, {}
            for tool in ["input"] + TOOLS:
                v = [T[tool][c]["wentropy"] for c in cs if c in T[tool] and not failed(T[tool][c])]
                if v:
                    vals[tool] = st.mean(v)
            for tool in TOOLS[1:]:
                res = [compare(T["pandia_cpp"].get(c), T[tool].get(c))[0] for c in cs
                       if c in T["pandia_cpp"] and c in T[tool]]
                ties[tool] = bool(res) and all(x == "tie" for x in res)
            if "pandia_cpp" in vals:
                rows.append((f"{EMP_TEX[ds]}  {MODE_TEX[mode]}", vals, ties))
    off = {"pandia_cpp": 0.0, "circuclust": 0.22, "circuclust_id03": -0.22, "mars": 0.0, "input": 0.0}
    fig, ax = plt.subplots(figsize=(6.0, 0.3 * len(rows) + 1.0))
    for yi, (lab, vals, ties) in enumerate(rows):
        y = len(rows) - 1 - yi
        lo, hi = min(vals.values()), max(vals.values())
        ax.plot([lo, hi], [y, y], color=GRID, linewidth=1.2, zorder=1)
        for tool in ["input", "mars", "circuclust_id03", "circuclust", "pandia_cpp"]:
            if tool not in vals:
                continue
            hollow = tool in HOLLOW
            size = {"mars": 62, "circuclust_id03": 30, "circuclust": 26, "pandia_cpp": 30, "input": 30}[tool]
            ax.scatter(vals[tool], y + off[tool], marker=MARK[tool], s=size,
                       zorder={"pandia_cpp": 6, "circuclust": 5, "circuclust_id03": 5, "mars": 3, "input": 4}[tool],
                       facecolors="white" if hollow else COL[tool], edgecolors=COL[tool] if hollow else "white",
                       linewidths=1.3 if hollow else 0.8)
        tied = [SHORT[t] for t in ("circuclust", "circuclust_id03", "mars") if ties.get(t)]
        if tied:
            ax.text(1.01, y, "= " + ", ".join(tied), transform=ax.get_yaxis_transform(), va="center",
                    fontsize=6.5, color=TEXT2)
    ax.text(1.01, len(rows) - 0.45, "ties with Pandia", transform=ax.get_yaxis_transform(), va="bottom",
            fontsize=6.5, color=TEXT2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([lab for lab, _, _ in reversed(rows)])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("weighted column entropy of the MAFFT alignment (lower is better)")
    handles = []
    for tool in ["pandia_cpp", "circuclust", "circuclust_id03", "mars", "input"]:
        hollow = tool in HOLLOW
        handles.append(Line2D([], [], linestyle="none", marker=MARK[tool], color=COL[tool],
                              markersize=7 if tool == "mars" else 5.5,
                              markerfacecolor="white" if hollow else COL[tool],
                              markeredgecolor=COL[tool] if hollow else "white", markeredgewidth=1.3 if hollow else 0.8,
                              label=NAME[tool]))
    ax.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 1.03), handletextpad=0.3,
              columnspacing=1.1)
    fig.tight_layout()
    _save(plt, fig, outdir, "fig_emp")
    return True


def fig_scaling(S, outdir):
    plt = _plt()
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.7))
    ns_all = set()
    for z, tool in enumerate(FIG_TOOLS):
        rs = sorted((r for r in S.get(tool, {}).values() if r.get("rc") in (0, 2)), key=lambda r: r["n"])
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
    order = [lab.index(x) for x in LEG_ORDER if x in lab]
    fig.legend([h[i] for i in order], [lab[i] for i in order], loc="upper center", ncol=len(order),
               bbox_to_anchor=(0.5, 1.06), handlelength=2.6)
    fig.tight_layout()
    _save(plt, fig, outdir, "fig_scaling")


def fig_deep(D, outdir):
    plt = _plt()
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.6))
    tools = [("circuclust_id03", 0.012), ("circuclust", -0.012), ("pandia_cpp", 0.0)]
    for tool, dx in tools:
        pts = [(r["depth"], r[tool]) for r in D["cases"] if r.get(tool)]
        if not pts:
            continue
        hollow = tool in HOLLOW
        kw = dict(marker=MARK[tool], color=COL[tool], linestyle="none",
                  markerfacecolor="white" if hollow else COL[tool], markeredgecolor=COL[tool] if hollow else "white",
                  markeredgewidth=1.2 if hollow else 0.6, markersize=6 if hollow else 5, label=NAME[tool],
                  zorder=5 if tool == "pandia_cpp" else 3)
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
    order = [lab.index(x) for x in LEG_ORDER if x in lab]
    fig.legend([h[i] for i in order], [lab[i] for i in order], loc="upper center", ncol=len(order),
               bbox_to_anchor=(0.5, 1.06))
    fig.tight_layout()
    _save(plt, fig, outdir, "fig_deep")


# ------------------------------------------------------------------------------------------ numbers.md

def md(N):
    L = ["# Numbers for the Results (pandia_cpp vs circuclust vs MARS)", ""]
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
        ent = [x for x in r["a_won"] if x["criterion"] != "orientation"]
        if ent:
            L.append(f"  - cases won by {a} on entropy/failure: " + "; ".join(
                f"{x['case']} [" + ", ".join(f"{k}={ff(v, 4)}" for k, v in x.items()
                                             if k not in ("case", "criterion")) + "]" for x in ent))
        if r["missing"]:
            L.append(f"  - missing records: {r['missing']}")
    L += ["", "## 2. Per-group means (see tables/tab_summary.tex etc.)", ""]
    hdr = "| group | reps | orient P/C/C3/M | went P/C/C3/M/in | SP P/C/C3/M/in | serr P/C/C3/M | wall P/C/C3/M | RSS MB P/C/C3/M |"
    L += [hdr, "|" + "---|" * 8]
    for g, r in m["groups"].items():
        T4 = TOOLS
        L.append(f"| {g} | {r['reps']} | " + "/".join(ff(r[t]["orient_acc"]) for t in T4) + " | " +
                 "/".join(ff(r[t]["wentropy"]) for t in T4 + ["input"]) + " | " +
                 "/".join(ff(r[t]["sp"], 4) for t in T4 + ["input"]) + " | " +
                 "/".join(ff(r[t]["start_err_mean"], 1) for t in T4) + " | " +
                 "/".join(ff(r[t]["wall_s"], 1) for t in T4) + " | " +
                 "/".join(ff(r[t]["max_rss_mb"], 0) for t in T4) + " |")
    L += ["", "## 3. Orientation", ""]
    for t, o in m["orientation"].items():
        L.append(f"- **{NAME[t]}**: cases with orient_acc < 1: {o['cases_orient_lt1']} of {o['cases_evaluated']} "
                 f"{o['cases_orient_lt1_by_kind_mode']}; misoriented sequences {o['misoriented_sequences']} of "
                 f"{o['sequences_total']}; min orient_acc {ff(o['orient_acc_min'])}")
        if "sequences_flipped_relative_to_input" in o:
            L.append(f"  - output strand differs from input strand for {o['sequences_flipped_relative_to_input']} of "
                     f"{o['sequences_with_eval']} sequences")
        if t != "input":
            L.append(f"  - orient_acc range by kind/mode: {rnd(o['orient_acc_range_by_kind_mode'], 3)}")
        if o["cases"] and t in ("pandia_cpp", "circuclust", "circuclust_id03"):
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
                     f" orient {ff(x['orient_acc'])}, entropy {ff(x['wentropy'], 4)} (P {ff(x['wentropy_pandia_cpp'], 4)}, "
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
    L += ["", "## 5. SP (simulated), pandia_cpp vs each tool", ""]
    for t, s in m["sp"].items():
        if t.endswith("_by_mode"):
            L.append(f"- pandia_cpp SP range by mode: {rnd(s, 4)}")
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
        L.append(f"  - large sets wall s: {rnd(s['large_sets_wall_s'], 1)}")
        L.append(f"  - large sets RSS MB: {rnd(s['large_sets_rss_mb'], 0)}")
        if "wall_ratio_vs_pandia_cpp" in s:
            q = s["wall_ratio_vs_pandia_cpp"]
            L.append(f"  - wall ratio {t}/pandia_cpp: median {ff(q['median'], 1)}, IQR {ff(q['q25'], 1)}-"
                     f"{ff(q['q75'], 1)}, range {ff(q['min'], 1)} ({q['min_case']}) - {ff(q['max'], 1)} "
                     f"({q['max_case']}); by size class " +
                     ", ".join(f"{k}: median {ff(v['median'], 1)} range {ff(v['min'], 1)}-{ff(v['max'], 1)}"
                               for k, v in s["wall_ratio_by_size_class"].items() if v))
            L.append(f"  - cases where {t} is faster than pandia_cpp: {len(s['cases_faster_than_pandia_cpp'])} "
                     f"{s['cases_faster_than_pandia_cpp'][:10]}; uses less memory: "
                     f"{len(s['cases_less_memory_than_pandia_cpp'])}; RSS ratio median "
                     f"{ff((s['rss_ratio_vs_pandia_cpp'] or {}).get('median'), 1)}")
    f = m["flags"]
    L += ["", "## 8. pandia_cpp report flags", "",
          f"- start flags (orientation/start disagrees with k-mer evidence): {f['start_flags_total']} records in "
          f"{len(f['cases_with_start_flags'])} cases {f['cases_with_start_flags']}",
          f"- partial alignments: {f['partial_alignment_records']} records in {f['cases_with_partial']} cases; max "
          f"{f['partial_max_per_case']} per case ({f['partial_max_cases']})",
          f"- components > 1: {f['cases_components_gt1']}; unplaced: {f['unplaced_total']} {f['cases_with_unplaced']}",
          f"- sequences reverse-complemented by pandia_cpp (run.json n_flipped, summed): {f['flipped_total']}",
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
            L.append(f"- {NAME[t]}: " + "; ".join(f"n={r['n']}: {ff(r['wall_s'], 1)} s, {ff(r['rss_mb'], 0)} MB, "
                                                  f"orient {ff(r['orient_acc'])}, SP {ff(r['sp'], 3)}" for r in rows))
            fz = sc["fits"].get(t, {})
            L.append(f"  - exponent all n {ff((fz.get('all_n') or {}).get('exponent'), 2)}, n<=160 "
                     f"{ff((fz.get('n_le_160') or {}).get('exponent'), 2)}; RSS exponent "
                     f"{ff((fz.get('rss_all_n') or {}).get('exponent'), 2)}; s/genome {rnd(fz.get('wall_s_per_genome_range'), 2)}")
        if sc.get("ratios_vs_pandia_cpp"):
            L.append(f"- wall ratios vs pandia_cpp: {rnd(sc['ratios_vs_pandia_cpp'], 1)}")
    else:
        L.append("- scaling: not available yet")
    D = N.get("deep")
    if D:
        L.append("### Deep divergence")
        for tag in ("pandia_cpp", "circuclust", "circuclust_id03"):
            if tag + "_summary" in D:
                L.append(f"- {NAME[tag]}: {rnd(D[tag + '_summary'], 3)}")
        for r in D["cases"]:
            if not any(r.get(t) for t in ("pandia_cpp", "circuclust", "circuclust_id03")):
                L.append(f"  - {r['case']}: no results yet")
                continue
            L.append(f"  - {r['case']}: " + "; ".join(
                f"{SHORT[t]} orient {ff(r[t]['orient_acc'])}, serr mean {ff(r[t]['start_err_mean'], 1)} max "
                f"{r[t]['start_err_max']}, wall {ff(r[t]['wall_s'], 1)}" + (f", comps {r[t].get('components')}" if t == "pandia_cpp" else "")
                for t in ("pandia_cpp", "circuclust", "circuclust_id03") if r.get(t)))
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
        L.append(f"- pandia_cpp main vs held-out start: {rnd(ho['pandia_cpp_start_main_vs_heldout'], 4)}")
        for t, o in ho["orientation"].items():
            L.append(f"- orientation {NAME[t]}: cases < 1: {o['cases_orient_lt1']}, misoriented {o['misoriented_sequences']}")
        for t, s in ho["sp"].items():
            if not t.endswith("_by_mode"):
                L.append(f"- SP vs {NAME[t]}: P higher {s['ref_higher']}, lower {s['ref_lower']}, equal {s['equal']}")
    else:
        L.append("- held-out simulations: not available yet")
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
    out["sp"] = sp_block(T, cases, "pandia_cpp", ["circuclust", "circuclust_id03", "mars"])
    out["worse_than_input"] = worse_than_input(T, cases, TOOLS)
    out["runtime"] = runtime_block(T, cases, TOOLS)
    out["flags"] = flags_block(T, cases, None)
    # alignment length relative to mean sequence length, sim R+RC
    out["msa_len_ratio_sim_RRC"] = {t: mean([T[t][c].get("msa_len_ratio") for c in cases if c in T[t]
                                             and T[t][c]["kind"] == "sim" and T[t][c]["mode"] == "shift_rc"])
                                    for t in TOOLS + ["input"]}
    return out


def analyze_heldout(bench, T_main, main_cases, missing_loses):
    p = os.path.join(bench, "heldout", "results.jsonl")
    if not os.path.exists(p):
        warn(f"held-out simulations: {p} not found; block skipped")
        return None
    H = load(p, ["pandia_cpp", "circuclust", "circuclust_id03", "input"])
    cases = sorted(set().union(*[set(v) for v in H.values()]))
    tools = ["pandia_cpp", "circuclust", "circuclust_id03"]
    out = {"source": p, "cases_total": len(cases), "records": {t: len(H[t]) for t in H}}
    out["ranking"] = {f"{a}_vs_{b}": ranking(H, a, b, cases, missing_loses)
                      for a, b in [("pandia_cpp", "circuclust"), ("pandia_cpp", "circuclust_id03"),
                                   ("circuclust", "circuclust_id03")]}
    out["orientation"] = {t: v for t, v in orientation_block(H, cases, tools).items() if t in tools}
    out["start"] = start_block(H, cases, tools)
    out["sp"] = sp_block(H, cases, "pandia_cpp", ["circuclust", "circuclust_id03"])
    main_sim = [c for c in main_cases if c in T_main["pandia_cpp"] and T_main["pandia_cpp"][c]["kind"] == "sim"]
    ms = start_block(T_main, main_sim, ["pandia_cpp"]).get("pandia_cpp")
    hs = out["start"].get("pandia_cpp")
    if ms and hs:
        out["pandia_cpp_start_main_vs_heldout"] = {
            "main": {"cases": ms["cases"], "mean_of_case_means": ms["start_err_mean_per_case"]["mean"],
                     "max_case_mean": ms["start_err_mean_per_case"]["max"], "cases_zero": ms["cases_zero"],
                     "frac_within10": ms["frac_sequences_within10"]},
            "heldout": {"cases": hs["cases"], "mean_of_case_means": hs["start_err_mean_per_case"]["mean"],
                        "max_case_mean": hs["start_err_mean_per_case"]["max"], "cases_zero": hs["cases_zero"],
                        "frac_within10": hs["frac_sequences_within10"]}}
    else:
        out["pandia_cpp_start_main_vs_heldout"] = None
    # group means (sim n/d/mode)
    out["groups"] = per_group(H, cases, tools)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("--bench", default="bench_runs", help="directory with the benchmark runs (default: %(default)s)")
    ap.add_argument("-o", "--outdir", default="paper_cpp_out", help="output directory (default: %(default)s)")
    ap.add_argument("--missing-loses", action="store_true",
                    help="count a case without any record for a tool as lost by that tool")
    ap.add_argument("--no-figures", action="store_true", help="skip the figures")
    a = ap.parse_args()
    B = a.bench
    for sub in ("tables", "figures"):
        os.makedirs(os.path.join(a.outdir, sub), exist_ok=True)

    T = load(os.path.join(B, "pandia_cpp", "results.jsonl"), ["pandia_cpp"])
    T.update(load(os.path.join(B, "full", "results.jsonl"), ["mars", "input"]))
    rerun = os.path.join(B, "mars_rerun", "results.jsonl")
    if os.path.exists(rerun):
        T["mars"].update(load(rerun, ["mars"])["mars"])
    T.update(load(os.path.join(B, "circuclust", "results.jsonl"), ["circuclust", "circuclust_id03"]))
    for t in TOOLS + ["input"]:
        if not T[t]:
            sys.exit(f"no records for {t}; check --bench ({B})")
    cases = sorted(T["input"], key=lambda c: (group_key(T["input"][c]), c))
    for t in TOOLS:
        miss = [c for c in cases if c not in T[t]]
        if miss:
            warn(f"{t}: no record for {len(miss)} of {len(cases)} main cases: {miss[:8]}"
                 + (" (counted as lost)" if a.missing_loses else " (left out of the pairwise counts)"))

    N = {"main": analyze_main(T, cases, a.missing_loses)}
    sc = scaling_block(B)
    S = None
    if sc:
        N["scaling"], S = sc
    N["deep"] = stress_block(B)
    N["sarco_raw"] = sarco_block(B)
    N["heldout"] = analyze_heldout(B, T, cases, a.missing_loses)
    N["notes"] = WARN

    tables(N["main"]["groups"], os.path.join(a.outdir, "tables"))
    if not a.no_figures:
        fo = os.path.join(a.outdir, "figures")
        fig_sim(T, fo)
        fig_emp(T, fo, cases)
        if S and S.get("pandia_cpp"):
            fig_scaling(S, fo)
        else:
            print("NOTE: fig_scaling skipped (no scaling_cpp records)", file=sys.stderr)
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
