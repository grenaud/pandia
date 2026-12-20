#!/usr/bin/env python3
"""Compare the graph benchmark (pandia_graph) with the stored bench_runs results of the other tools.
Prints markdown tables. usage: graph_bench_compare.py NEW_MAIN_DIR NEW_HELDOUT_DIR BENCH_RUNS  (see graph_benchmark.md)"""
import json, os, statistics as st, sys, math, collections

NEW, NEWH, BR = sys.argv[1:4]
TIE = 5e-4


def load(path, tool, rename=None):
    out = {}
    if not os.path.exists(path):
        return out
    d = os.path.dirname(path)
    for line in open(path):
        r = json.loads(line)
        if r["tool"] != tool:
            continue
        r["_eval"] = os.path.join(d, r["case"], f"eval_{tool}.json")
        out[r["case"]] = r
    return out


def ok(r):
    return r is not None and not r.get("failed") and "orient_acc" in r


T = collections.OrderedDict()
T["graph"] = load(f"{NEW}/results_msa.jsonl", "pandia_graph")
T["0.1.0 vg"] = load(f"{BR}/full_v3/results.jsonl", "pandia")
mars = load(f"{BR}/full/results.jsonl", "mars")
mars.update(load(f"{BR}/mars_rerun/results.jsonl", "mars"))
T["MARS"] = mars
T["circuclust"] = load(f"{BR}/circuclust/results.jsonl", "circuclust")
T["circuclust id0.3"] = load(f"{BR}/circuclust/results.jsonl", "circuclust_id03")
T["anvi'o"] = load(f"{BR}/anvio/results.jsonl", "anvio")

H = collections.OrderedDict()
H["graph"] = load(f"{NEWH}/results_msa.jsonl", "pandia_graph")
H["circuclust"] = load(f"{BR}/heldout/results.jsonl", "circuclust")
H["circuclust id0.3"] = load(f"{BR}/heldout/results.jsonl", "circuclust_id03")
H["anvi'o"] = load(f"{BR}/heldout/results.jsonl", "anvio")

EVC = {}


def per_seq(r):
    p = r["_eval"]
    if p not in EVC:
        try:
            EVC[p] = json.load(open(p))["per_seq"]
        except (OSError, ValueError, KeyError):
            EVC[p] = None
    return EVC[p]


def group(r):
    if r["kind"] == "sim":
        return f"sim n{r['n']} d{r['depth']} {r['mode']}"
    return f"emp {r['dataset']} {r['mode']}"


def gkey(g):
    p = g.split()
    if p[0] == "sim":
        return (0, int(p[1][1:]), p[3], float(p[2][1:]))
    order = ["suina", "apes6", "animals10", "hominoidea", "mammals22", "mammalia", "eutheria", "tetrapoda",
             "haplorrhini", "sarcopterygii"]
    return (1, order.index(p[1]) if p[1] in order else 99, p[2], 0)


def f(x, nd=3):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "NA"
    return f"{x:.{nd}f}"


def mean(xs):
    xs = [x for x in xs if x is not None and not (isinstance(x, float) and math.isnan(x))]
    return sum(xs) / len(xs) if xs else None


def tables(TS, title, ref="graph"):
    cases = sorted(TS[ref], key=lambda c: (gkey(group(TS[ref][c])), c))
    groups = collections.OrderedDict()
    for c in cases:
        groups.setdefault(group(TS[ref][c]), []).append(c)
    tools = list(TS)
    print(f"\n### {title}: run time and memory ({len(cases)} cases, -t 4)\n")
    print("| tool | cases run | failed | total wall (s) | median wall (s) | max wall (s) | total CPU (s) | "
          "median peak RSS (MB) | max peak RSS (MB) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for t in tools:
        rs = [TS[t][c] for c in cases if c in TS[t]]
        if not rs:
            continue
        w = [r["wall_s"] for r in rs]
        rss = [r["max_rss_kb"] / 1024 for r in rs if r.get("max_rss_kb")]
        print(f"| {t} | {len(rs)} | {sum(not ok(r) for r in rs)} | {sum(w):.1f} | {st.median(w):.2f} | "
              f"{max(w):.1f} | {sum(r.get('cpu_s') or 0 for r in rs):.1f} | "
              f"{st.median(rss):.0f} | {max(rss):.0f} |")
    # ratios vs graph on common cases
    print(f"\nWall-time ratios on the cases both tools ran (tool / graph; >1 means the graph version is faster):\n")
    print("| tool | common cases | sum ratio | median per-case ratio |")
    print("|---|---|---|---|")
    for t in tools[1:]:
        com = [c for c in cases if c in TS[t] and c in TS[ref]]
        if not com:
            continue
        a = sum(TS[t][c]["wall_s"] for c in com)
        b = sum(TS[ref][c]["wall_s"] for c in com)
        rat = [TS[t][c]["wall_s"] / max(TS[ref][c]["wall_s"], 1e-3) for c in com]
        print(f"| {t} | {len(com)} | {a / b:.2f} | {st.median(rat):.2f} |")

    print(f"\n### {title}: orientation accuracy (mean per group; failed runs count 0)\n")
    hdr = "| group | cases | " + " | ".join(tools) + " |"
    print(hdr)
    print("|---|---|" + "---|" * len(tools))
    for g, cs in groups.items():
        row = []
        for t in tools:
            v = [(TS[t][c].get("orient_acc", 0.0) if ok(TS[t].get(c)) else 0.0) for c in cs if c in TS[t]]
            row.append(f(mean(v)) if v else "-")
        print(f"| {g} | {len(cs)} | " + " | ".join(row) + " |")
    tot = []
    for t in tools:
        v = [(TS[t][c].get("orient_acc", 0.0) if ok(TS[t].get(c)) else 0.0) for c in cases if c in TS[t]]
        tot.append(f(mean(v), 4) if v else "-")
    print("| **all** | " + str(len(cases)) + " | " + " | ".join(tot) + " |")

    simg = [g for g in groups if g.startswith("sim")]
    if simg:
        print(f"\n### {title}: start error on simulations (true-alignment columns; per-sequence mean / max "
              "over the group; correctly oriented sequences)\n")
        print(hdr)
        print("|---|---|" + "---|" * len(tools))
        allv = {t: [] for t in tools}
        for g in simg:
            cs = groups[g]
            row = []
            for t in tools:
                errs = []
                for c in cs:
                    r = TS[t].get(c)
                    if not ok(r):
                        continue
                    ps = per_seq(r)
                    if ps is None:
                        continue
                    errs += [v["start_err"] for v in ps.values() if "start_err" in v]
                allv[t] += errs
                row.append(f"{mean(errs):.1f} / {max(errs)}" if errs else "-")
            print(f"| {g} | {len(cs)} | " + " | ".join(row) + " |")
        print("| **all sim** | " + str(sum(len(groups[g]) for g in simg)) + " | " + " | ".join(
            f"{mean(allv[t]):.2f} / {max(allv[t])}" if allv[t] else "-" for t in tools) + " |")
        print("\nSP score (sum-of-pairs vs the true alignment, mean per group):\n")
        print(hdr)
        print("|---|---|" + "---|" * len(tools))
        for g in simg:
            cs = groups[g]
            print(f"| {g} | {len(cs)} | " + " | ".join(
                f(mean([TS[t][c].get('sp') for c in cs if ok(TS[t].get(c))]), 4) if any(c in TS[t] for c in cs)
                else "-" for t in tools) + " |")

    print(f"\n### {title}: weighted column entropy of the MAFFT MSA (mstatx wentropy; mean per group, lower is better)\n")
    print(hdr)
    print("|---|---|" + "---|" * len(tools))
    for g, cs in groups.items():
        row = []
        for t in tools:
            v = [TS[t][c].get("wentropy") for c in cs if ok(TS[t].get(c))]
            nf = sum(1 for c in cs if c in TS[t] and not ok(TS[t][c]))
            s = f(mean(v), 4) if v else "-"
            if nf:
                s += f" ({nf} failed)"
            row.append(s)
        print(f"| {g} | {len(cs)} | " + " | ".join(row) + " |")

    print(f"\n### {title}: per-case ranking of the graph version against each tool "
          "(orientation first, then entropy with |diff| <= 5e-4 a tie; a failed run loses)\n")
    print("| other tool | common cases | graph better | tie | graph worse |")
    print("|---|---|---|---|---|")
    for t in tools[1:]:
        w = ti = l = n = 0
        for c in cases:
            a, b = TS[ref].get(c), TS[t].get(c)
            if a is None or b is None:
                continue
            n += 1
            oa, ob = ok(a), ok(b)
            if not oa or not ob:
                if oa and not ob:
                    w += 1
                elif ob and not oa:
                    l += 1
                else:
                    ti += 1
                continue
            if a["orient_acc"] != b["orient_acc"]:
                w, l = (w + 1, l) if a["orient_acc"] > b["orient_acc"] else (w, l + 1)
                continue
            d = a["wentropy"] - b["wentropy"]
            if abs(d) <= TIE:
                ti += 1
            elif d < 0:
                w += 1
            else:
                l += 1
        print(f"| {t} | {n} | {w} | {ti} | {l} |")
    return cases


def worse(TS, cases, others, title):
    print(f"\n### {title}: cases where the graph version is worse than {', '.join(others)}\n")
    print("Criteria: lower orientation accuracy; entropy higher by more than 5e-4; on simulations, mean start "
          "error higher by more than 1 bp; or a failed run.\n")
    print("| case | vs | orient (graph / other) | entropy (graph / other) | start err mean (graph / other) | SP (graph / other) |")
    print("|---|---|---|---|---|---|")
    n = 0
    for c in cases:
        a = TS["graph"][c]
        for t in others:
            b = TS[t].get(c)
            if b is None:
                continue
            why = []
            if not ok(a) and ok(b):
                why.append("failed")
            elif ok(a) and ok(b):
                if a["orient_acc"] < b["orient_acc"]:
                    why.append("orient")
                if a["wentropy"] - b["wentropy"] > TIE:
                    why.append("entropy")
                if a.get("start_err_mean") is not None and b.get("start_err_mean") is not None and \
                        a["start_err_mean"] - b["start_err_mean"] > 1:
                    why.append("start")
            if why:
                n += 1
                print(f"| {c} | {t} | {f(a.get('orient_acc'))} / {f(b.get('orient_acc'))} | "
                      f"{f(a.get('wentropy'), 4)} / {f(b.get('wentropy'), 4)} | "
                      f"{f(a.get('start_err_mean'), 1)} / {f(b.get('start_err_mean'), 1)} | "
                      f"{f(a.get('sp'), 4)} / {f(b.get('sp'), 4)} |")
    if not n:
        print("| (none) | | | | | |")


def graph_stats(TS):
    g = [r for r in TS["graph"].values() if r.get("graph_bp")]
    print("\n### Graph size (pandia_graph)\n")
    print("| set | cases | median nodes | median bp | max bp | total bp | unplaced seqs | partial seqs | cases >1 component |")
    print("|---|---|---|---|---|---|---|---|---|")
    for name, sel in (("simulated", [r for r in g if r["kind"] == "sim"]), ("empirical", [r for r in g if r["kind"] == "emp"])):
        if not sel:
            continue
        print(f"| {name} | {len(sel)} | {st.median(r['graph_nodes'] for r in sel):.0f} | "
              f"{st.median(r['graph_bp'] for r in sel):.0f} | {max(r['graph_bp'] for r in sel)} | "
              f"{sum(r['graph_bp'] for r in sel)} | {sum(r.get('unplaced', 0) for r in sel)} | "
              f"{sum(r.get('partial', 0) for r in sel)} | {sum(1 for r in sel if r.get('components', 1) > 1)} |")


def big_cases(TS):
    print("\n### Largest empirical cases: wall time (s) / peak RSS (MB)\n")
    tools = list(TS)
    print("| case | n | " + " | ".join(tools) + " |")
    print("|---|---|" + "---|" * len(tools))
    cs = sorted((c for c, r in TS["graph"].items() if r["kind"] == "emp" and r.get("n", 0) >= 50),
                key=lambda c: TS["graph"][c]["n"])
    for c in cs:
        row = []
        for t in tools:
            r = TS[t].get(c)
            if r is None:
                row.append("-")
            else:
                s = f"{r['wall_s']:.1f} / {(r.get('max_rss_kb') or 0) / 1024:.0f}"
                if not ok(r):
                    s += " (failed)"
                row.append(s)
        print(f"| {c} | {TS['graph'][c]['n']} | " + " | ".join(row) + " |")


print("## Main benchmark (142 cases)")
cases = tables(T, "Main")
big_cases(T)
graph_stats(T)
worse(T, cases, ["0.1.0 vg"], "Main")
print("\n## Held-out simulations (80 cases)")
hc = tables(H, "Held-out")
graph_stats(H)
