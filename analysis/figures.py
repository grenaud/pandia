"""Manuscript figures from the benchmark results.

Pandia: bench_runs/full_v3 (final code); MARS and the raw-input baseline: bench_runs/full, with the
MARS cases of bench_runs/mars_rerun (repeated alone) replacing the same cases. Writes
OUTDIR/fig_sim.{pdf,png}, fig_emp.{pdf,png} and, if the scaling run exists, fig_scaling.{pdf,png}
(MARS from bench_runs/scaling, Pandia from bench_runs/scaling_v3 if present).

usage: figures.py [--pandia-run DIR] [--mars-run DIR] [--mars-rerun DIR] [--scaling-run DIR]
                  [--scaling-pandia-run DIR] [-o OUTDIR]
"""
import argparse, json, os, collections, statistics as st
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "figures"           # set from the command line in main
SCALING = "bench_runs/scaling"
SCALING_PANDIA = "bench_runs/scaling_v3"
R = {}

# reference palette: categorical slots 1-2; the raw input is a neutral reference, not a series
COL = {"pandia": "#257de0", "mars": "#f47230", "input": "#9c9c9c"}
LAB = {"pandia": "Pandia", "mars": "MARS", "input": "raw input"}
MARK = {"pandia": "o", "mars": "s", "input": "^"}
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.size": 8, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT, "xtick.color": TEXT2,
    "ytick.color": TEXT2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "legend.frameon": False, "lines.linewidth": 2, "lines.markersize": 5, "pdf.fonttype": 42,
})


def load(path, tool):
    out = {}
    for line in open(path):
        r = json.loads(line)
        if r["tool"] == tool:
            out[r["case"]] = r
    return out


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def fig_sim(n=10):
    """Orientation accuracy and SP vs tree depth; columns = rotation only / rotation + reverse complement."""
    modes = [("shift", "rotated"), ("shift_rc", "rotated + reverse-complemented")]
    metrics = [("orient_acc", "orientation accuracy"), ("sp", "SP score vs true alignment")]
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 4.6), sharex=True, sharey="row")
    for ci, (mode, mtitle) in enumerate(modes):
        for ri, (key, ylab) in enumerate(metrics):
            ax = axes[ri][ci]
            for tool in ("input", "mars", "pandia"):
                if key == "orient_acc" and tool == "input":
                    continue
                by = collections.defaultdict(list)
                for r in R[tool].values():
                    if r["kind"] == "sim" and r["n"] == n and r["mode"] == mode and r.get(key) is not None:
                        by[r["depth"]].append(r[key])
                xs = sorted(by)
                hollow = tool == "mars"
                ax.plot(xs, [st.mean(by[x]) for x in xs], color=COL[tool], marker=MARK[tool],
                        label=LAB[tool], zorder=3 if tool == "pandia" else 2,
                        linewidth=3.5 if hollow else 2, markersize=8 if hollow else 5,
                        markerfacecolor="white" if hollow else COL[tool],
                        markeredgecolor=COL[tool] if hollow else "white", markeredgewidth=1.5 if hollow else 1)
                for x in xs:   # replicates, faint
                    ax.scatter([x] * len(by[x]), by[x], s=6, color=COL[tool], alpha=0.35, linewidths=0)
            if ri == 0:
                ax.set_title(mtitle, color=TEXT, fontsize=8.5)
                ax.set_ylim(0, 1.05)
            else:
                ax.set_xlabel("tree depth (substitutions / site, root to tip)")
            if ci == 0:
                ax.set_ylabel(ylab)
    h, l = axes[1][1].get_legend_handles_labels()
    order = [l.index(x) for x in ("Pandia", "MARS", "raw input")]
    fig.legend([h[i] for i in order], [l[i] for i in order], loc="upper center", ncol=3,
               bbox_to_anchor=(0.5, 0.955))
    fig.suptitle(f"Simulated mitogenomes (n = {n}, 5 replicates per point; faint dots = replicates)",
                 color=TEXT, fontsize=9)
    fig.text(0.5, -0.01, "Rotated-only panels: MARS and Pandia coincide (the wide orange line lies under the blue one).",
             ha="center", color=TEXT2, fontsize=7)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, "fig_sim")


EMP_ORDER = ["apes6", "suina", "hominoidea", "animals10", "mammals22", "haplorrhini", "eutheria",
             "mammalia", "tetrapoda", "sarcopterygii"]
MODE_LAB = {"shift": "rotated", "shift_rc": "rotated + RC", "shift_partial": "partial inversion"}


def fig_emp():
    """Weighted MSA column entropy of the output (lower = better), per empirical dataset and mode."""
    rows = []
    for ds in EMP_ORDER:
        for mode in ("shift", "shift_rc", "shift_partial"):
            vals = {}
            for tool in ("pandia", "mars", "input"):
                v = [r["wentropy"] for r in R[tool].values() if r["kind"] == "emp" and r["dataset"] == ds
                     and r["mode"] == mode and r.get("wentropy") is not None]
                if v:
                    vals[tool] = st.mean(v)
            if "pandia" in vals and "mars" in vals:
                n = next(r["n"] or 0 for r in R["pandia"].values() if r["kind"] == "emp" and r["dataset"] == ds)
                rows.append((f"{ds} - {MODE_LAB[mode]}", vals))
    fig, ax = plt.subplots(figsize=(6.0, 0.28 * len(rows) + 0.9))
    for yi, (lab, vals) in enumerate(rows):
        y = len(rows) - 1 - yi
        lo, hi = min(vals.values()), max(vals.values())
        ax.plot([lo, hi], [y, y], color=GRID, linewidth=1.2, zorder=1)
        for tool in ("input", "mars", "pandia"):
            if tool in vals:
                hollow = tool == "mars"
                ax.scatter(vals[tool], y, marker=MARK[tool], s=70 if hollow else 30, zorder=4 if tool == "pandia" else 3,
                           facecolors="none" if hollow else COL[tool], edgecolors=COL[tool] if hollow else "white",
                           linewidths=1.5 if hollow else 1, label=LAB[tool] if yi == 0 else None)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([lab for lab, _ in reversed(rows)])
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("weighted column entropy of the MAFFT alignment (lower is better)")
    h, l = ax.get_legend_handles_labels()
    order = [l.index(x) for x in ("Pandia", "MARS", "raw input")]
    ax.legend([h[i] for i in order], [l[i] for i in order], loc="lower center", ncol=3,
              bbox_to_anchor=(0.5, 1.0))
    ax.set_title("Empirical mitogenome sets (mean of replicates; a dot inside a square = tie)",
                 color=TEXT, fontsize=9, pad=22)
    fig.tight_layout()
    save(fig, "fig_emp")


def fig_scaling():
    path = os.path.join(SCALING, "results.jsonl")
    if not os.path.exists(path):
        return False
    S = {t: load(path, t) for t in ("pandia", "mars")}
    path_p = os.path.join(SCALING_PANDIA, "results.jsonl")
    if os.path.exists(path_p):
        S["pandia"] = load(path_p, "pandia")
    if not all(S.values()):
        return False
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.6))
    for tool in ("mars", "pandia"):
        rs = sorted((r for r in S[tool].values() if r.get("rc") in (0, 2)), key=lambda r: r["n"])
        ns = [r["n"] for r in rs]
        axes[0].plot(ns, [r["wall_s"] / 60 for r in rs], color=COL[tool], marker=MARK[tool], label=LAB[tool],
                     markeredgecolor="white", markeredgewidth=1)
        axes[1].plot(ns, [(r.get("max_rss_kb") or 0) / 1024 ** 2 for r in rs], color=COL[tool],
                     marker=MARK[tool], label=LAB[tool], markeredgecolor="white", markeredgewidth=1)
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    nticks = sorted({r["n"] for r in S["pandia"].values()})
    for ax in axes:
        ax.set_xscale("log", base=2)
        ax.xaxis.set_major_locator(FixedLocator(nticks))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_xlabel("number of genomes")
    axes[0].set_yscale("log")
    axes[0].yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axes[1].set_ylim(bottom=0)
    axes[0].set_ylabel("wall time (min, 4 threads)")
    axes[1].set_ylabel("peak memory (GB)")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    save(fig, "fig_scaling")
    return True


def main():
    global OUT, SCALING, SCALING_PANDIA
    ap = argparse.ArgumentParser(description="Benchmark figures (PDF and PNG).")
    ap.add_argument("--pandia-run", default="bench_runs/full_v3",
                    help="run_benchmark.py output directory with the pandia results (default: %(default)s)")
    ap.add_argument("--mars-run", default="bench_runs/full",
                    help="run_benchmark.py output directory with the MARS and raw-input results "
                         "(default: %(default)s)")
    ap.add_argument("--mars-rerun", default="bench_runs/mars_rerun",
                    help="MARS runs repeated alone; they replace the same cases from --mars-run; ignored "
                         "if absent (default: %(default)s)")
    ap.add_argument("--scaling-run", default="bench_runs/scaling",
                    help="run_benchmark.py output directory of the scaling plan; skipped if absent "
                         "(default: %(default)s)")
    ap.add_argument("--scaling-pandia-run", default="bench_runs/scaling_v3",
                    help="Pandia-only rerun of the scaling plan; replaces the Pandia results of "
                         "--scaling-run; ignored if absent (default: %(default)s)")
    ap.add_argument("-o", "--outdir", default="figures", help="output directory (default: %(default)s)")
    a = ap.parse_args()
    OUT, SCALING, SCALING_PANDIA = a.outdir, a.scaling_run, a.scaling_pandia_run
    os.makedirs(OUT, exist_ok=True)
    R.update({"pandia": load(os.path.join(a.pandia_run, "results.jsonl"), "pandia"),
              "mars": load(os.path.join(a.mars_run, "results.jsonl"), "mars"),
              "input": load(os.path.join(a.mars_run, "results.jsonl"), "input")})
    if os.path.exists(os.path.join(a.mars_rerun, "results.jsonl")):
        R["mars"].update(load(os.path.join(a.mars_rerun, "results.jsonl"), "mars"))
    fig_sim()
    fig_emp()
    print("scaling figure:", fig_scaling())
    print("written to", OUT)


if __name__ == "__main__":
    main()
