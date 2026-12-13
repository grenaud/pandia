"""Summarize pandia (final code, bench_runs/full_v3) vs MARS (bench_runs/full) and the input baseline.

usage: summarize.py [--pandia-run DIR] [--mars-run DIR] [--mars-rerun DIR]   (writes a TSV table and verdicts to stdout)
"""
import argparse, json, collections, os, statistics as st, sys
ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
ap.add_argument('--pandia-run', default='bench_runs/full_v3',
                help='run_benchmark.py output directory with the pandia results (default: %(default)s)')
ap.add_argument('--mars-run', default='bench_runs/full',
                help='run_benchmark.py output directory with the MARS and raw-input results (default: %(default)s)')
ap.add_argument('--mars-rerun', default='bench_runs/mars_rerun',
                help='MARS runs repeated alone; they replace the same cases from --mars-run; ignored if absent '
                     '(default: %(default)s)')
A = ap.parse_args()
def load(p, tool):
    out = {}
    for l in open(p):
        r = json.loads(l)
        if r['tool'] == tool: out[r['case']] = r
    return out
P = load(os.path.join(A.pandia_run, 'results.jsonl'), 'pandia'); M = load(os.path.join(A.mars_run, 'results.jsonl'), 'mars')
I = load(os.path.join(A.mars_run, 'results.jsonl'), 'input')
if os.path.exists(os.path.join(A.mars_rerun, 'results.jsonl')):
    M.update(load(os.path.join(A.mars_rerun, 'results.jsonl'), 'mars'))
def group(r):
    if r['kind'] == 'sim': return f"sim n{r['n']} d{r['depth']} {r['mode']}"
    return f"emp {r['dataset']} {r['mode']}"
G = collections.defaultdict(list)
for c in sorted(set(P) & set(M)): G[group(P[c])].append(c)
def mean(xs):
    xs = [x for x in xs if x is not None]
    return st.mean(xs) if xs else None
def f(x, nd=3):
    return 'NA' if x is None else (f'{x:.{nd}f}')
hdr = ['group', 'reps', 'orient P', 'orient M', 'serr P', 'serr M', 'SP P', 'SP M', 'SP in', 'went P', 'went M',
       'went in', 'wall P', 'wall M', 'x', 'RSS P MB', 'RSS M MB', 'fail P', 'fail M']
rows = []
for g, cs in G.items():
    p = [P[c] for c in cs]; m = [M[c] for c in cs]; i = [I.get(c, {}) for c in cs]
    wp, wm = mean([r['wall_s'] for r in p]), mean([r['wall_s'] for r in m])
    rows.append([g, len(cs), f(mean([r.get('orient_acc') for r in p])), f(mean([r.get('orient_acc') for r in m])),
                 f(mean([r.get('start_err_mean') for r in p]), 1), f(mean([r.get('start_err_mean') for r in m]), 1),
                 f(mean([r.get('sp') for r in p]), 4), f(mean([r.get('sp') for r in m]), 4), f(mean([r.get('sp') for r in i]), 4),
                 f(mean([r.get('wentropy') for r in p]), 4), f(mean([r.get('wentropy') for r in m]), 4), f(mean([r.get('wentropy') for r in i]), 4),
                 f(wp, 0), f(wm, 0), f(wm / wp, 1),
                 f(mean([(r.get('max_rss_kb') or 0) / 1024 for r in p]), 0), f(mean([(r.get('max_rss_kb') or 0) / 1024 for r in m]), 0),
                 sum(1 for r in p if r.get('failed') or r.get('rc') not in (0, 2)), sum(1 for r in m if r.get('failed') or r.get('rc') != 0)])
out = sys.stdout
out.write('\t'.join(hdr) + '\n')
for r in rows: out.write('\t'.join(map(str, r)) + '\n')
# per-case verdict
win = collections.Counter(); lost = []
for c in set(P) & set(M):
    p, m = P[c], M[c]
    po, mo = p.get('orient_acc') or 0, m.get('orient_acc') or 0
    a, b = p.get('wentropy'), m.get('wentropy')
    if po != mo: w = 'pandia' if po > mo else 'mars'
    elif a is None or b is None: w = 'na'
    else: w = 'pandia' if b - a > 5e-4 else 'mars' if a - b > 5e-4 else 'tie'
    win[w] += 1
    if w == 'mars': lost.append(c)
sp = [M[c]['wall_s'] / P[c]['wall_s'] for c in set(P) & set(M)]
print('\nverdicts (orientation, then wentropy +-5e-4):', dict(win), 'MARS wins:', lost)
print('speedup median %.1f, range %.1f-%.1f; total wall pandia %.1f h, MARS %.1f h' % (
    st.median(sp), min(sp), max(sp), sum(P[c]['wall_s'] for c in P) / 3600, sum(M[c]['wall_s'] for c in M) / 3600))
sims = [c for c in set(P) & set(M) if P[c]['kind'] == 'sim' and P[c].get('sp') is not None and M[c].get('sp') is not None]
print('sim SP: pandia >= MARS in %d/%d; mean diff %.5f' % (sum(P[c]['sp'] >= M[c]['sp'] - 1e-9 for c in sims), len(sims),
      st.mean(P[c]['sp'] - M[c]['sp'] for c in sims)))
