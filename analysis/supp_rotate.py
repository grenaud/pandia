"""Supplementary comparison of pandia with rotate (Durbin, De Sanctis and Blumer 2023).

rotate rotates every record to start at a user-supplied anchor string (here the 21-bp
mammalian mitochondrial anchor of the rotate paper, with up to 4 or 0 mismatches) and drops
records without exactly one anchor hit. Dropped records count as failures in every
per-sequence rate (the denominator is always the number of input records).

Inputs
  PANDIA_RUN/results.jsonl                  pandia (bench/run_benchmark.py)
  ROTATE_RUN/results.jsonl                  rotate on the benchmark input (strict evaluation)
  ROTATE_RUN/results_masked.jsonl           rotate with ambiguity codes masked (rotate_masked.py)
  ROTATE_RUN/results_masked_msa.jsonl       entropies on a common alphabet (rotate_masked_msa.py)

usage: supp_rotate.py [--pandia-run DIR] [--rotate-run DIR] [--out PREFIX]
                      [--pandia-tool NAME] [--pandia-msa FILE] [--wall-digits N]
Defaults reproduce the original comparison with the Python/vg implementation (tool 'pandia' in
bench_runs/full_v3). For pandia-cpp use
  --pandia-run bench_runs/pandia_cpp --pandia-tool pandia_cpp --pandia-msa OUTDIR/results_masked_msa_pandia_cpp.jsonl
(--pandia-msa: entropies of the masked pandia MSAs written by rotate_masked_msa.py --tools pandia;
default ROTATE_RUN/results_masked_msa.jsonl, where the tool is stored as 'pandia').
writes PREFIX_tableS1.tex, PREFIX_tableS2.tex (LaTeX rows) and prints the numbers used in the text.
"""
import argparse, collections, json, os, statistics as st

ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
ap.add_argument('--pandia-run', default='bench_runs/full_v3')
ap.add_argument('--rotate-run', default='bench_runs/rotate')
ap.add_argument('--out', default='bench_runs/rotate/supp_rotate')
ap.add_argument('--pandia-tool', default='pandia', help="tool name in PANDIA_RUN/results.jsonl")
ap.add_argument('--pandia-msa', default=None,
                help='jsonl with masked-alphabet entropies of the pandia outputs '
                     '(default ROTATE_RUN/results_masked_msa.jsonl)')
ap.add_argument('--wall-digits', type=int, default=0, help='decimals of the pandia wall time in Table S2')
A = ap.parse_args()
ROT = ('rotate', 'rotate_m0')
DS_LAB = {'apes6': 'Apes6', 'suina': 'Suina', 'animals10': 'Animals10', 'hominoidea': 'Hominoidea',
          'mammals22': 'Mammals22', 'mammalia': 'Mammalia', 'eutheria': 'Eutheria', 'tetrapoda': 'Tetrapoda',
          'haplorrhini': 'Haplorrhini', 'sarcopterygii': 'Sarcopterygii'}
# mode labels and order of the empirical sets as in the manuscript (Tables S1, S2)
MODE_LAB = {'shift': 'R', 'shift_rc': 'R+RC', 'shift_partial': 'R+PI'}
EMP_ORDER = ['suina', 'apes6', 'animals10', 'hominoidea', 'mammals22', 'mammalia', 'eutheria', 'tetrapoda',
             'haplorrhini', 'sarcopterygii']


def emp_rank(ds):
    return EMP_ORDER.index(ds) if ds in EMP_ORDER else len(EMP_ORDER)


def load(path, tool=None):
    out = collections.defaultdict(dict)
    if not os.path.exists(path):
        return out
    for line in open(path):
        r = json.loads(line)
        out[r['tool']][r['case']] = r
    return out


P = load(os.path.join(A.pandia_run, 'results.jsonl'))[A.pandia_tool]
S = load(os.path.join(A.rotate_run, 'results.jsonl'))            # strict
M = load(os.path.join(A.rotate_run, 'results_masked.jsonl'))     # masked placement
E = load(os.path.join(A.rotate_run, 'results_masked_msa.jsonl'))  # masked entropy (rotate)
# masked entropy (pandia); stored under tool name 'pandia' in the rotate run, under the tool name otherwise
EP = load(A.pandia_msa or os.path.join(A.rotate_run, 'results_masked_msa.jsonl'))[A.pandia_tool]
cases = sorted(c for c in P if all(c in M[t] and c in S[t] for t in ROT))


def mean(xs):
    xs = [x for x in xs if x is not None]
    return st.mean(xs) if xs else None


def pct(x, nd=1):
    return '--' if x is None else f'{100 * x:.{nd}f}'


def kept(t, c):
    return M[t][c]['kept'] / P[c]['n']


def orient(t, c):
    return P[c]['orient_acc'] if t == 'pandia' else (M[t][c].get('orient_acc') or 0.0)


def start10(t, c):
    return P[c].get('start_within10') if t == 'pandia' else (M[t][c].get('start_within10') or 0.0)


# ---- Table S1: placement, per divergence (simulated) and per empirical set
G = collections.defaultdict(list)
for c in cases:
    r = P[c]
    G[('sim', r['depth']) if r['kind'] == 'sim' else ('emp', r['dataset'])].append(c)
order = sorted(G, key=lambda k: (k[0] != 'sim', k[1] if k[0] == 'sim' else emp_rank(k[1]), str(k[1])))
lines = []
for g in order:
    cs = G[g]
    sim = g[0] == 'sim'
    ns = sorted({P[c]['n'] for c in cs})
    lab = f'Simulated, depth {g[1]}' if sim else DS_LAB.get(g[1], g[1])
    cells = [lab, str(len(cs)), ('--'.join(map(str, (ns[0], ns[-1]))) if len(ns) > 1 else str(ns[0]))]
    cells += [pct(mean(kept(t, c) for c in cs)) for t in ROT]
    cells += [pct(mean(orient(t, c) for c in cs)) for t in ('pandia',) + ROT]
    cells += [pct(mean(start10(t, c) for c in cs)) if sim else '--' for t in ('pandia',) + ROT]
    lines.append(' & '.join(cells) + ' \\\\')
    if sim and g == [k for k in order if k[0] == 'sim'][-1]:
        lines.append('\\midrule')
open(A.out + '_tableS1.tex', 'w').write('\n'.join(lines) + '\n')

# ---- Table S2: entropy on a common alphabet, empirical sets, per set and mode
G2 = collections.defaultdict(list)
for c in cases:
    if P[c]['kind'] == 'emp':
        G2[(P[c]['dataset'], P[c]['mode'])].append(c)
lines2 = []
for g in sorted(G2, key=lambda k: (emp_rank(k[0]), k[0], list(MODE_LAB).index(k[1]))):
    cs = G2[g]
    ep = mean(EP.get(c, {}).get('wentropy') for c in cs)
    er = mean(E['rotate'].get(c, {}).get('wentropy') for c in cs)
    wp = mean(P[c]['wall_s'] for c in cs)
    wr = mean(S['rotate'][c]['wall_s'] for c in cs)
    f = lambda x: '--' if x is None else f'{x:.4f}'
    lines2.append(' & '.join([DS_LAB.get(g[0], g[0]), MODE_LAB[g[1]], str(len(cs)), str(P[cs[0]]['n']),
                              f(ep), f(er), f'{wp:.{A.wall_digits}f}', f'{wr:.1f}']) + ' \\\\')
open(A.out + '_tableS2.tex', 'w').write('\n'.join(lines2) + '\n')

# ---- numbers quoted in the text
emp = [c for c in cases if P[c]['kind'] == 'emp']
sim = [c for c in cases if P[c]['kind'] == 'sim']
print(len(cases), 'cases;', len(sim), 'simulated,', len(emp), 'empirical')
for t in ROT:
    print(t, 'emp: mean kept %s, mean orient (masked) %s, mean orient (strict) %s, cases all correct (masked) %d/%d'
          % (pct(mean(kept(t, c) for c in emp), 2), pct(mean(orient(t, c) for c in emp), 2),
             pct(mean(S[t][c].get('orient_acc') or 0.0 for c in emp), 2),
             sum(orient(t, c) == 1.0 for c in emp), len(emp)))
    print(t, 'sim: mean kept %s; cases with every genome kept %d/%d; kept genomes placed within 10 columns: %s'
          % (pct(mean(kept(t, c) for c in sim)), sum(kept(t, c) == 1.0 for c in sim), len(sim),
             all(abs((M[t][c].get('start_within10') or 0.0) - kept(t, c)) < 1e-9 for c in sim)))
print('pandia: emp orient %s, sim orient %s, sim start10 %s' % (
    pct(mean(orient('pandia', c) for c in emp)), pct(mean(orient('pandia', c) for c in sim)),
    pct(mean(start10('pandia', c) for c in sim))))
print('wall: rotate max %.2f s per case, total %.1f s; %s total %.2f h' % (
    max(S['rotate'][c]['wall_s'] for c in cases), sum(S['rotate'][c]['wall_s'] for c in cases), A.pandia_tool,
    sum(P[c]['wall_s'] for c in cases) / 3600))
both = [c for c in emp if c in EP and c in E['rotate']]
if both:
    d = [E['rotate'][c]['wentropy'] - EP[c]['wentropy'] for c in both]
    print('entropy (common alphabet), %d empirical cases: rotate - pandia median %.5f, range %.5f to %.5f; '
          'rotate kept all genomes in %d of them' % (len(both), st.median(d), min(d), max(d),
                                                       sum(kept('rotate', c) == 1.0 for c in both)))
