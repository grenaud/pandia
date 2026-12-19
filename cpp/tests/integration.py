"""Integration benchmark: run pandia-cpp on benchmark cases, score the outputs with
bench/evaluate.py and compare them with Python Pandia's results on the same cases.

usage: python -I integration.py --workdir DIR [--tag TAG] [--rerun] [case ...]
  (default cases: the list used for tests/integration_results.md)
Per case: pandia-cpp -t 4 under /usr/bin/time -v (wall time, peak RSS), evaluate() against
man.ref.fasta (+ sim.true.fasta for simulated, non-partial cases), per-sequence strand and
start compared with <case>/pandia/pandia.fasta, distances/order/tree compared byte for byte
with Python's files. Prints one tab-separated line per case and writes DIR/TAG/summary.json.
Environment: KEEP=1 keeps the output FASTA files (deleted after scoring otherwise)."""
import json, os, re, subprocess, sys, time
_REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
sys.path.insert(0, os.path.join(_REPO, 'src'))
sys.path.insert(0, os.path.join(_REPO, 'bench'))
from evaluate import evaluate

B = os.environ.get('PANDIA_BENCH_RUNS', os.path.join(_REPO, '..', 'bench_runs', 'full_v3'))  # Python Pandia benchmark outputs
BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bin', 'pandia-cpp')
CASES = (['sim_n10_d0.3_shift_r%d' % i for i in range(5)] + ['sim_n10_d0.3_shift_rc_r%d' % i for i in range(5)] +
         ['sim_n10_d0.4_shift_r%d' % i for i in range(5)] + ['sim_n10_d0.4_shift_rc_r%d' % i for i in range(5)] +
         ['sim_n50_d0.1_shift_rc_r0', 'sim_n25_d0.3_shift_r1', 'emp_apes6_shift_rc_r0', 'emp_mammals22_shift_rc_r0',
          'emp_suina_shift_partial_r1', 'emp_suina_shift_partial_r3', 'emp_animals10_shift_rc_r0',
          'emp_mammalia_shift_r0', 'emp_tetrapoda_shift_r0', 'emp_sarcopterygii_shift_r0',
          'emp_sarcopterygii_shift_rc_r0'])
args = sys.argv[1:]
tag = 'cur'
if '--tag' in args:
    i = args.index('--tag'); tag = args[i + 1]; del args[i:i + 2]
if '--workdir' not in args:
    sys.exit(__doc__)
i = args.index('--workdir'); W = args[i + 1]; del args[i:i + 2]
rerun = '--rerun' in args
args = [a for a in args if a != '--rerun']
cases = args or CASES
py = {}
for l in open(os.path.join(B, 'results.jsonl')):
    r = json.loads(l)
    if r['tool'] == 'pandia':
        py[r['case']] = r

def circ(a, b, L):
    d = abs(a - b) % L
    return min(d, L - d)

rows = []
for c in cases:
    d = os.path.join(B, c)
    od = os.path.join(W, tag, c); os.makedirs(od, exist_ok=True)
    o = os.path.join(od, 'out')
    if rerun or not os.path.exists(o + '.fasta'):
        cmd = ['nice', '/usr/bin/time', '-v', BIN, '-i', os.path.join(d, 'input.fasta'), '-o', o, '-t', '4']
        t = time.time()
        p = subprocess.run(cmd, stderr=subprocess.PIPE, text=True)
        wall = time.time() - t
        open(o + '.log', 'w').write(p.stderr)
        if p.returncode not in (0, 2):
            print(c, 'FAILED', p.returncode, p.stderr[-800:], flush=True); continue
    log = open(o + '.log').read()
    rss = int(re.search(r'Maximum resident set size \(kbytes\): (\d+)', log).group(1))
    m = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)', log).group(1).split(':')
    wall = sum(float(a) * 60 ** i for i, a in enumerate(reversed(m)))
    ta = os.path.join(d, 'sim.true.fasta')
    ta = ta if (os.path.exists(ta) and 'partial' not in c) else None
    ec = evaluate(o + '.fasta', os.path.join(d, 'man.ref.fasta'), ta)
    epf = os.path.join(d, 'eval_pandia.json')
    ep = json.load(open(epf)) if os.path.exists(epf) else evaluate(os.path.join(d, 'pandia', 'pandia.fasta'), os.path.join(d, 'man.ref.fasta'), ta)
    if ta and 'start_within10' not in ep:
        ep = evaluate(os.path.join(d, 'pandia', 'pandia.fasta'), os.path.join(d, 'man.ref.fasta'), ta)
    from pandia.seqio import read_fasta
    L = {r.name: len(r.seq) for r in read_fasta(os.path.join(d, 'man.ref.fasta'))}
    nsame = 0; diffs = {}
    for n, rc in ec['per_seq'].items():
        rp = ep['per_seq'][n]
        if rc.get('valid') and rp.get('valid') and rc['strand'] == rp['strand']:
            nsame += 1
            diffs[n] = circ(rc['start'], rp['start'], L[n])
    dv = sorted(diffs.values())
    same_files = all(open(o + suf).read() == open(os.path.join(d, 'pandia', 'pandia' + suf)).read()
                     for suf in ('.distances.tsv', '.order.txt', '.tree.nwk'))
    P = py.get(c, {})
    row = dict(case=c, n=ec['n'], valid=ec['valid'], orient=ec.get('orient_acc'), py_orient=P.get('orient_acc'),
               w10=ec.get('start_within10'), py_w10=P.get('start_within10'),
               err=ec.get('start_err_mean'), py_err=P.get('start_err_mean'),
               strand_eq=nsame / ec['n'], cut_le10=sum(x <= 10 for x in dv) / ec['n'],
               cut_max=dv[-1] if dv else None, files_eq=same_files,
               wall=wall, py_wall=P.get('wall_s'), rss_mb=rss / 1024, py_rss_mb=(P.get('max_rss_kb') or 0) / 1024,
               diffs={k: v for k, v in diffs.items() if v > 10}, ec=ec)
    rows.append(row)
    if os.environ.get('KEEP') != '1':
        for suf in ('.fasta', '.distances.tsv', '.maps.tsv'):
            if os.path.exists(o + suf): os.remove(o + suf)
    f = lambda v: '-' if v is None else (f'{v:.3f}' if isinstance(v, float) else str(v))
    print('\t'.join(f(row[k]) for k in list(row)[:-2]), flush=True)
json.dump(rows, open(os.path.join(W, tag, 'summary.json'), 'w'), indent=1)
