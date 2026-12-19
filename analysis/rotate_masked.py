"""Placement accuracy of rotate when its deletion of IUPAC ambiguity codes is factored out.

rotate (Durbin et al. 2023) silently deletes every character other than A, C, G, T, N and '-'
(e.g. the ambiguity code Y), so its output is not an exact rotation of the input and the
benchmark scores such records as invalid. To measure only where rotate puts the start and
which strand it chooses, every ambiguity code is replaced by N in both the input and the
reference, rotate is re-run on the masked input, and the output is evaluated without MSA.

usage: rotate_masked.py PLAN.json ROTATE_RUN_DIR      (appends to ROTATE_RUN_DIR/results_masked.jsonl)
"""
import json, os, re, subprocess, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench'))
from evaluate import evaluate  # noqa: E402

plan_path, run = sys.argv[1], sys.argv[2]
plan = json.load(open(plan_path))
AMB = re.compile(r'[^ACGTNacgtn\-]')


def mask(src, dst):
    with open(src) as fi, open(dst, 'w') as fo:
        for line in fi:
            fo.write(line if line.startswith('>') else AMB.sub('N', line.rstrip('\n')) + '\n')


out = os.path.join(run, 'results_masked.jsonl')
done = set()
if os.path.exists(out):
    done = {(json.loads(l)['case'], json.loads(l)['tool']) for l in open(out)}
cases = sorted(d for d in os.listdir(run) if os.path.isdir(os.path.join(run, d)) and d.startswith(('emp_', 'sim_')))
for c in cases:
    d = os.path.join(run, c)
    mi, mr = os.path.join(d, 'input.masked.fasta'), os.path.join(d, 'man.ref.masked.fasta')
    mask(os.path.join(d, 'input.fasta'), mi)
    mask(os.path.join(d, 'man.ref.fasta'), mr)
    true_aln = os.path.join(d, 'sim.true.fasta') if c.startswith('sim_') and 'shift_partial' not in c else None
    for tool, (anchor, mm) in plan['rotate_configs'].items():
        if (c, tool) in done:
            continue
        o = os.path.join(d, tool, 'rotated.masked.fasta')
        subprocess.run(['rotate', '-s', anchor, '-m', str(mm), '-o', o, mi], check=True, capture_output=True)
        rec = {'case': c, 'tool': tool, 'kept': sum(1 for l in open(o) if l.startswith('>'))}
        if os.path.getsize(o) > 0:
            ev = evaluate(o, mr, true_aln, msa=False)
            rec.update({k: v for k, v in ev.items() if k != 'per_seq'})
        else:
            rec.update({'n': sum(1 for l in open(mr) if l.startswith('>')), 'valid': 0.0, 'orient_acc': 0.0})
        with open(out, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
        print(c, tool, rec.get('kept'), rec.get('valid'), rec.get('orient_acc'), rec.get('start_within10'), flush=True)
