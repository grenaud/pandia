"""Alignment entropy of pandia and rotate outputs on a common alphabet (empirical cases).

MstatX normalizes the weighted column entropy by 1/log(min(K, N)), where K is the number of
distinct symbols in the alignment. rotate deletes IUPAC ambiguity codes, so its alignments have
a smaller K than those of pandia, whose output keeps them; the two entropies are then not
comparable. Here every ambiguity code is replaced by N in both outputs (rotate: its output on
the masked input, see rotate_masked.py) before the MAFFT alignment and MstatX.

usage: rotate_masked_msa.py PANDIA_RUN ROTATE_RUN [--jobs 2] [--threads 4]
           [--pandia-tool pandia] [--tools pandia,rotate] [--out FILE] [--workdir DIR] [--cases REGEX]
appends to ROTATE_RUN/results_masked_msa.jsonl (default).

Default: original behavior (tool 'pandia', output PANDIA_RUN/<case>/pandia/pandia.fasta, both
tools, masked files written below ROTATE_RUN). For pandia-cpp:
  rotate_masked_msa.py bench_runs/pandia_cpp bench_runs/rotate --pandia-tool pandia_cpp \\
      --tools pandia --out OUT/results_masked_msa_pandia_cpp.jsonl --workdir OUT/masked
reads PANDIA_RUN/<case>/pandia_cpp/pandia.fasta, reads the masked reference and the masked rotate
output from ROTATE_RUN (never modified) and writes the masked pandia-cpp FASTA below --workdir.
"""
import argparse, concurrent.futures as cf, json, os, re, sys, threading
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench'))
from evaluate import evaluate  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('pandia_run'); ap.add_argument('rotate_run')
ap.add_argument('--jobs', type=int, default=2); ap.add_argument('--threads', type=int, default=4)
ap.add_argument('--pandia-tool', default='pandia',
                help='tool name; also the subdirectory PANDIA_RUN/<case>/<tool>/ holding pandia.fasta')
ap.add_argument('--tools', default='pandia,rotate', help="comma list of 'pandia' and 'rotate' to evaluate")
ap.add_argument('--out', default=None, help='output jsonl (default ROTATE_RUN/results_masked_msa.jsonl)')
ap.add_argument('--cases', default=None, help='only cases whose name matches this regular expression')
ap.add_argument('--workdir', default=None, help='where masked pandia FASTA files are written (default ROTATE_RUN)')
A = ap.parse_args()
AMB = re.compile(r'[^ACGTNacgtn\-]')
LOCK = threading.Lock()
out = A.out or os.path.join(A.rotate_run, 'results_masked_msa.jsonl')
WORK = A.workdir or A.rotate_run
TOOLS = [t for t in A.tools.split(',') if t]
assert set(TOOLS) <= {'pandia', 'rotate'}, TOOLS
os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
done = set()
if os.path.exists(out):
    done = {(json.loads(l)['case'], json.loads(l)['tool']) for l in open(out)}


def mask(src, dst):
    with open(src) as fi, open(dst, 'w') as fo:
        for line in fi:
            fo.write(line if line.startswith('>') else AMB.sub('N', line.rstrip('\n')) + '\n')


def job(case, tool):
    d = os.path.join(A.rotate_run, case)
    ref = os.path.join(d, 'man.ref.masked.fasta')
    if tool == 'pandia':
        os.makedirs(os.path.join(WORK, case), exist_ok=True)
        f = os.path.join(WORK, case, 'pandia.masked.fasta')
        mask(os.path.join(A.pandia_run, case, A.pandia_tool, 'pandia.fasta'), f)
    else:
        f = os.path.join(d, tool, 'rotated.masked.fasta')
    ev = evaluate(f, ref, None, msa=True, threads=A.threads)
    rec = {'case': case, 'tool': A.pandia_tool if tool == 'pandia' else tool}
    rec.update({k: v for k, v in ev.items() if k != 'per_seq'})
    with LOCK:
        with open(out, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
    print(case, rec['tool'], rec.get('valid'), rec.get('wentropy'), flush=True)


cases = sorted(c for c in os.listdir(A.rotate_run) if c.startswith('emp_') and (A.cases is None or re.search(A.cases, c)))
todo = [(c, t) for c in cases for t in TOOLS
        if (c, A.pandia_tool if t == 'pandia' else t) not in done
        and (t == 'rotate' or os.path.exists(os.path.join(A.pandia_run, c, A.pandia_tool, 'pandia.fasta')))]
# largest sets first
size = {c: sum(1 for l in open(os.path.join(A.rotate_run, c, 'input.fasta')) if l.startswith('>')) for c in cases}
todo.sort(key=lambda ct: -size[ct[0]])
with cf.ThreadPoolExecutor(max_workers=A.jobs) as ex:
    for f in cf.as_completed([ex.submit(job, c, t) for c, t in todo]):
        f.result()
