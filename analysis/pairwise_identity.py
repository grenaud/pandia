"""Mean pairwise identity of simulated genomes per tree depth, from the true alignments.

usage: pairwise_identity.py [--run DIR]   (writes a TSV table to stdout)
"""
import argparse, glob, os, re, itertools, collections, statistics as st
import numpy as np
ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
ap.add_argument('--run', default='bench_runs/full',
                help='run_benchmark.py output directory with the simulated cases (default: %(default)s)')
B = ap.parse_args().run.rstrip('/')
def read(p):
    s, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith('>'): n = l[1:].split()[0]; s[n] = []
        elif n: s[n].append(l.upper())
    return {k: ''.join(v) for k, v in s.items()}
res = collections.defaultdict(list)
for d in sorted(glob.glob(B + '/sim_n*_d*_r*')):
    m = re.search(r'sim_n(\d+)_d([\d.]+)_(shift|shift_rc)_r(\d+)', d)
    if not m or m.group(3) != 'shift': continue          # the true alignment is the same for both modes
    a = read(os.path.join(d, 'sim.true.fasta'))
    X = np.array([np.frombuffer(v.encode(), dtype='S1') for v in a.values()])
    ids = []
    for i, j in itertools.combinations(range(len(X)), 2):
        both = (X[i] != b'-') & (X[j] != b'-')
        ids.append(float((X[i][both] == X[j][both]).mean()))
    res[(int(m.group(1)), float(m.group(2)))].append(st.mean(ids))
print('n\tdepth\treps\tmean_pairwise_identity\tmin_rep\tmax_rep')
for k in sorted(res):
    v = res[k]; print(f'{k[0]}\t{k[1]}\t{len(v)}\t{st.mean(v):.4f}\t{min(v):.4f}\t{max(v):.4f}')
