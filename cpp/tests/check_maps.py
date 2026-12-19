"""Check pandia-cpp coordinate maps against the true alignment of a simulated benchmark case.
Run pandia-cpp with PANDIA_DUMP_MAPS=1 (writes OUT_PREFIX.maps.tsv), then
usage: python -I check_maps.py CASE_DIR OUT_PREFIX [col_lo col_hi]
Per member: fraction of positions mapped, fraction of mapped positions whose founder coordinate
is in the same true-alignment column, and the errors inside a column window."""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')), 'src'))
from pandia.seqio import read_fasta
from pandia.graph import locate, path_to_input
d, o = sys.argv[1], sys.argv[2]
refs = {r.name: r.seq for r in read_fasta(d + '/man.ref.fasta')}
tcols = {}
for r in read_fasta(d + '/sim.true.fasta'):
    s = np.frombuffer(r.seq.encode(), dtype=np.uint8)
    tcols[r.name] = np.nonzero(s != ord('-'))[0]
fr = {}
for l in open(o + '.maps.tsv'):
    name, comp, st, rot, rels, seq, coord = l.rstrip('\n').split('\t')
    coord = np.array([int(x) for x in coord.split(',')])
    ls, rr = locate(seq, refs[name])
    L = len(seq)
    col = np.array([tcols[name][path_to_input(p, ls, rr, L)] for p in range(L)])
    fr[name] = dict(comp=int(comp), rels=rels, coord=coord, col=col, seq=seq)
founder = [n for n, f in fr.items() if f['comp'] == 0][0]
fcol = fr[founder]['col']   # founder coordinate -> true column
lo, hi = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (None, None)
for n, f in fr.items():
    m = f['coord'] >= 0
    ok = fcol[f['coord'][m]] == f['col'][m]
    s = f'{n:8s} rels={f["rels"]:30s} mapped={m.mean():.4f} correct={ok.mean():.4f} wrong={int((~ok).sum())}'
    if lo is not None:
        sel = m & (f['col'] >= lo) & (f['col'] < hi)
        okw = fcol[f['coord'][sel]] == f['col'][sel]
        s += f' | window: mapped {int(sel.sum())} wrong {int((~okw).sum())}'
        bad = np.nonzero(sel)[0][~okw]
        if len(bad):
            s += ' e.g. col %d -> %d' % (f['col'][bad[0]], fcol[f['coord'][bad[0]]])
    print(s)
