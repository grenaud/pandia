"""panthous pipeline: k-mer distances -> NJ order -> progressive vg graph -> rotate/flip."""
from __future__ import annotations

import json
import logging
import os
import shutil
import tempfile
import time
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

from . import __version__
from .gam import AlnSummary, aligned_pairs, summarize
from .graph import Graph, PathIndex, input_to_path, locate, parse_gfa, path_to_input, project
from .graph import relative_strand as graph_relative_strand
from .kmers import KmerProfile, auto_k, conserved_origin, distance_matrix, frame_offset
from .kmers import relative_strand as kmer_strand
from .seqio import Record, read_fasta, revcomp, rotate, vg_safe, write_fasta
from .tree import ladder_order
from .vg import VG, VGError

log = logging.getLogger("panthous")


@dataclass
class Options:
    threads: int = 1
    vg: Optional[str] = None
    k: Optional[int] = None              # k-mer size for distances (None = automatic)
    sketch: Optional[int] = None         # bottom-s sketch size (None = automatic)
    ladder: str = "branch"               # branch | height | mean
    order: str = "tree"                  # tree | input
    start: str = "seed"                  # seed | anchor | ref:<name> | motif:<fasta>
    min_k: int = 19                      # giraffe minimizer k
    min_w: int = 5                       # giraffe minimizer window
    retry_k: Tuple[int, int] = (15, 3)   # minimizer (k, w) for a retry when alignment is poor
    preset: str = "r10"                  # giraffe parameter preset
    prerotate: str = "auto"              # auto | always | never
    clip_frac: float = 0.005             # second pass if soft-clipped > max(clip_bp, clip_frac*len)
    clip_bp: int = 50
    min_identity: float = 0.5
    keep_work: bool = False
    conserved_origin: bool = True        # put the graph's circular junction in a conserved region
    snap: bool = True                    # move the start to the nearest node shared by all sequences
    output_order: str = "input"          # input | tree
    workdir: Optional[str] = None


@dataclass
class SeqResult:
    name: str
    index: int
    order: int = -1
    length: int = 0
    placed: bool = False
    strand: str = "+"        # '-' = output is the reverse complement of the input
    cut: int = 0             # 0-based input coordinate of the output's first base
    identity: float = float("nan")
    aligned_frac: float = float("nan")
    passes: int = 0
    min_k: int = 0
    extrapolated_bp: int = -1
    shared_bp: int = 0
    inversion_bp: int = 0
    kmer_cis: int = 0
    kmer_trans: int = 0
    kmer_agrees: str = "NA"
    note: str = ""


class Panthous:
    def __init__(self, opts: Options):
        self.o = opts
        self.vg = VG(opts.vg, opts.threads)

    # ------------------------------------------------------------------ public
    def run(self, fasta: str, outdir: str) -> List[SeqResult]:
        t0 = time.time()
        os.makedirs(outdir, exist_ok=True)
        recs = read_fasta(fasta)
        if not recs:
            raise ValueError("no sequences in input")
        names = [r.name for r in recs]
        if len(set(names)) != len(names):
            dup = sorted({n for n in names if names.count(n) > 1})
            raise ValueError(f"duplicate sequence names: {dup[:5]}")
        for r in recs:
            if len(r.seq) < 100:
                raise ValueError(f"{r.name}: sequence too short ({len(r.seq)} bp)")
        ids = [f"s{i:05d}" for i in range(len(recs))]
        res = [SeqResult(r.name, i, length=len(r.seq)) for i, r in enumerate(recs)]

        # 1-3. orientation/rotation-invariant k-mer distances, NJ, ladder order
        order, profiles, newick = self._order(recs, ids, outdir)
        self.profiles = profiles
        for pos, i in enumerate(order):
            res[i].order = pos

        work = self.o.workdir or tempfile.mkdtemp(prefix="panthous_", dir=outdir)
        os.makedirs(work, exist_ok=True)
        try:
            # 4-6. progressive graph
            graph_file = self._progressive(recs, ids, order, res, work)
            gfa = os.path.join(outdir, "graph.gfa")
            self.vg.to_gfa(graph_file, gfa)
            # 7. cut and orient
            self._cut(recs, ids, order, res, gfa, profiles, work, graph_file)
        finally:
            if not self.o.keep_work and not self.o.workdir:
                shutil.rmtree(work, ignore_errors=True)

        out_idx = order if self.o.output_order == "tree" else list(range(len(recs)))
        out = []
        for i in out_idx:
            r, s = recs[i], res[i]
            seq = rotate(r.seq, s.cut) if s.strand == "+" else rotate(revcomp(r.seq), len(r.seq) - 1 - s.cut)
            out.append(Record(r.name, r.description, seq))
        write_fasta(os.path.join(outdir, "rotated.fasta"), out)
        self._report(res, outdir, time.time() - t0)
        return res

    # ------------------------------------------------------------------ steps
    def _order(self, recs, ids, outdir):
        lengths = [len(r.seq) for r in recs]
        k = self.o.k or auto_k(lengths)
        sketch = self.o.sketch
        if sketch is None and max(lengths) > 500_000:
            sketch = 20000
        log.info("k-mer profiles: k=%d%s", k, f", sketch={sketch}" if sketch else "")
        profiles = [KmerProfile(vg_safe(r.seq), k, sketch) for r in recs]
        D = distance_matrix(profiles)
        self.D = D
        self.kmer_k = k
        names = [r.name for r in recs]
        with open(os.path.join(outdir, "distances.tsv"), "w") as fh:
            fh.write("\t" + "\t".join(names) + "\n")
            for i, n in enumerate(names):
                fh.write(n + "\t" + "\t".join(f"{x:.6f}" for x in D[i]) + "\n")
        if self.o.order == "input" or len(recs) < 3:
            order = list(range(len(recs)))
            newick = None
        else:
            leaves, root = ladder_order(D, [str(i) for i in range(len(recs))], self.o.ladder)
            order = [int(x) for x in leaves]
            # write the tree with real names
            newick = _rename_newick(root, names)
            with open(os.path.join(outdir, "tree.nwk"), "w") as fh:
                fh.write(newick + "\n")
        with open(os.path.join(outdir, "order.txt"), "w") as fh:
            for i in order:
                fh.write(recs[i].name + "\n")
        return order, profiles, newick

    def _write_query(self, path: str, sid: str, seq: str) -> None:
        with open(path, "w") as fh:
            fh.write(f">{sid}\n{seq}\n")

    def _progressive(self, recs, ids, order, res, work) -> str:
        vg = self.vg
        seed = order[0]
        sid = ids[seed]
        self._seed_id = sid
        fa = os.path.join(work, f"{sid}.fa")
        seed_seq = vg_safe(recs[seed].seq)
        if self.o.conserved_origin and self.profiles and not self.profiles[0].sketch:
            org = conserved_origin(seed_seq, [p for j, p in enumerate(self.profiles) if j != seed], self.kmer_k)
            seed_seq = rotate(seed_seq, org)
            log.debug("seed linearised at its most conserved window (offset %d)", org)
        self.frames = {seed: seed_seq}
        self._write_query(fa, sid, seed_seq)
        lin = os.path.join(work, "g0.lin.vg")
        g = os.path.join(work, "g0.vg")
        vg.construct(fa, lin)
        vg.circularize(lin, sid, g)
        os.remove(lin)
        res[seed].placed = True
        res[seed].identity, res[seed].aligned_frac, res[seed].passes = 1.0, 1.0, 0
        log.info("seed: %s (%d bp)", recs[seed].name, len(recs[seed].seq))

        for step, i in enumerate(order[1:], 1):
            r, sid = recs[i], ids[i]
            q = vg_safe(r.seq)
            if self.o.prerotate != "never":
                q = self._kmer_frame(i, q)
            prefix = os.path.join(work, f"idx{step}")
            idx = vg.index_for_giraffe(g, prefix, self.o.min_k, self.o.min_w)
            best_gam, best, passes, used_k, best_q = self._align(q, sid, idx, g, work, step, prefix)
            res[i].passes = passes
            res[i].min_k = used_k
            if best is None or not best.mapped or best.identity < self.o.min_identity:
                res[i].note = "unplaced: no usable alignment"
                if best is not None:
                    res[i].identity = best.identity
                log.warning("%s could not be aligned to the graph (identity %.3f); left unplaced",
                            r.name, best.identity if best else 0.0)
                self._cleanup(prefix)
                continue
            res[i].identity = best.identity
            res[i].aligned_frac = best.aligned / max(best.qlen, 1)
            hv = os.path.join(work, f"g{step}.hash.vg")
            vg.augment(g, best_gam, hv)
            ng = os.path.join(work, f"g{step}.vg")
            vg.chop(hv, ng)
            for f in (hv, g):
                if os.path.exists(f):
                    os.remove(f)
            g = ng
            self._cleanup(prefix)
            res[i].placed = True
            self.frames[i] = best_q
            for f in os.listdir(work):
                if f.startswith(sid + "."):
                    os.remove(os.path.join(work, f))
            log.info("[%d/%d] %s: identity %.3f, aligned %.1f%%, passes %d",
                     step, len(order) - 1, r.name, best.identity, 100 * res[i].aligned_frac, passes)
        return g

    def _cleanup(self, prefix: str) -> None:
        d = os.path.dirname(prefix)
        b = os.path.basename(prefix)
        for f in os.listdir(d):
            if f.startswith(b + ".") or f.startswith(b + "_"):
                try:
                    os.remove(os.path.join(d, f))
                except OSError:
                    pass

    def _giraffe(self, idx, q, sid, work, tag, preset=None) -> Tuple[str, Optional[AlnSummary], Optional[dict]]:
        fa = os.path.join(work, f"{sid}.{tag}.fa")
        self._write_query(fa, sid, q)
        gam = os.path.join(work, f"{sid}.{tag}.gam")
        self.vg.giraffe(idx, fa, gam, preset or self.o.preset)
        recs = list(self.vg.gam_records(gam))
        if not recs:
            return gam, None, None
        rec = recs[0]
        return gam, summarize(rec, len(q)), rec

    def _kmer_frame(self, i: int, q: str) -> str:
        """Orient/rotate q into the graph frame using its closest placed sequence."""
        placed = list(self.frames)
        nb = min(placed, key=lambda j: (self.D[i, j], j))
        fo = frame_offset(self.frames[nb], q, k=15)
        if fo is None:
            fo = frame_offset(self.frames[nb], q, k=11, min_votes=10)
        if fo is None:
            return q
        strand, q0, _ = fo
        return rotate(q, q0) if strand == "+" else rotate(revcomp(q), q0)

    def _align(self, q, sid, idx, g, work, step, prefix):
        """Align q to the graph. If the alignment is soft-clipped (e.g. it stops at the
        circular junction), rotate q so that it starts at the seed origin according to
        the alignment and realign. If it is still poor, retry with smaller minimizers.
        Returns (gam, summary, passes, minimizer_k, query_used)."""
        o = self.o
        thr = max(o.clip_bp, int(o.clip_frac * len(q)))
        passes = 0
        best = None  # (gam, summary, query, k)

        def consider(gam, s, qq, k):
            nonlocal best
            if s is not None and (best is None or _better(s, best[1])):
                best = (gam, s, qq, k)

        def poor(s):
            return s is None or not s.mapped or s.identity < o.min_identity or \
                s.aligned < 0.9 * s.qlen

        ix = idx
        k = o.min_k
        for attempt in range(2):
            if attempt == 1:
                if best is not None and not poor(best[1]):
                    break
                k, w = o.retry_k
                kp = prefix + f"_k{k}"
                self.vg.minimizer(idx["gbz"], idx["dist"], kp, k, w)
                ix = dict(idx, min=kp + ".min", zip=kp + ".zip")
                q = best[2] if best is not None and best[1].mapped else q
            gam, s, rec = self._giraffe(ix, q, sid, work, f"p{attempt}a")
            passes += 1
            consider(gam, s, q, k)
            need2 = o.prerotate == "always" or (o.prerotate == "auto" and s is not None and s.mapped
                                                  and s.clipped > thr)
            if need2 and rec is not None and s.mapped:
                q2 = self._prerotate(rec, q, g, sid, work)
                if q2 is not None and q2 != q:
                    gam2, s2, _ = self._giraffe(ix, q2, sid, work, f"p{attempt}b")
                    passes += 1
                    consider(gam2, s2, q2, k)
        if best is None:
            return None, None, passes, k, q
        return best[0], best[1], passes, best[3], best[2]

    def _prerotate(self, rec: dict, q: str, g: str, sid: str, work: str) -> Optional[str]:
        """Rotate/orient q so that its first base aligns to the start of the seed path."""
        gfa = os.path.join(work, "cur.gfa")
        self.vg.to_gfa(g, gfa)
        G = parse_gfa(gfa)
        os.remove(gfa)
        B = G.paths[self._seed_id]
        nl = G.node_len
        LB, Lq = B.length, len(q)
        votes = {"+": 0, "-": 0}
        pairs = []
        for qpos, nid, f, rev in aligned_pairs(rec, nl):
            i = B.once.get(nid)
            if i is None:
                continue
            oB = B.steps[i][1]
            c = B.starts[i] + (f if oB == "+" else nl[nid] - 1 - f)
            same = rev == (oB == "-")
            st = "+" if same else "-"
            votes[st] += 1
            pairs.append((qpos, c, st))
        if not pairs:
            return None
        strand = "+" if votes["+"] >= votes["-"] else "-"
        best = None
        for qpos, c, st in pairs:
            if st != strand:
                continue
            d = min(c, LB - c)
            if best is None or d < best[0]:
                best = (d, qpos, c)
        _, qpos, c = best
        back = c if c <= LB // 2 else -(LB - c)       # signed distance from seed origin to c
        q0 = (qpos - back) % Lq if strand == "+" else (qpos + back) % Lq
        if strand == "+":
            return rotate(q, q0)
        return rotate(revcomp(q), Lq - 1 - q0)

    # ------------------------------------------------------------------ cutting
    def _cut(self, recs, ids, order, res, gfa, profiles, work, graph_file) -> None:
        G = parse_gfa(gfa)
        nl = G.node_len
        id2i = {sid: i for i, sid in enumerate(ids)}
        loc: Dict[int, Tuple[str, int]] = {}
        for sid, P in G.paths.items():
            if sid not in id2i:
                continue
            i = id2i[sid]
            try:
                loc[i] = locate(G.path_seq(sid), recs[i].seq)
            except ValueError as e:
                res[i].placed = False
                res[i].note = f"path mismatch: {e}"
        placed = [i for i in order if res[i].placed and i in loc]
        if not placed:
            raise RuntimeError("no sequence could be placed in the graph")

        mode = self.o.start
        seed = order[0]
        frame = "+"
        if mode == "seed" or mode.startswith("ref:"):
            bi = seed
            if mode.startswith("ref:"):
                want = mode[4:]
                hits = [i for i, r in enumerate(recs) if r.name == want]
                if not hits:
                    raise ValueError(f"--start ref: sequence '{want}' not found")
                bi = hits[0]
                if bi not in placed:
                    raise ValueError(f"--start ref: sequence '{want}' was not placed in the graph")
            B = G.paths[ids[bi]]
            ls, rr = loc[bi]
            cB = input_to_path(0, ls, rr, len(recs[bi].seq))
            frame = ls        # output frame = backbone input orientation
        elif mode == "anchor":
            bi = seed
            B = G.paths[ids[bi]]
            cB = self._core_anchor(G, [ids[i] for i in placed], B)
            frame = "+"
        elif mode.startswith("motif:"):
            bi = seed
            B = G.paths[ids[bi]]
            cB, frame = self._motif_coord(mode[6:], graph_file, G, B, work)
        else:
            raise ValueError(f"unknown --start mode {mode}")

        self.snap_bp = 0
        if self.o.snap and mode != "anchor":
            cB, self.snap_bp = self._snap(G, [ids[i] for i in placed], B, cB)
            if self.snap_bp:
                log.info("start moved %d bp to the nearest node shared by the most sequences", self.snap_bp)
        Bp = profiles[bi]
        for i in range(len(recs)):
            r = res[i]
            if i in placed:
                S = G.paths[ids[i]]
                pr = project(B, cB, S, nl)
                if pr is None:
                    r.placed = False
                    r.note = (r.note + "; " if r.note else "") + "no node shared with backbone"
                else:
                    ls, rr = loc[i]
                    L = len(recs[i].seq)
                    out_vs_path = _mul(pr.strand, frame)
                    r.strand = _mul(out_vs_path, ls)
                    r.cut = path_to_input(pr.pos, ls, rr, L)
                    r.extrapolated_bp = pr.extrapolated
                    r.shared_bp = pr.shared_bp
                    r.inversion_bp = pr.inversion_bp
                    if pr.inversion_bp >= max(200, 0.02 * L):
                        r.note = (r.note + "; " if r.note else "") + \
                            f"possible partial inversion ({pr.inversion_bp} bp in minority orientation)"
            if not r.placed:
                # fall back to k-mer orientation relative to the backbone; no rotation
                st, cis, trans = kmer_strand(Bp, profiles[i])
                r.strand = _mul(st, frame)
                r.cut = 0 if r.strand == "+" else len(recs[i].seq) - 1
            st, cis, trans = kmer_strand(Bp, profiles[i])
            r.kmer_cis, r.kmer_trans = cis, trans
            # k-mer strand compares input orientations; output strand of the backbone is `frame`
            expected = _mul(r.strand, frame)
            if max(cis, trans) >= 20 and max(cis, trans) >= 2 * max(min(cis, trans), 1):
                r.kmer_agrees = "yes" if st == expected else "NO"

    def _coverage(self, G: Graph, names: List[str], B: PathIndex) -> Dict[int, int]:
        """For each node visited once by the backbone: number of placed paths that also
        visit it exactly once, in the orientation consistent with their global strand."""
        nl = G.node_len
        cov: Dict[int, int] = {nid: 0 for nid in B.once}
        for n in names:
            S = G.paths[n]
            g, _, _ = graph_relative_strand(B, S, nl)
            for nid, i in B.once.items():
                j = S.once.get(nid)
                if j is not None and (S.steps[j][1] == B.steps[i][1]) == (g == "+"):
                    cov[nid] += 1
        return cov

    def _core_anchor(self, G: Graph, names: List[str], B: PathIndex) -> int:
        """Backbone coordinate of the longest node shared by the most placed paths."""
        nl = G.node_len
        cov = self._coverage(G, names, B)
        cmax = max(cov.values())
        if cmax < len(names):
            log.warning("no node is shared once by all %d sequences (best: %d)", len(names), cmax)
        best = max((nid for nid, c in cov.items() if c == cmax), key=lambda nid: (nl[nid], -B.once[nid]))
        return B.starts[B.once[best]]

    def _snap(self, G: Graph, names: List[str], B: PathIndex, cB: int) -> Tuple[int, int]:
        """Move cB to the nearest backbone base inside a node shared by the most paths.
        Returns (new coordinate, distance moved)."""
        nl = G.node_len
        cov = self._coverage(G, names, B)
        cmax = max(cov.values())
        LB = B.length
        best = None
        for nid, c in cov.items():
            if c != cmax:
                continue
            st, l = B.starts[B.once[nid]], nl[nid]
            if (cB - st) % LB < l:
                return cB, 0
            for b in (st, st + l - 1):
                d = min((b - cB) % LB, (cB - b) % LB)
                if best is None or d < best[0]:
                    best = (d, b)
        return (best[1], best[0]) if best else (cB, 0)

    def _motif_coord(self, motif_fa: str, graph_file: str, G: Graph, B: PathIndex, work: str) -> Tuple[int, str]:
        recs = read_fasta(motif_fa)
        if not recs:
            raise ValueError("motif FASTA is empty")
        m = vg_safe(recs[0].seq)
        prefix = os.path.join(work, "motif_idx")
        idx = self.vg.index_for_giraffe(graph_file, prefix, min(self.o.retry_k[0], 15), 3)
        preset = self.o.preset if len(m) >= 1000 else "default"
        _, s, rec = self._giraffe(idx, m, "motif", work, "m", preset)
        if s is None or not s.mapped:
            raise ValueError("motif does not align to the graph")
        nl = G.node_len
        votes = {"+": 0, "-": 0}
        first = None
        for qpos, nid, f, rev in aligned_pairs(rec, nl):
            i = B.once.get(nid)
            if i is None:
                continue
            oB = B.steps[i][1]
            c = B.starts[i] + (f if oB == "+" else nl[nid] - 1 - f)
            st = "+" if rev == (oB == "-") else "-"
            votes[st] += 1
            if first is None:
                first = (qpos, c, st)
        if first is None:
            raise ValueError("motif alignment does not touch the backbone path")
        strand = "+" if votes["+"] >= votes["-"] else "-"
        qpos, c, _ = first
        cB = (c - qpos) % B.length if strand == "+" else (c + qpos) % B.length
        return cB, strand

    # ------------------------------------------------------------------ report
    def _report(self, res: List[SeqResult], outdir: str, elapsed: float) -> None:
        cols = list(asdict(res[0]).keys())
        with open(os.path.join(outdir, "report.tsv"), "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in res:
                d = asdict(r)
                fh.write("\t".join(_fmt(d[c]) for c in cols) + "\n")
        meta = {
            "panthous_version": __version__,
            "vg_version": self.vg.version(),
            "options": {k: v for k, v in asdict(self.o).items()},
            "elapsed_s": round(elapsed, 2),
            "vg_timings_s": {k: round(v, 2) for k, v in self.vg.timings.items()},
            "n_sequences": len(res),
            "n_placed": sum(r.placed for r in res),
            "n_flipped": sum(r.strand == "-" for r in res),
            "start_snap_bp": getattr(self, "snap_bp", 0),
        }
        with open(os.path.join(outdir, "run.json"), "w") as fh:
            json.dump(meta, fh, indent=1, default=str)


def _better(a: AlnSummary, b: AlnSummary) -> bool:
    if a.mapped != b.mapped:
        return a.mapped
    if a.aligned != b.aligned:
        return a.aligned > b.aligned
    return a.score > b.score


def _mul(a: str, b: str) -> str:
    return "+" if a == b else "-"


def _fmt(v) -> str:
    if isinstance(v, float):
        return "NA" if v != v else f"{v:.4f}"
    return str(v)


def _rename_newick(root, names: List[str]) -> str:
    from .tree import Node, _nwk_label

    def rec(n: Node) -> str:
        if n.is_leaf:
            s = _nwk_label(names[int(n.name)])
        else:
            s = "(" + ",".join(rec(c) for c in n.children) + ")"
        return f"{s}:{n.length:.6g}"
    if root.is_leaf:
        return _nwk_label(names[int(root.name)]) + ";"
    return "(" + ",".join(rec(c) for c in root.children) + ");"
