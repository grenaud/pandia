"""pandia pipeline: k-mer distances -> NJ order -> progressive vg graph -> rotate/flip."""
from __future__ import annotations

import json
import logging
import math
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
from .kmers import (KmerProfile, auto_k, conserved_origin, distance_matrix, flank_start_offsets, frame_offset,
                    local_start_offset, longest_flag_run, strand_window_flags)
from .kmers import relative_strand as kmer_strand
from .seqio import Record, graph_seq, read_fasta, revcomp, rotate, vg_safe, write_fasta
from .tree import ladder_order
from .vg import VG, VGError, physical_memory

log = logging.getLogger("pandia")

# output files: PREFIX + suffix
OUTPUT_SUFFIXES = {
    "fasta": ".fasta",              # rotated and oriented sequences
    "report": ".report.tsv",        # one row per sequence
    "tree": ".tree.nwk",            # guide tree (>= 3 sequences, --order tree)
    "order": ".order.txt",          # order in which sequences were added to the graph
    "distances": ".distances.tsv",  # pairwise k-mer distance matrix
    "gfa": ".gfa",                  # final variation graph
    "run": ".run.json",             # versions, options, timings, summary counts
}


def check_prefix(prefix: str, inputs: Tuple[str, ...] = ()) -> None:
    """Raise ValueError unless prefix is a file prefix (not a directory) whose output files are
    not directories and do not overwrite any of the `inputs`."""
    seps = tuple(s for s in (os.sep, os.altsep) if s)
    if not prefix or prefix.endswith(seps) or os.path.isdir(prefix):
        raise ValueError(f"-o is a prefix, e.g. out/mito (writes out/mito.fasta, out/mito.report.tsv, ...); "
                         f"got a directory: {prefix!r}")
    in_real = {os.path.realpath(f) for f in inputs if f}
    for path in output_paths(prefix).values():
        if os.path.isdir(path):
            raise ValueError(f"output {path} is an existing directory; choose a different -o")
        if os.path.realpath(path) in in_real:
            raise ValueError(f"output {path} would overwrite the input file; choose a different -o")


def output_paths(prefix: str) -> Dict[str, str]:
    """Paths of the output files for an output prefix (see OUTPUT_SUFFIXES)."""
    return {key: prefix + suf for key, suf in OUTPUT_SUFFIXES.items()}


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
    # minimizer (k, w) for successive retries when an alignment is poor; the smallest
    # ones are needed for very divergent sequences (~0.3 Mash distance)
    retry_k: Tuple[Tuple[int, int], ...] = ((15, 3), (13, 2))
    # a partial alignment at this identity or more (and >= min_aligned) is usually limited by
    # structure, not seeding: it skips the intermediate retries and gets only the most sensitive
    # minimizers (which still recover a hypervariable stretch)
    retry_max_identity: float = 0.9
    preset: str = "r10"                  # giraffe parameter preset
    # cap on the dynamic-programming cells of any one giraffe tail or between-seed connection
    # (giraffe --max-dp-cells; 0 = the preset's 8e9). Chosen empirically: a banded global fill
    # took ~1.7 bytes per cell (measured; ~14 GB at 8e9, ~1.7 GB at 1e9). X-drop tail fills
    # scale with the unrolled graph, not only with the tail length, so 1e9 does refuse some
    # very large tails (65 on sarcopterygii as deposited, estimated at 1.0e9-8e9 cells);
    # an earlier run's MSA was not worse than with 8e9 (MSA entropy 0.174 vs 0.175), and it had 1
    # giraffe failure instead of 12 under an 8 GB address-space cap
    max_dp_cells: int = 1_000_000_000
    # cap (GB) on the resident memory of each giraffe call: a call exceeding it is killed and
    # its queries are handled as in Pandia._giraffe (Linux only: read from /proc).
    # None = min(16 GB, half the physical memory); 0 = no cap
    giraffe_mem_gb: Optional[float] = None
    # wall-clock limit (seconds per query in the call) for each giraffe call, handled like a
    # failure; 0 = none
    giraffe_timeout: float = 0.0
    prerotate: str = "auto"              # auto | always | never
    clip_frac: float = 0.005             # second pass if soft-clipped > max(clip_bp, clip_frac*len)
    clip_bp: int = 50
    min_identity: float = 0.5
    min_aligned: float = 0.5             # below this aligned fraction an alignment is not trusted
    components: bool = True              # unalignable sequences found a new graph component
    start_check_bp: int = 250            # flag starts that disagree with k-mer evidence by more
    keep_work: bool = False
    conserved_origin: bool = True        # put the graph's circular junction in a conserved region
    batch: str = "auto"                  # sequences per index build: auto or an integer
    # giraffe indexes only the paths nearest (k-mer distance) to the batch, plus component
    # seeds: index and alignment cost grow with the number of haplotypes. 0 = all paths
    max_haplotypes: int = 16
    snap_max: int = 100                  # max bp the start may move in ref:/motif: modes
    snap: bool = True                    # move the start to the nearest node shared by the most sequences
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
    component: int = -1      # graph component (0 = the one the start is defined in)
    kmer_start_diff: str = "NA"  # median offset (bp) of the start vs its closest relatives by k-mers
    #                              (NA: no local k-mer evidence near the start; see _check_starts)
    note: str = ""


class Pandia:
    def __init__(self, opts: Options):
        self.o = opts
        self.vg = VG(opts.vg, opts.threads)
        self.vg.giraffe_mem = giraffe_mem_bytes(opts.giraffe_mem_gb)
        self.vg.giraffe_timeout = max(0.0, float(opts.giraffe_timeout or 0))
        if self.vg.giraffe_mem and not os.path.exists("/proc/self/statm"):
            log.info("the giraffe memory cap is not enforced on this platform (no /proc)")
        self.giraffe_failures: Dict[str, List[str]] = {}   # query id -> reasons, see _giraffe
        self._names: Dict[str, str] = {}                     # query id -> sequence name
        self._probe: Optional[str] = None                    # query that must align, see _giraffe

    # ------------------------------------------------------------------ public
    def run(self, fasta: str, prefix: str) -> List[SeqResult]:
        """Rotate and orient the sequences of `fasta`; write PREFIX.fasta, PREFIX.report.tsv,
        PREFIX.tree.nwk, PREFIX.order.txt, PREFIX.distances.tsv, PREFIX.gfa and PREFIX.run.json
        (see OUTPUT_SUFFIXES). The directory part of `prefix` is created if missing.
        Intermediate files go to Options.workdir (kept) or to a temporary directory next to the
        outputs, removed at the end unless Options.keep_work is set."""
        t0 = time.time()
        check_prefix(prefix, (fasta,))
        paths = output_paths(prefix)
        outdir = os.path.dirname(prefix)
        if outdir:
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
        self._names = dict(zip(ids, names))
        res = [SeqResult(r.name, i, length=len(r.seq)) for i, r in enumerate(recs)]

        # 1-3. orientation/rotation-invariant k-mer distances, NJ, ladder order
        order, profiles, newick = self._order(recs, ids, paths)
        self.profiles = profiles
        for pos, i in enumerate(order):
            res[i].order = pos

        work = self.o.workdir or tempfile.mkdtemp(prefix=os.path.basename(prefix) + ".pandia_tmp_",
                                                  dir=outdir or ".")
        os.makedirs(work, exist_ok=True)
        try:
            # 4-6. progressive graph
            graph_file = self._progressive(recs, ids, order, res, work)
            gfa = paths["gfa"]
            self.vg.to_gfa(graph_file, gfa)
            # 7. cut and orient
            self._cut(recs, ids, order, res, gfa, profiles, work, graph_file)
        finally:
            if not self.o.keep_work and not self.o.workdir:
                shutil.rmtree(work, ignore_errors=True)
            else:
                log.info("intermediate files kept in %s", work)

        outseqs = [_output_seq(r.seq, s) for r, s in zip(recs, res)]
        self._flag_inversions(outseqs, res)
        out_idx = order if self.o.output_order == "tree" else list(range(len(recs)))
        out = [Record(recs[i].name, recs[i].description, outseqs[i]) for i in out_idx]
        write_fasta(paths["fasta"], out)
        self._report(res, paths, time.time() - t0)
        return res

    # ------------------------------------------------------------------ steps
    def _order(self, recs, ids, paths):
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
        with open(paths["distances"], "w") as fh:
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
            with open(paths["tree"], "w") as fh:
                fh.write(newick + "\n")
        with open(paths["order"], "w") as fh:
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
        self._seed_ids = [sid]
        fa = os.path.join(work, f"{sid}.fa")
        gseq: Dict[int, str] = {}       # graph_seq of each record, computed once (retries reuse it)

        def graph_seq_of(i: int) -> str:
            if i not in gseq:
                gseq[i] = graph_seq(recs[i].seq)
            return gseq[i]

        seed_seq = graph_seq_of(seed)
        if self.o.conserved_origin and self.profiles and not self.profiles[0].sketch:
            org = conserved_origin(seed_seq, [p for j, p in enumerate(self.profiles) if j != seed], self.kmer_k)
            seed_seq = rotate(seed_seq, org)
            log.debug("seed linearized at its most conserved window (offset %d)", org)
        self.frames = {seed: seed_seq}
        self._probe = seed_seq[:2000]
        self._write_query(fa, sid, seed_seq)
        lin = os.path.join(work, "g0.lin.vg")
        g = os.path.join(work, "g0.vg")
        vg.construct(fa, lin)
        vg.circularize(lin, sid, g)
        os.remove(lin)
        res[seed].placed = True
        res[seed].identity, res[seed].aligned_frac, res[seed].passes = 1.0, 1.0, 0
        log.info("seed: %s (%d bp)", recs[seed].name, len(recs[seed].seq))

        rest = list(order[1:])
        pos = 0
        rnd = 0
        n_total = len(rest)
        deferred = set()
        done = 0
        while pos < len(rest):
            rnd += 1
            bsz = self._batch_size(len(self.frames))
            batch = []
            while pos < len(rest) and len(batch) < bsz:
                i = rest[pos]
                if batch:
                    # close the batch if i is closer to a member of it than to anything
                    # already in the graph: that relative must be in the graph first
                    dp = min(self.D[i, j] for j in self.frames)
                    if min(self.D[i, j] for j in batch) < dp:
                        break
                batch.append(i)
                pos += 1
            prefix = os.path.join(work, f"idx{rnd}")
            src = g
            sel = self._haplotype_subset(batch, ids)
            if sel is not None:
                lst = prefix + ".paths"
                with open(lst, "w") as fh:
                    fh.write("".join(n + "\n" for n in sel))
                src = prefix + ".sub.vg"
                vg.retain_paths(g, lst, src)
            idx = vg.index_for_giraffe(src, prefix, self.o.min_k, self.o.min_w)
            if src != g:
                os.remove(src)
            queries = {}
            for i in batch:
                q = graph_seq_of(i)
                if self.o.prerotate != "never":
                    q = self._kmer_frame(i, q)
                queries[ids[i]] = q
            chosen = self._align_batch(queries, idx, g, work, rnd, prefix)
            keep = []
            found = []
            dec = {}
            for i in batch:
                best, rec, qq, passes, used_k = chosen[ids[i]]
                res[i].passes += passes
                res[i].min_k = used_k
                frac = best.aligned / max(best.qlen, 1) if best is not None and best.mapped else 0.0
                usable = best is not None and best.mapped and best.identity >= self.o.min_identity
                kind = "found" if (not usable or frac < self.o.min_aligned) else \
                    ("partial" if frac < 0.9 else "ok")
                dec[i] = (kind, best, rec, qq, frac)
            # a sequence that aligns poorly in a batch may have its closest relative in the same
            # batch: retry it once in the next round, unless nothing in this round changes the graph
            may_defer = len(batch) > 1 and any(dec[i][0] == "ok" for i in batch)
            for i in batch:
                kind, best, rec, qq, frac = dec[i]
                if kind != "ok" and may_defer and i not in deferred:
                    deferred.add(i)
                    rest.insert(pos, i)
                    log.debug("%s: %.1f%% aligned in a batch; deferred", recs[i].name, 100 * frac)
                    continue
                if kind == "found":
                    why = (f"identity {best.identity:.3f}, {100 * frac:.1f}% aligned" if best is not None
                           and best.mapped else "no alignment")
                    res[i].identity = float("nan")
                    res[i].aligned_frac = float("nan")
                    if self.o.components:
                        found.append(i)
                        res[i].note = f"founded a new graph component (no usable alignment: {why})"
                        log.warning("%s could not be aligned to the graph (%s); it founds a new graph "
                                    "component", recs[i].name, why)
                    else:
                        res[i].note = f"unplaced: no usable alignment ({why})"
                        log.warning("%s could not be aligned to the graph (%s); left unplaced",
                                    recs[i].name, why)
                    continue
                res[i].identity = best.identity
                res[i].aligned_frac = frac
                if kind == "partial":
                    res[i].note = f"partial alignment ({100 * frac:.1f}% aligned)"
                    log.warning("%s: only %.1f%% of the sequence aligned to the graph", recs[i].name,
                                100 * frac)
                keep.append((i, rec, qq))
            if keep:
                js = os.path.join(work, f"batch{rnd}.json")
                with open(js, "w") as fh:
                    for _, rec, _ in keep:
                        fh.write(json.dumps(rec) + "\n")
                gam = os.path.join(work, f"batch{rnd}.gam")
                vg.run(["view", "-J", "-a", "-G", js], gam, "view")
                hv = os.path.join(work, f"g{rnd}.hash.vg")
                vg.augment(g, gam, hv)
                ng = os.path.join(work, f"g{rnd}.vg")
                vg.chop(hv, ng)
                for f in (hv, g, js, gam):
                    if os.path.exists(f):
                        os.remove(f)
                g = ng
                for i, _, qq in keep:
                    res[i].placed = True
                    self.frames[i] = qq
            for i in found:
                g = self._found_component(g, ids[i], queries[ids[i]], work, rnd)
                res[i].placed = True
                self.frames[i] = queries[ids[i]]
            self._cleanup(prefix)
            for f in os.listdir(work):
                if f.startswith("q") and (f.endswith(".fa") or f.endswith(".gam")):
                    os.remove(os.path.join(work, f))
            for i in batch:
                if i in rest[pos:]:
                    continue
                fails = self.giraffe_failures.get(ids[i])
                if fails:
                    res[i].note = (res[i].note + "; " if res[i].note else "") + \
                        (f"vg giraffe failed on this sequence {len(fails)} time(s) "
                         f"({', '.join(sorted(set(fails)))}); treated as not aligned in those calls")
                done += 1
                log.info("[%d/%d] %s: identity %.3f, aligned %.1f%%, passes %d%s", done,
                         n_total, recs[i].name, res[i].identity if res[i].identity == res[i].identity else 0.0,
                         100 * (res[i].aligned_frac if res[i].aligned_frac == res[i].aligned_frac else 0.0),
                         res[i].passes, f" (batch of {len(batch)})" if len(batch) > 1 else "")
        return g

    def _found_component(self, g: str, sid: str, q: str, work: str, rnd: int) -> str:
        """Add q to the graph file as a new, disconnected circular component. Its start is
        tied to the rest at the end, by k-mer voting (see _cut)."""
        vg = self.vg
        fa = os.path.join(work, f"{sid}.fa")
        self._write_query(fa, sid, q)
        lin = os.path.join(work, f"c{rnd}_{sid}.lin.vg")
        cg = os.path.join(work, f"c{rnd}_{sid}.vg")
        vg.construct(fa, lin)
        vg.circularize(lin, sid, cg)
        ng = os.path.join(work, f"g{rnd}_{sid}.vg")
        vg.run(["combine", g, cg], ng, "combine")
        for f in (lin, cg, g, fa):
            if os.path.exists(f):
                os.remove(f)
        self._seed_ids.append(sid)
        return ng

    def _batch_size(self, n_placed: int) -> int:
        """Sequences aligned against one index build. Index construction cost grows with
        the number of embedded paths, so larger graphs use larger batches."""
        if self.o.batch != "auto":
            return max(1, int(self.o.batch))
        return max(1, min(8, int(math.sqrt(n_placed) / 1.5)))

    def _cleanup(self, prefix: str) -> None:
        d = os.path.dirname(prefix)
        b = os.path.basename(prefix)
        for f in os.listdir(d):
            if f.startswith(b + ".") or f.startswith(b + "_"):
                try:
                    os.remove(os.path.join(d, f))
                except OSError:
                    pass

    def _giraffe(self, idx, queries: Dict[str, str], work: str, tag: str, preset=None,
                 rung: str = "", tolerate: bool = True) -> Dict[str, Tuple[AlnSummary, dict]]:
        """Align several queries in one giraffe call. Returns {name: (summary, record)}.

        If the call fails (non-zero exit, or killed, e.g. by the out-of-memory killer on one
        pathological query), every query of a multi-query call is retried once in its own
        call. A query whose own call fails too is left out of the result, i.e. it has no
        alignment at this rung and the retry ladder / deferral / new-component logic takes
        over; the failure is recorded in self.giraffe_failures. When every query fails on its
        own, giraffe is run on a probe that must align (a piece of the seed, which every index
        contains): if that fails as well, the problem is not the queries and the original
        error is raised. tolerate=False raises at once."""
        try:
            return self._giraffe_call(idx, queries, work, tag, preset)
        except VGError as e:
            if not tolerate:
                raise
            first = e
        where = f" ({rung})" if rung else ""
        failed: Dict[str, VGError] = {}
        out: Dict[str, Tuple[AlnSummary, dict]] = {}
        if len(queries) > 1:
            log.warning("vg giraffe failed on a batch of %d sequences%s (%s); retrying each sequence "
                        "in its own call", len(queries), where, _vg_why(first))
            for j, (n, q) in enumerate(queries.items()):
                try:
                    out.update(self._giraffe_call(idx, {n: q}, work, f"{tag}_{j}", preset))
                except VGError as e:
                    failed[n] = e
        else:
            failed = dict.fromkeys(queries, first)
        if failed and len(failed) == len(queries) and not self._giraffe_probe(idx, work, tag, preset):
            raise first
        for n, e in failed.items():
            why = _vg_why(e)
            self.giraffe_failures.setdefault(n, []).append(why)
            log.warning("vg giraffe failed on %s%s (%s); treated as not aligned there",
                        self._names.get(n, n), where, why)
            log.debug("%s", e)
        return out

    def _giraffe_call(self, idx, queries: Dict[str, str], work: str, tag: str, preset=None
                      ) -> Dict[str, Tuple[AlnSummary, dict]]:
        fa = os.path.join(work, f"q{tag}.fa")
        with open(fa, "w") as fh:
            for n, q in queries.items():
                fh.write(f">{n}\n{q}\n")
        gam = os.path.join(work, f"q{tag}.gam")
        self.vg.giraffe(idx, fa, gam, preset or self.o.preset, self.o.max_dp_cells, len(queries))
        out: Dict[str, Tuple[AlnSummary, dict]] = {}
        for rec in self.vg.gam_records(gam):
            n = rec.get("name")
            if n in queries and n not in out:          # first (primary) record per query
                out[n] = (summarize(rec, len(queries[n])), rec)
        return out

    def _giraffe_probe(self, idx, work: str, tag: str, preset=None) -> bool:
        """True if giraffe runs on this index with a query that must align (see _giraffe)."""
        if not self._probe:
            return False
        try:
            self._giraffe_call(idx, {"pandia_probe": self._probe}, work, f"{tag}_probe", preset)
        except VGError as e:
            hint = ""
            if getattr(e, "limit", None) == "memory":
                hint = " (raise --giraffe-mem, or 0 for no cap)"
            elif getattr(e, "limit", None) == "timeout":
                hint = " (raise --giraffe-timeout, or 0 for none)"
            log.error("vg giraffe also fails on a probe from the seed sequence: %s%s", _vg_why(e), hint)
            return False
        return True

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

    def _haplotype_subset(self, batch, ids):
        """Path names to index for this batch: the seed of every graph component, then the
        placed sequences nearest to the batch members (round robin), up to max_haplotypes.
        None when every path fits. Node IDs are unchanged, so alignments to the subset
        augment the full graph."""
        cap = self.o.max_haplotypes
        if not cap or len(self.frames) <= cap:
            return None
        sel = list(dict.fromkeys(self._seed_ids))
        have = set(sel)
        near = [sorted((j for j in self.frames if ids[j] not in have), key=lambda j: (self.D[i, j], j))
                for i in batch]
        k = 0
        while len(sel) < cap and any(k < len(v) for v in near):
            for v in near:
                if k < len(v) and ids[v[k]] not in have and len(sel) < cap:
                    have.add(ids[v[k]])
                    sel.append(ids[v[k]])
            k += 1
        return sel

    def _align_batch(self, queries: Dict[str, str], idx, g, work, rnd, prefix):
        """Align a batch of queries to the current graph. Clipped alignments (e.g. stopping
        at the circular junction) are realigned after rotating the query to the seed origin;
        poor ones are retried with smaller minimizers.
        Returns {name: (summary, record, query_used, passes, minimizer_k)}."""
        o = self.o
        best: Dict[str, list] = {n: [None, None, q, 0, o.min_k, o.min_k] for n, q in queries.items()}

        def consider(n, s, rec, q, k):
            b = best[n]
            b[3] += 1
            b[5] = min(b[5], k)
            if s is not None and (b[0] is None or _better(s, b[0], o.min_identity)):
                b[0], b[1], b[2], b[4] = s, rec, q, k

        # retries only with strictly more sensitive minimizers than the attempt before
        ladder, prev = [], (o.min_k, o.min_w)
        for kw in o.retry_k:
            if kw[0] <= prev[0] and kw[1] <= prev[1] and tuple(kw) != prev:
                ladder.append(tuple(kw))
                prev = tuple(kw)

        def poor(s, qlen, last):
            if s is None or not s.mapped or s.identity < o.min_identity:
                return True
            if s.aligned >= 0.9 * qlen:
                return False
            return last or not (s.identity >= o.retry_max_identity and s.aligned >= o.min_aligned * qlen)

        G = None
        ix, k = idx, o.min_k
        todo = dict(queries)
        for attempt in range(1 + len(ladder)):
            if attempt >= 1:
                todo = {n: (best[n][2] if best[n][0] is not None and best[n][0].mapped else queries[n])
                        for n in queries if poor(best[n][0], len(queries[n]), attempt == len(ladder))}
                if not todo:
                    break
                k, w = ladder[attempt - 1]
                kp = prefix + f"_k{k}"
                self.vg.minimizer(idx["gbz"], idx["dist"], kp, k, w)
                ix = dict(idx, min=kp + ".min", zip=kp + ".zip")
            got = self._giraffe(ix, todo, work, f"{rnd}_{attempt}a", rung=f"round {rnd}, minimizer k={k}")
            for n, q in todo.items():
                s, rec = got.get(n, (None, None))
                consider(n, s, rec, q, k)
            second = {}
            for n, q in todo.items():
                s, rec = got.get(n, (None, None))
                thr = max(o.clip_bp, int(o.clip_frac * len(q)))
                need = o.prerotate == "always" or (o.prerotate == "auto" and s is not None and s.mapped
                                                   and s.clipped > thr)
                if need and rec is not None and s.mapped:
                    if G is None:
                        gfa = os.path.join(work, "cur.gfa")
                        self.vg.to_gfa(g, gfa)
                        G = parse_gfa(gfa, only=set(self._seed_ids))
                        os.remove(gfa)
                    q2 = self._prerotate(rec, q, G)
                    if q2 is not None and q2 != q:
                        second[n] = q2
            if second:
                got2 = self._giraffe(ix, second, work, f"{rnd}_{attempt}b",
                                     rung=f"round {rnd}, minimizer k={k}, rotated to the seed origin")
                for n, q2 in second.items():
                    s2, rec2 = got2.get(n, (None, None))
                    consider(n, s2, rec2, q2, k)
        out = {}
        for n, (s, rec, q, passes, k, kmin) in best.items():
            ok = s is not None and s.mapped and s.identity >= o.min_identity
            out[n] = (s, rec, q, passes, k if ok else kmin)
        return out

    def _prerotate(self, rec: dict, q: str, G: Graph) -> Optional[str]:
        """Rotate/orient q so that its first base aligns to the start of the seed path of the
        graph component it aligned to."""
        nl = G.node_len
        B, nb = None, -1
        for sid in self._seed_ids:
            P = G.paths.get(sid)
            if P is None:
                continue
            c = sum(1 for _, nid, _, _ in aligned_pairs(rec, nl) if nid in P.once)
            if c > nb:
                B, nb = P, c
        if B is None or nb <= 0:
            return None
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
                res[i].note = (res[i].note + "; " if res[i].note else "") + f"path mismatch: {e}"
        placed = [i for i in order if res[i].placed and i in loc]
        if not placed:
            raise RuntimeError("no sequence could be placed in the graph")

        # graph components (paths sharing nodes), members in progressive order
        lab = _path_components(G, [ids[i] for i in placed])
        members: Dict[int, List[int]] = {}
        for i in placed:
            members.setdefault(lab[ids[i]], []).append(i)

        mode = self.o.start
        seed = order[0]
        frame = "+"

        def largest():
            sl = lab.get(ids[seed])
            return max(members, key=lambda c: (len(members[c]), c == sl, -min(members[c])))

        if mode == "seed" or mode.startswith("ref:"):
            if mode.startswith("ref:"):
                want = mode[4:]
                hits = [i for i, r in enumerate(recs) if r.name == want]
                if not hits:
                    raise ValueError(f"--start ref: sequence '{want}' not found")
                bi = hits[0]
                if bi not in placed:
                    raise ValueError(f"--start ref: sequence '{want}' was not placed in the graph")
                ref = lab[ids[bi]]
            else:
                ref = largest()
                bi = seed if lab.get(ids[seed]) == ref else members[ref][0]
                if bi != seed:
                    log.warning("the seed %s is in a graph component of %d sequence(s); the start is "
                                "taken from %s, which founded the largest component (%d sequences)",
                                recs[seed].name, len(members.get(lab.get(ids[seed]), [])),
                                recs[bi].name, len(members[ref]))
            B = G.paths[ids[bi]]
            ls, rr = loc[bi]
            cB = input_to_path(0, ls, rr, len(recs[bi].seq))
            frame = ls        # output frame = backbone input orientation
        elif mode == "anchor":
            ref = largest()
            bi = seed if lab.get(ids[seed]) == ref else members[ref][0]
            B = G.paths[ids[bi]]
            cB = self._core_anchor(G, [ids[i] for i in members[ref]], B)
            frame = "+"
        elif mode.startswith("motif:"):
            cands = [(seed if lab.get(ids[seed]) == c else m[0]) for c, m in members.items()]
            bi, cB, frame = self._motif_coord(mode[6:], graph_file, G, [(j, G.paths[ids[j]]) for j in cands],
                                              work)
            B = G.paths[ids[bi]]
            ref = lab[ids[bi]]
        else:
            raise ValueError(f"unknown --start mode {mode}")

        self.snap_bp = 0
        refm = members[ref]
        good = [ids[i] for i in refm if not (res[i].aligned_frac == res[i].aligned_frac
                                             and res[i].aligned_frac < 0.9)] or [ids[i] for i in refm]
        if self.o.snap and mode != "anchor":
            limit = None if mode == "seed" else self.o.snap_max
            ncB, moved = self._snap(G, good, B, cB)
            if limit is not None and moved > limit:
                log.warning("start not moved: the nearest node shared by the most sequences is %d bp away "
                            "(> %d); some sequences may lack the start region", moved, limit)
            else:
                cB, self.snap_bp = ncB, moved
                if moved > 500:
                    log.warning("start moved %d bp to the nearest node shared by the most sequences", moved)
                elif moved:
                    log.info("start moved %d bp to the nearest node shared by the most sequences", moved)
        # orientation of the backbone's output relative to the backbone's input
        bframe = _mul(frame, loc[bi][0])
        Bp = profiles[bi]
        self._project_members(G, B, cB, frame, refm, loc, recs, ids, res, 0, "")

        # other components: the start of the component is placed by k-mer voting of one of its
        # members against the reference component's outputs, then projected inside it
        outs_ref = {i: _output_seq(recs[i].seq, res[i]) for i in refm if res[i].placed}
        cno = 0
        n_comp_ok = 1
        for c, mem in sorted(members.items(), key=lambda kv: min(order.index(i) for i in kv[1])):
            if c == ref:
                continue
            cno += 1
            tie = self._tie_component(G, mem, outs_ref, recs, ids, loc)
            if tie is None:
                for i in mem:
                    res[i].placed = False
                    res[i].component = -1
                    res[i].note = (res[i].note + "; " if res[i].note else "") + \
                        "its graph component could not be related to the reference component"
                continue
            fb, cBc, fframe, n_est, spread = tie
            n_comp_ok += 1
            log.warning("graph component %d (%d sequence(s), founded by %s) is not connected to the "
                        "reference component; its start was placed by k-mer voting (%d estimates, "
                        "spread %d bp)", cno, len(mem), recs[mem[0]].name, n_est, spread)
            self._project_members(G, G.paths[ids[fb]], cBc, fframe, mem, loc, recs, ids, res, cno,
                                  f"graph component {cno}: start tied to the reference component by "
                                  f"k-mer voting (lower confidence)")
        self.n_components = n_comp_ok
        for i in range(len(recs)):
            r = res[i]
            st, cis, trans = kmer_strand(Bp, profiles[i])
            r.kmer_cis, r.kmer_trans = cis, trans
            if r.placed:
                # k-mer strand compares input orientations; the backbone's output is bframe vs its input
                if max(cis, trans) >= 20 and max(cis, trans) >= 2 * max(min(cis, trans), 1):
                    r.kmer_agrees = "yes" if st == _mul(r.strand, bframe) else "NO"
        # unplaced sequences: orient and rotate by k-mer voting against the closest placed output
        outs = {i: _output_seq(recs[i].seq, res[i]) for i in range(len(recs)) if res[i].placed}
        for i in range(len(recs)):
            r = res[i]
            if r.placed:
                continue
            cands = sorted(outs, key=lambda j: (self.D[i, j], j))
            fo = None
            for j in cands[:3]:
                fo = frame_offset(vg_safe(outs[j]), vg_safe(recs[i].seq), k=15) or \
                    frame_offset(vg_safe(outs[j]), vg_safe(recs[i].seq), k=11, min_votes=10)
                if fo:
                    break
            L = len(recs[i].seq)
            if fo:
                strand, q0, _ = fo
                r.strand = strand
                r.cut = q0 if strand == "+" else L - 1 - q0
                r.note = (r.note + "; " if r.note else "") + "rotated by k-mer voting only (low confidence)"
            else:
                st, cis, trans = kmer_strand(Bp, profiles[i])
                strong = max(cis, trans) >= 20 and max(cis, trans) >= 2 * max(min(cis, trans), 1)
                r.strand = _mul(st, bframe) if strong else "+"
                r.cut = 0 if r.strand == "+" else L - 1
                r.note = (r.note + "; " if r.note else "") + "not rotated (no k-mer evidence)"
        self._check_starts(recs, res)

    def _tie_component(self, G, mem, outs_ref, recs, ids, loc, n_rel: int = 3):
        """Start of a graph component that is not connected to the reference component.
        Every member is k-mer voted against its closest reference outputs; each estimate is
        carried into the founder's path coordinates through the component's own graph, and the
        consensus is the majority strand and the circular median position.
        Returns (founder index, founder path coordinate, frame, n estimates, spread) or None."""
        nl = G.node_len
        fb = mem[0]
        F = G.paths[ids[fb]]
        LF = F.length
        est = []          # (frame of the founder path, position on the founder path)
        for m in mem:
            Lm = len(recs[m].seq)
            ls_m, rr_m = loc[m]
            Pm = G.paths[ids[m]]
            for j in sorted(outs_ref, key=lambda j: (self.D[m, j], j))[:n_rel]:
                fo = frame_offset(vg_safe(outs_ref[j]), vg_safe(recs[m].seq), k=15) or \
                    frame_offset(vg_safe(outs_ref[j]), vg_safe(recs[m].seq), k=11, min_votes=10)
                if not fo:
                    continue
                s_m, q0, _ = fo
                cut_m = q0 if s_m == "+" else Lm - 1 - q0
                cm = input_to_path(cut_m, ls_m, rr_m, Lm)
                frame_m = _mul(s_m, ls_m)              # output orientation vs m's path
                if m == fb:
                    est.append((frame_m, cm))
                    continue
                pr = project(Pm, cm, F, nl)
                if pr is None:
                    continue
                est.append((_mul(pr.strand, frame_m), pr.pos))
        if not est:
            return None
        fr = "+" if sum(e[0] == "+" for e in est) * 2 >= len(est) else "-"
        pos = [p for f, p in est if f == fr]
        ref0 = pos[0]
        offs = sorted(((p - ref0 + LF // 2) % LF) - LF // 2 for p in pos)
        med = offs[len(offs) // 2] if len(offs) % 2 else (offs[len(offs) // 2 - 1] + offs[len(offs) // 2]) // 2
        spread = offs[-1] - offs[0]
        return fb, (ref0 + med) % LF, fr, len(est), spread

    def _project_members(self, G, B, cB, frame, mem, loc, recs, ids, res, comp_no, note):
        nl = G.node_len
        for i in mem:
            r = res[i]
            r.component = comp_no
            pr = project(B, cB, G.paths[ids[i]], nl)
            if pr is None:
                r.placed = False
                r.component = -1
                r.note = (r.note + "; " if r.note else "") + "no node shared with backbone"
                continue
            ls, rr = loc[i]
            L = len(recs[i].seq)
            r.strand = _mul(_mul(pr.strand, frame), ls)
            r.cut = path_to_input(pr.pos, ls, rr, L)
            r.extrapolated_bp = pr.extrapolated
            r.shared_bp = pr.shared_bp
            if note:
                r.note = (r.note + "; " if r.note else "") + note
            if pr.extrapolated > 200:
                r.note = (r.note + "; " if r.note else "") + \
                    f"start extrapolated over {pr.extrapolated} bp (start region not shared)"

    def _check_starts(self, recs, res, n_rel: int = 4) -> None:
        """Independent check of every start against the outputs of its closest relatives.
        Orientation: k-mer diagonal voting (frame_offset) of the whole sequences; only
        relatives with same-strand evidence there are used for the start. Start: the
        position in this output of the relative's first base, per relative from
          flanks  (flank_start_offsets) k-mer anchors on each side of the relative's start,
                  estimated separately (k=15, else k=11). When both sides agree (within
                  50 bp) their mean is used: a real displacement shifts both sides alike,
                  and anchors this close to the start are not shifted by length differences
                  elsewhere on the circle, which shift the whole-sequence estimate (it
                  projects anchors across, e.g., a control region and reports its length
                  difference).
          otherwise the smallest in magnitude of the estimates available: each side
                  alone, the pooled local estimate (local_start_offset, anchors near either
                  start) and the whole-sequence one (frame_offset). Sides that disagree or
                  lack evidence point to a length change at the cut, a divergent region next
                  to it or a rearrangement near it (partial inversions spanning both starts
                  make a displaced collinear cluster), where no estimate is reliable alone;
                  a real displacement shifts them all.
        The median over relatives is reported in kmer_start_diff and flagged above
        start_check_bp; without local evidence from any relative the start is noted as not
        checked (kmer_start_diff NA) but not flagged. Relatives that carry partial
        inversions spanning the start can still give a displaced estimate on both sides,
        so with such inversions (see 'possible partial inversion') a single relative can
        mislead and the reported size is only indicative. Large offsets reveal starts
        projected through wrongly aligned graph regions."""
        outs = {i: vg_safe(_output_seq(recs[i].seq, res[i])) for i in range(len(recs))
                if "not rotated" not in res[i].note}
        self.n_start_flags = 0
        for i in outs:
            L = len(outs[i])
            offs = []
            opp = same = 0
            for j in sorted((j for j in outs if j != i), key=lambda j: (self.D[i, j], j))[:n_rel]:
                fo = frame_offset(outs[j], outs[i], k=15) or \
                    frame_offset(outs[j], outs[i], k=11, min_votes=10)
                if fo is None:
                    continue
                if fo[0] != "+":
                    opp += 1
                    continue
                same += 1
                fl = flank_start_offsets(outs[j], outs[i], k=15)
                if not _sides_agree(fl):
                    f11 = flank_start_offsets(outs[j], outs[i], k=11)
                    if _sides_agree(f11) or None in fl:
                        fl = f11
                if _sides_agree(fl):
                    offs.append(int(round((fl[0] + fl[1]) / 2)))
                    continue
                lo = local_start_offset(outs[j], outs[i], k=15) or \
                    local_start_offset(outs[j], outs[i], k=11)
                local = [x for x in (fl[0], fl[1], lo[0] if lo else None) if x is not None]
                if local:         # without local evidence the relative does not contribute
                    g = fo[1] if fo[1] <= L // 2 else fo[1] - L
                    offs.append(min(local + [g], key=abs))
            if opp > same:
                self.n_start_flags += 1
                res[i].note = (res[i].note + "; " if res[i].note else "") + \
                    "orientation disagrees with k-mer evidence from its closest relatives"
                log.warning("%s: orientation disagrees with k-mer evidence from its closest relatives",
                            recs[i].name)
                continue
            if not offs:
                if same:          # kmer_start_diff stays NA; not a flag
                    res[i].note = (res[i].note + "; " if res[i].note else "") + \
                        "start not checked (no local k-mer evidence near the start)"
                    log.info("%s: start not checked (no local k-mer evidence near the start)", recs[i].name)
                continue
            d = int(np.median(offs))
            res[i].kmer_start_diff = str(d)
            if abs(d) > self.o.start_check_bp:
                self.n_start_flags += 1
                res[i].note = (res[i].note + "; " if res[i].note else "") + \
                    f"start disagrees with k-mer evidence from its closest relatives (~{d:+d} bp)"
                log.warning("%s: start disagrees with k-mer evidence from its closest relatives by ~%d bp",
                            recs[i].name, d)

    def _flag_inversions(self, outseqs: List[str], res: List["SeqResult"], n_rel: int = 4) -> None:
        """Flag stretches of a sequence whose k-mers match most of its closest relatives on
        the opposite strand (partially reverse-complemented records). A window is flagged
        only if it is opposite-strand for a majority of the relatives with evidence there,
        so a sequence is not flagged because one of its relatives carries the inversion."""
        n = len(outseqs)
        if n < 2:
            return
        for i in range(n):
            nbs = [j for j in sorted(range(n), key=lambda j: (self.D[i, j], j)) if j != i][:n_rel]
            fl = [f for f in (strand_window_flags(outseqs[i], outseqs[j]) for j in nbs) if f is not None]
            if not fl:
                continue
            F = np.vstack(fl)
            opp = (F == 1).sum(axis=0)
            same = (F == -1).sum(axis=0)
            flags = (opp > same) & (opp >= max(1, (len(fl) + 1) // 2))
            best = longest_flag_run(flags, len(outseqs[i]))
            res[i].inversion_bp = best
            if best >= max(500, 0.03 * len(outseqs[i])):
                res[i].note = (res[i].note + "; " if res[i].note else "") + \
                    f"possible partial inversion (~{best} bp on the opposite strand of its closest relatives)"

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

    def _motif_coord(self, motif_fa: str, graph_file: str, G: Graph, cands, work: str):
        """Align the motif to the final graph. cands: [(index, backbone path)] one per graph
        component. Returns (backbone index, backbone coordinate, strand)."""
        recs = read_fasta(motif_fa)
        if not recs:
            raise ValueError("motif FASTA is empty")
        m = vg_safe(recs[0].seq)
        prefix = os.path.join(work, "motif_idx")
        mk = min([kw[0] for kw in self.o.retry_k] + [15])
        idx = self.vg.index_for_giraffe(graph_file, prefix, mk, 3)
        preset = self.o.preset if len(m) >= 1000 else "default"
        s, rec = self._giraffe(idx, {"motif": m}, work, "motif", preset, tolerate=False).get("motif", (None, None))
        if s is None or not s.mapped:
            raise ValueError("motif does not align to the graph")
        nl = G.node_len
        best = None
        for bi, B in cands:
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
            if first is not None and (best is None or sum(votes.values()) > best[0]):
                best = (sum(votes.values()), bi, B, votes, first)
        if best is None:
            raise ValueError("motif alignment does not touch any backbone path")
        _, bi, B, votes, (qpos, c, _) = best
        strand = "+" if votes["+"] >= votes["-"] else "-"
        cB = (c - qpos) % B.length if strand == "+" else (c + qpos) % B.length
        return bi, cB, strand

    # ------------------------------------------------------------------ report
    def _report(self, res: List[SeqResult], paths: Dict[str, str], elapsed: float) -> None:
        cols = list(asdict(res[0]).keys())
        with open(paths["report"], "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in res:
                d = asdict(r)
                fh.write("\t".join(_fmt(d[c]) for c in cols) + "\n")
        meta = {
            "pandia_version": __version__,
            "vg_version": self.vg.version(),
            "options": {k: v for k, v in asdict(self.o).items()},
            "elapsed_s": round(elapsed, 2),
            "vg_timings_s": {k: round(v, 2) for k, v in self.vg.timings.items()},
            "n_sequences": len(res),
            "n_placed": sum(r.placed for r in res),
            "n_flipped": sum(r.strand == "-" for r in res),
            "start_snap_bp": getattr(self, "snap_bp", 0),
            "n_components": getattr(self, "n_components", 1),
            "n_start_flags": getattr(self, "n_start_flags", 0),
            "n_giraffe_failures": sum(len(v) for v in self.giraffe_failures.values()),
            "n_giraffe_dp_limit_warnings": self.vg.dp_limit_warnings,
            "giraffe_mem_limit_gb": round(self.vg.giraffe_mem / 2 ** 30, 2),
            "giraffe_timeout_s": self.vg.giraffe_timeout,
        }
        with open(paths["run"], "w") as fh:
            json.dump(meta, fh, indent=1, default=str)


def giraffe_mem_bytes(gb: Optional[float]) -> int:
    """Resident-memory cap for each giraffe call in bytes (see Options.giraffe_mem_gb);
    0 = none. Resident memory, unlike the address space, does not grow with the thread
    count. On sarcopterygii as deposited no giraffe call exceeded 1.2 GB (4.9 GB with the
    presets' 8e9 DP cells), while a runaway call grew by ~0.1 GB/s until the kernel killed it
    at 25.5 GB; the default leaves room for the rest of the machine."""
    if gb is None:
        phys = physical_memory()
        return min(16 * 2 ** 30, phys // 2) if phys else 16 * 2 ** 30
    return int(gb * 2 ** 30) if gb > 0 else 0


def _vg_why(e: VGError) -> str:
    limit = getattr(e, "limit", None)
    if limit == "memory":
        return "exceeded the giraffe memory cap"
    if limit == "timeout":
        return "exceeded the giraffe time limit"
    rc = getattr(e, "returncode", None)
    why = f"killed by signal {-rc}" if rc is not None and rc < 0 else \
        (f"exit {rc}" if rc is not None else "failed")
    if getattr(e, "out_of_memory", False):
        why += ", out of memory" if rc != -9 else ", likely out of memory"
    return why


def _sides_agree(fl, tol: int = 50) -> bool:
    """Both flank estimates of a start (flank_start_offsets) exist and agree within tol bp."""
    return fl[0] is not None and fl[1] is not None and abs(fl[0] - fl[1]) <= tol


def _output_seq(seq: str, r: "SeqResult") -> str:
    return rotate(seq, r.cut) if r.strand == "+" else rotate(revcomp(seq), len(seq) - 1 - r.cut)


def _better(a: AlnSummary, b: AlnSummary, min_identity: float = 0.0) -> bool:
    ua = a.mapped and a.identity >= min_identity
    ub = b.mapped and b.identity >= min_identity
    if ua != ub:
        return ua
    if a.mapped != b.mapped:
        return a.mapped
    if a.aligned != b.aligned:
        return a.aligned > b.aligned
    return a.score > b.score


def _path_components(G: Graph, names: List[str]) -> Dict[str, int]:
    """Label paths by connected component (paths sharing at least one node)."""
    parent = {n: n for n in names}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    owner: Dict[int, str] = {}
    for n in names:
        for nid, _ in G.paths[n].steps:
            o = owner.setdefault(nid, n)
            if o != n:
                a, b = find(o), find(n)
                if a != b:
                    parent[b] = a
    roots: Dict[str, int] = {}
    return {n: roots.setdefault(find(n), len(roots)) for n in names}


def _mul(a: str, b: str) -> str:
    return "+" if a == b else "-"


def _fmt(v) -> str:
    if isinstance(v, float):
        return "NA" if v != v else f"{v:.4f}"
    return str(v)


def _rename_newick(root, names: List[str]) -> str:
    import sys
    from .tree import Node, _nwk_label
    sys.setrecursionlimit(max(sys.getrecursionlimit(), 20 * len(names) + 1000))

    def rec(n: Node) -> str:
        if n.is_leaf:
            s = _nwk_label(names[int(n.name)])
        else:
            s = "(" + ",".join(rec(c) for c in n.children) + ")"
        return f"{s}:{n.length:.6g}"
    if root.is_leaf:
        return _nwk_label(names[int(root.name)]) + ";"
    return "(" + ",".join(rec(c) for c in root.children) + ");"
