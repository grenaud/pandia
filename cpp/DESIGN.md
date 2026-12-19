# pandia-cpp: design

A self-contained C++17 reimplementation of Pandia (src/pandia, Python + vg) with no dependency
other than zlib (for .gz input) and the C++ standard library (std::thread for threads).
The goal is the same output as Pandia (same start and strand for every sequence, same report
columns where they make sense) with a much shorter run time.

The Python package is the reference. "Port" below means: reproduce the Python function exactly
(same arithmetic, same tie-breaking, same thresholds), so the result can be compared one to one.
The only part that is *not* a port is the replacement of the vg variation graph (steps 4-6).

## Pipeline (pipeline.py: Pandia.run)

1. Read FASTA (plain or .gz). Names = first whitespace token; reject duplicate names and
   sequences shorter than 100 bp (same messages as Python).
   Working sequence of each record: `acgtn(seq)` = uppercase, U->T, every non-ACGT -> N.
   (Python uses graph_seq for vg, which resolves ambiguity codes to a base; we do not need
   that: k-mers skip N, the aligner scores N as a mismatch. The output is always cut from the
   original sequence, IUPAC codes preserved, with an IUPAC-aware reverse complement.)
2. k-mer profiles and Mash distances: PORT of kmers.py (auto_k, kmer_codes, KmerProfile with
   optional bottom-s sketch using splitmix64, jaccard exact/sketch, mash_distance,
   distance_matrix). Sketch default as in Python: none unless max length > 500 kb, then 20000.
   Distance matrix computed with threads.
3. Guide tree and order: PORT of tree.py (neighbor_joining with the same tie-break = first
   minimum of Q in row-major order over the active list, negative-length handling, the same
   growth of M; midpoint_root; ladderize modes branch/height/mean with the same keys, rounded
   to 12 decimals, ties by smallest leaf label compared AS STRINGS like Python (labels are
   str(i)); newick with _nwk_label quoting and %.6g lengths). --order input or n<3: input order.
4-6. Progressive placement (REPLACES the vg graph; see below).
7. Start, projection, components, unplaced sequences: as Pandia._cut with the graph
   replaced by coordinate maps (see below).
8. Checks: PORT of _check_starts, _flag_inversions, the kmer_cis/kmer_trans/kmer_agrees
   columns (kmers.relative_strand against the backbone profile), with the PORTED k-mer
   functions frame_offset, flank_start_offsets, local_start_offset, strand_window_flags,
   longest_flag_run, _sides_agree.
9. Outputs, PREFIX + suffix: .fasta (output order input|tree; header = full original header
   line; 70 columns), .report.tsv (same columns as Python, same formatting: floats %.4f or NA),
   .tree.nwk, .order.txt, .distances.tsv (%.6f), .run.json (version, options, elapsed_s,
   n_sequences, n_placed, n_flipped, start_snap_bp, n_components, n_start_flags).
   No .gfa.

## Replacing the graph: progressive coordinate maps

Pandia aligns each sequence (in tree order) with vg giraffe to a graph that contains all
sequences placed before it (giraffe indexes the 16 nearest), augments the graph, and at the end
projects the start coordinate of the backbone (seed) path onto every path through nodes they
share. Homology to the backbone is therefore transitive through the close relatives the
sequence actually aligned to. We keep exactly that, without a graph:

* Every placed sequence i has a FRAME: its working sequence in the orientation of its
  component's backbone (strand '+' = as input, '-' = reverse complement), unrotated, and a
  COORDINATE MAP `coord_i[p]` for each frame position p: the homologous backbone coordinate
  (0 .. L_backbone-1) or -1 (no homolog: insertion relative to the backbone, or unaligned).
  Coordinates are those of the component founder's frame.
* Seed (first in order): frame = working seq rotated by conserved_origin (PORT, kmers.py; only
  if options.conserved_origin and no sketch), exactly as Python does (Python rotates the
  seed's graph sequence; the backbone path is this rotated sequence). coord_seed[p] = p.
  Remember org (the rotation) so the seed's input position 0 is backbone coordinate
  (L - org) % L.
* Next sequence q (sequential, in order; no batches): choose up to R = --relatives (default 4)
  placed sequences nearest to q by D (ties by index), and align q to each relative's frame
  with the circular pairwise aligner (align.hpp), in parallel threads. Each alignment gives
  q's strand relative to the relative's frame (i.e. relative to the backbone, since frames are
  in backbone orientation) and a base-level map q_oriented -> relative frame positions.
  - Usable alignment: identity >= min_identity (0.5) and aligned_frac >= min_aligned (0.5);
    only usable alignments are used below. If none is usable, retry once with the R next
    nearest placed sequences (relatives R+1..2R). Still none: q founds a new component
    (if --no-components: unplaced) - same notes and log lines as Python.
  - Component and strand of q: the component with the most aligned bp among the usable
    alignments; strand = the strand of the closest (by D) usable relative in that component.
    Alignments from other components or with the other strand are ignored.
  - coord_q[p] (p in q's frame = q oriented by that strand): from the closest relative r that
    maps p: coord_r[map(p)] (may be -1). Then 2nd closest fills positions still unmapped, etc.
    Afterwards drop duplicate coordinates (a coordinate claimed by two positions keeps the one
    from the closer relative; then the first position).
  - identity of q = matches / alignment columns of the composite (each p counted from the
    relative that supplied its mapping); aligned_frac = mapped positions (to any relative frame,
    even if the relative's coordinate is -1) / L_q. kind: found / partial (<0.9) / ok as Python.
  - report: passes = number of relatives aligned (incl. the retry), min_k = smallest seed k
    used by the aligner for the chosen relative.
* New component founder: frame = its working sequence oriented by k-mer voting (Python's
  _kmer_frame: frame_offset vs the nearest placed frame, k=15 then k=11/min_votes 10; rotate
  and orient; else unchanged), coord = identity in its OWN coordinate system (component id
  = new).

## Start and projection (Pandia._cut without the graph)

Same modes as Python: --start seed (default) | ref:NAME | anchor | motif:FASTA.
* Reference component and backbone B: as Python `largest()`: the component with most members
  (ties: the seed's component, then smallest first-index); B = its founder (the seed for
  component 0). Mode seed: cB = backbone coordinate of the seed's input position 0 (other
  component founder: its frame position of its input 0). ref:NAME: cB = coord of NAME's input
  position 0 in its component (must be placed) and that component is the reference.
* Coverage (Python _coverage over nodes, here per backbone coordinate): number of "good"
  members (aligned_frac >= 0.9 or NaN, as Python's `good`) whose map contains that coordinate.
* Snap (default on, not for anchor): move cB to the nearest coordinate whose coverage equals the
  maximum (circular distance; stay if cB already has max coverage). Mode seed: no limit;
  ref:/motif: only if moved <= snap_max (100) else warn and keep. Record snap_bp; log as Python.
* anchor mode: cB = the start of the longest run of coordinates with maximum coverage.
* motif mode: align the motif (first record of the FASTA) semi-globally (motif fully aligned,
  free ends in the frame, both strands, circular) to every component founder's frame; best
  score wins; cB = coordinate of the motif's first base, frame = motif strand.
* Projection of cB to member q (Python graph.project): among q's frame positions p with
  coord_q[p] >= 0, take the one whose coordinate c is nearest to cB on the backbone circle
  (prefer the last coordinate <= cB vs the next one exactly as Python: compare backward
  distance from cB to the previous mapped coordinate and forward distance to the next; ties
  backward). pos = (p + e) mod L_q with e = signed backbone distance from c to cB (in
  (-L_B/2, L_B/2]). extrapolated_bp = |e|, shared_bp = number of mapped positions. Output =
  frame_q rotated to pos (frame in the backbone orientation, so strand of output = strand of
  frame, times the backbone frame orientation `frame` for ref/motif modes as in Python).
  No mapped coordinate: unplaced, note "no node shared with backbone".
* Notes as Python: extrapolated > 200 -> "start extrapolated over N bp (start region not
  shared)"; partial alignment notes; component notes.
* Other components: PORT of _tie_component, with project() between a member's frame and the
  founder's frame done through the member's own coord map (members of that component carry
  founder coordinates).
* Unplaced sequences: PORT (k-mer voting against the closest placed outputs, top 3, k=15 then
  k=11/min_votes=10; else strand by relative_strand vs backbone profile if strong, cut 0).
* Then _check_starts and _flag_inversions (PORT).

## Circular pairwise aligner (align.hpp)

align(ref_frame, query, opts) -> PairAln. Both circular; ref is fixed; query is tried on both
strands. Designed for mitochondrial genomes (15-20 kb) from near-identical to ~0.3 Mash
distance (deep vertebrate divergence), with indels, a variable control region and possibly a
partially inverted segment in the query.

1. Seeds: for k in opts.ks (default {15, 11}): k-mers unique in ref (circular, skipping N) and
   unique in the query strand; anchor = (ref pos, query pos). For each strand, vote on the
   circular diagonal (q - r mod Lq) as in kmers.frame_offset (bins of 64 bp, +-1 bin smoothing)
   to get the rough rotation; strand = the one with more votes. Accept this k if the winning
   bin has >= opts.min_votes (20) votes; else try the next k; none: not aligned.
2. Rotate the oriented query so its position homologous to ref 0 is first (q0 from the votes),
   which makes the two sequences roughly collinear from position 0. Keep the anchors (of the
   chosen strand, transformed to rotated coordinates).
3. Merge overlapping anchors on the same diagonal into exact-match segments, then chain
   segments (minimap2-style DP: score = matched bases - gap cost (0.01*k*|dr-dq| + 0.5*log2
   |dr-dq|), lookback 50 segments, max gap 5000 bp), on the linear rotated coordinates. Take
   the best chain. Trim overlaps between consecutive chain segments.
4. Fill each gap between consecutive chain segments with global affine DP (Gotoh; match 2,
   mismatch -4, gap open -4, gap extend -2; N mismatches everything), banded around the
   diagonal (band = |dr-dq| + 64) when the rectangle exceeds 4e6 cells; gaps whose banded
   area exceeds opts.max_dp_cells (5e7) are left unaligned. The junction gap (after the last
   segment, wrapping around to the first) is aligned the same way as one gap: ref tail + ref
   head vs query tail + query head (both circular), so no alignment is lost at the cut.
5. Clean-up: in the final alignment, unmap stretches with poor support: slide a window of 64
   aligned columns; windows with identity < 0.5 are unmapped (removes chance alignments in
   regions with no homology, e.g. across an inverted segment or a non-homologous control
   region).
6. Return: strand, the map qmap[p] (p = position in the ORIENTED, UNROTATED query; value =
   ref position or -1), matches, mismatches, inserted/deleted bases, identity = matches /
   (matches + mismatches + inserted + deleted), aligned = mapped query bases, aligned_frac,
   k used, number of chain segments, votes.

## Threads

-t N: distance matrix rows, the R relative alignments of one sequence, and the per-sequence
checks (_check_starts, _flag_inversions) are parallel. Results must not depend on N.

## CLI

pandia-cpp -i FASTA -o PREFIX [-t 4] [-k K] [--sketch S] [--ladder branch|height|mean]
 [--order tree|input] [--start seed|anchor|ref:NAME|motif:FASTA] [--no-snap] [--snap-max 100]
 [--relatives 4] [--min-identity 0.5] [--min-aligned 0.5] [--no-components]
 [--no-conserved-origin] [--start-check-bp 250] [--output-order input|tree] [-v] [--version]
Exit 0 on success; 2 if some sequence could not be placed (like Python); 1 on error.
check_prefix: same rules as Python.

## Files

src/seqio.{hpp,cpp}   FASTA I/O (zlib), revcomp (IUPAC), rotate, acgtn
src/kmers.{hpp,cpp}   port of kmers.py
src/tree.{hpp,cpp}    port of tree.py
src/align.{hpp,cpp}   circular pairwise aligner
src/pipeline.{hpp,cpp} placement, cut, checks, report
src/main.cpp          CLI
src/util.hpp          logging, thread pool helper
Makefile              g++ -O3 -std=c++17 -pthread -lz; `make test`
tests/                C++ unit tests (no framework) + python comparison scripts
