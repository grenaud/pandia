# Pandia 2.0.0: in-house pangenome graph (design)

Developed on branch `graph` as 0.2.0-dev (the version named below) and released as 2.0.0.

Goal: the method of Pandia 0.1.0 (progressive variation graph, genomes added in
guide-tree order, start projected through the graph paths) implemented as small, fast,
self-contained C++17 (standard library + zlib; no vg, no Python, no external program).
Speed matters: the target is well below circuclust.

**What this version is.** A real variation graph: nodes carry sequence, edges join them, every
placed genome is a path through the graph. Each new genome is aligned to the GRAPH (all
variation added so far between two anchors), not to a single relative, and its differences are
added to the graph (as `vg augment` does). The start is a graph position projected onto every
path, with 0.1.0's rules (snap to a node shared by the most paths, extrapolation, components).
Output includes the graph as GFA 1.0 with one P-line per genome.

**What is reused from branch `cpp` unchanged** (exact ports of 0.1.0, unrelated to the graph):
FASTA input and working sequences (seqio), k-mer profiles, Mash distances, NJ tree,
ladderization and order (kmers, tree), conserved origin of the seed, frame_offset k-mer voting,
the k-mer checks (_check_starts, _flag_inversions, kmer_cis/trans/agrees), report/run.json
writing, the circular pairwise aligner (align.cpp, used here only to find the strand, the
component and ANCHORS for the graph alignment), rng.hpp, CMake/CI.

**What is removed**: the coordinate maps (`coord_i`, keep_collinear, project_to_member,
member_to_founder, coverage/snap/core_anchor over backbone coordinates, dump_maps). They are
replaced by the graph and by direct ports of 0.1.0's graph code (graph.py: PathIndex, project,
relative_strand, _longest_minority_run; pipeline.py: _cut, _coverage, _core_anchor, _snap,
_tie_component, _project_members, _path_components).

## 1. Data structures (cpp/src/graph.hpp, graph.cpp)

Construction graph: **one node per base** (as SPOA/abPOA), directed, all paths forward.
- `struct Base { char c; }` plus edges in a compact adjacency store (most bases have exactly one
  successor and one predecessor: store up to 2 inline, spill to an overflow vector). Every
  edge has a flag `closing` (see below).
- `int add_base(char c)`, `add_edge(a, b, closing)`, `succ(a)`, `pred(b)`.
- Paths: `std::vector<int> steps` per placed genome (base ids), circular: step i is followed by
  step i+1, the last by the first (a CLOSING edge). Invariant P: a path spells exactly the
  genome's FRAME (its working sequence, oriented and rotated as placed), visits each base at
  most once, and consecutive steps are joined by an edge.
- Invariant D: the graph without closing edges is acyclic (every frame starts at the start of
  the graph and alignments only move forward, so the junction of the circle is always a closing
  edge). Topological order (Kahn, ties by base id) recomputed after each augmentation, O(V+E);
  `rank[b]` = index of base b in that order.
- Components: each founder (the seed, and every genome that founds a new component) starts a
  disconnected sub-graph. `comp[b]`.

Memory target: mitogenomes trivial; bacteria (Mb) must still work (compact edges, int32 ids).

## 2. Seed and new components

Seed: frame = working sequence rotated by conserved_origin (as 0.1.0 and `cpp`). Its bases are
added as a chain with a closing edge last -> first. A genome that founds a new component (no
usable alignment, `--components`): frame = _kmer_frame against its closest placed frame (as
0.1.0), added as its own chain. Notes and log lines as 0.1.0/`cpp`.

## 3. Adding a genome (place)

1. Relatives, strand, component, usable/partial/found decision, retry with relatives R+1..2R,
   `passes`, `min_k`: exactly as branch `cpp` (Runner::place), aligning the query to the
   PATH SEQUENCES (= frames) of the R nearest placed genomes with align_circular.
2. Anchors. From every usable alignment in the chosen component and strand, take runs of
   >= `anchor_min` (default 12; tune) consecutive query positions that are mapped to
   consecutive relative positions with identical bases (qmatch == 1). Each base of a run gives
   an anchor (graph base = relative's path step at that position, query position). Closer
   relatives take precedence; drop anchors that conflict with an already taken one (same query
   position or same graph base).
3. Rotation into the graph frame. Let G0 be the first base of the component founder's path.
   For an anchor (b, p) from relative r, d = (pos of b in r's path - pos of G0 in r's path) mod
   L_r (relatives that do not visit G0: use their path position 0). q0 = (p - d) mod Lq from
   the anchor with the smallest d of the closest relative that has anchors. The query frame is
   the oriented query rotated by q0; anchor query positions become p' = (p - q0) mod Lq.
4. Chain. Keep the anchors that form the highest-scoring chain increasing in both rank[b] and
   p' (run-level LIS/DP weighted by run length; runs that cross the circular junction in
   either coordinate are split there).
5. Fill. Align the query to the graph piece by piece with partial-order (POA) dynamic
   programming, affine gaps, scores as align.cpp (match 1, mismatch -1, gap open -2, gap
   extension -1; N mismatches everything):
   - between consecutive chained anchors (b1,p1) -> (b2,p2): query[p1+1 .. p2-1] against all
     graph bases on paths from b1 to b2 (bases with rank between rank[b1] and rank[b2] that
     are reachable from b1 and reach b2; global in both). Adjacent anchors (b2 a successor of
     b1, p2 = p1 + 1) need no DP.
   - before the first and after the last anchor: global in the query, free in the graph
     (the path may start after / end before the graph's ends), restricted to a window of
     bases of rank within (query gap length + pad) of the anchor.
   - large pieces (cells > band_threshold): band around the line from (b1,p1) to (b2,p2), with
     the longest-path distance from b1 as the graph coordinate, width pad + |length
     difference|; pieces above max_dp_cells are left unaligned (insertion + skipped bases).
   The DP must be fast: contiguous score rows, int32 scores, no per-cell allocation, reuse of
   buffers between pieces; SIMD is optional (striped or anti-diagonal), only if profiling shows
   the DP dominates.
6. Clean-up. Unrelated stretches must not be forced into homology: run align.cpp's two-state
   clean-up (homolog vs chance, calibrated_model) on the alignment columns of the whole query
   (factor it out of align.cpp as a function on columns); columns labelled chance become an
   insertion of the query bases plus skipped graph bases.
7. Augment. Walk the final alignment: a query base aligned to a graph base with the same
   letter reuses that base; any other query base (mismatch, insertion, chance) becomes a new
   base; consecutive path bases are joined by an edge (added if missing); the last is joined
   to the first by a closing edge. Append the path. Recompute topological order.
8. Statistics for the report: identity = matches / (matches + mismatches + inserted +
   deleted bases) over the graph alignment (deleted = skipped graph bases between used ones,
   outside the free ends); aligned_frac = query bases in match/mismatch columns / Lq.
   Log line as `cpp` (identity, aligned %, passes).

## 4. Start, projection, components (port of 0.1.0 _cut on the graph)

After all genomes are placed, compact the construction graph into GFA nodes: maximal
non-branching runs of bases (one successor, whose only predecessor is the current base, not
across a closing edge, not across any path's first base), then chop nodes to at most 32 bp
(as 0.1.0's `vg mod -X 32`). Node ids 1.. in topological order. Paths become node lists, all
'+'. PathIndex (starts, length, once) as graph.py. Since the frame of each genome is known,
`locate` is not needed: path coordinate x of genome i = frame position x, and the input
coordinate follows from (strand_i, rotation_i) exactly (path_to_input / input_to_path).

Then port, function by function, 0.1.0's: _path_components, largest(), the four start modes
(seed, ref:NAME, anchor via _core_anchor, motif via align_motif on each candidate founder's
path sequence), _coverage, _snap (snap_max, log lines), _project_members with graph.project
(relative_strand, _longest_minority_run, nearest usable node, extrapolation, notes > 200 bp),
_tie_component (k-mer voting against reference outputs, projected inside the component through
the graph), unplaced sequences (k-mer voting only), kmer_cis/trans/agrees, _check_starts,
_flag_inversions. Report columns and notes as 0.1.0 (`cpp` already writes them; shared_bp,
extrapolated_bp, inversion_bp come from the projection again).

## 5. Outputs

As `cpp`, plus `PREFIX.gfa` (H, S, L, P lines; P-line name = sequence name, steps "id+",
overlaps "*"). run.json: "pandia_version": "0.2.0-dev", "implementation": "graph",
graph size (nodes, edges, total bp).

## 6. Tests (ctest)

- test_graph: (a) POA DP against brute force on small random DAGs (best score over all
  source-to-sink paths with Gotoh pairwise alignment == DP score); (b) invariants P and D after
  every augmentation in simulated runs; (c) re-adding a genome already in the graph gives an
  all-match path equal to its existing path; (d) a SNP / insertion / deletion / inversion /
  duplicated region each produce the expected bubble.
- test_pipeline (adapted): truth start error 0 and correct strands on simulated sets, thread
  invariance (-t 1 vs -t 4 identical outputs including the GFA), components, motif/ref/anchor.
- example_apes6 (truth table). example_apes6_identical is replaced by a determinism check
  (two runs, identical outputs).
- The GFA must load in vg/odgi if those tools are available (optional, not in CI).

## 7. Benchmark

bench/run_benchmark.py tool `pandia_graph` (binary from env PANDIA_GRAPH, default
cpp/bin/pandia). Same 142 main cases and 80 held-out cases: orientation accuracy, start error,
weighted column entropy, wall time and peak memory, against 0.1.0 (Python/vg, bench_runs/full_v3),
MARS, circuclust and anvi'o.

## 8. Graph core as implemented (graph.hpp/.cpp, poa.hpp/.cpp): API and deviations

API (documented in the headers): `Graph::add_founder(frame)` -> path id (new component);
`Graph::align(frame, anchors, PoaOpts)` -> `GraphAln` (columns in frame order, column classes,
homologous/chance labels, identity, aligned_frac, work counters); `Graph::augment(frame, aln)`
-> path id; `Graph::check(frames, &err)` (invariants P and D); `Graph::compact(32)` ->
`CompactGraph` (node sequences, edges, paths as node lists with start coordinates, base ->
node/offset); `write_gfa(cg, names, file)`. `pair_anchors(steps, PairAln, min_run, out)` turns
one align_circular result into anchors (section 3.2, before the rotation of 3.3). `PoaDP` is
the DP engine on an explicit DAG piece (`LocalDag`), exposed for the brute-force tests.
align.cpp's clean-up is factored out as `clean_circular(classes, AlignOpts, labels)`;
align_circular calls it and its results are unchanged (test_align, example_apes6_identical).

Deviations from the sections above, with the reasons:
- Topological order (1): Kahn with a FIFO queue, one component after the other, sources by
  increasing base id, instead of ties broken by base id (a heap). Deterministic, O(V+E) without
  the log factor, and it keeps components contiguous and parallel branches interleaved by
  distance, so the rank window of a piece stays close to the piece.
- Band (3.5): per base, the query offsets consistent with its shortest and longest distances
  from the left anchor and to the right anchor (their intersection, or their hull when the
  query has an indel relative to every path), +- band_pad. The single line with the longest-path
  distance and width pad + |length difference| becomes very wide (and slow) as soon as one
  genome carries a long insertion in the piece, whereas this band stays narrow on either branch.
  Widening (added after review): when a piece holds a bubble whose branches differ in length
  and the query has its own indel in the same piece, the intersection is non-empty but offset
  by the indel and excludes the true alignment; band_pad cannot recover it (reviewer's scenario:
  A, B = A + 1 kb insertion, C = A at 1% + 300-bp insertion in the same piece: 597 bases of
  same-letter homology missed, 0.944 aligned, with pad 16 or 256). Between two anchors, the
  piece is therefore redone once with the hull of the two ranges (+- pad, within max_dp_cells)
  when no path fits in the band, when the banded optimum passes through a cell on a band edge
  (inside [0, m]), or when it scores below 0.5 * match per query base (kWidenPoor; the scenario's
  piece scored 0.46 per base banded, 0.77 with the hull, and did not touch the band edge); the
  hull alignment is kept only if it scores >= 20 more (kWidenGain), so that alignments of equal
  score with other tie-breaks do not change the graph. GraphAln::pieces_widened counts the
  replacements. Scenario: 4 missed, 0.980 aligned, as unbanded (4.5M cells vs 11.2M
  unbanded); tests/test_graph.cpp (e). Always using the hull is worse on real data (reviewer:
  emp_tetrapoda graph 134.5 -> 144.3 kb, mean aligned_frac 0.981 -> 0.976): on 7 benchmark
  cases (3432 eligible pieces) the hull scored better in only 4 pieces (2 by >= 20), so the
  differences come from tie-breaks. Cost of the extra DP: +20% DP cells and +7% run time on
  emp_tetrapoda and emp_sarcopterygii (18.7 -> 20.0 s, 19.3 -> 20.7 s at -t 4); 1 piece replaced
  in each. Limitation: with band_pad 256 (not the default 64) the scenario's poor alignment is
  still not caught.
  A piece with no path inside its band (after widening) is left unaligned, like one above
  max_dp_cells.
- Free ends (3.5): the window is the set of bases within (query gap + end_pad) of the anchor in
  GRAPH DISTANCE (shortest path), not in rank, since many parallel branches make ranks grow
  faster than distances. With a free start, no deletion is charged before the first used base.
- Chain (3.4): rank order does not imply a path (anchors from relatives that took different
  branches of a bubble). After the LIS, consecutive runs that are not connected in the graph are
  resolved by dropping the shorter run (repeatedly). The LIS uses a Fenwick tree (O(R log R)).
- Anchor trimming (new, PoaOpts::anchor_trim = 3): 3 bases are removed from each end of every
  chained run so that the DP, not the relative's route, chooses among the branches next to a
  variant. Without it two genomes sharing a variant could create two routes with the same
  spelling (redundant bubbles): in the tests, 4 and 87 steps of re-added genomes took such an
  equivalent route; with it, none. Cost: ~10-20% more DP cells.
- Clean-up (3.6): pieces left unaligned have class -1 (forced chance) and are excluded from the
  statistics, as align.cpp's BREAK columns; augment turns them into new bases like any chance
  column.
- Augment (3.7): a query base reuses an aligned graph base with the same letter, also N (scored
  as a mismatch in the statistics), so N stretches do not create parallel N branches.
  Defensive check: reused bases must be strictly increasing in rank (always true for alignments
  made by align(); keeps P and D for any input).
- Test (c) (section 6): re-adding a genome gives an all-match path and leaves the graph
  unchanged; equality with its existing path is required on the substitution-only run. With
  indels, a graph can contain two routes with the same spelling (e.g. a deletion in a
  homopolymer placed at two offsets by two genomes), so equality is reported, not required
  (0 differing steps with anchor_trim = 3 in the default run).
- DP speed (3.5): no SIMD. The row recurrence is branch-free with a per-letter score profile and
  separate (vectorizable) gather passes over the predecessors; one predecessor per base is the
  common case. ~4.5 ns/cell on long single-predecessor rows, ~10-12 ns/cell on short or
  multi-predecessor rows (test machine, Xeon 2.3 GHz). Measured (tests/test_graph.cpp --speed,
  16.5-kb genomes, anchors from align_circular to the 4 closest placed genomes): 100 genomes at
  1-10% divergence: 5.3 ms align + 1.3 ms augment per genome, 176k DP cells; 50 genomes at
  20-30%: 36.7 ms + 2.3 ms, 2.8M DP cells. The 4 pairwise alignments that give the anchors cost
  more (23 and 51 ms per genome). 2-Mb genomes: ~0.4 s per genome (align + augment).

## 9. Pipeline on the graph as implemented (pipeline.cpp): deviations

Sections 2-5 are implemented in cpp/src/pipeline.cpp; the coordinate maps of 1.0.0
(keep_collinear, project_to_member, member_to_founder, map-based coverage/snap/core_anchor,
dump_maps) are removed. Deviations and choices, with the reasons:
- Placement decision (3.1): usable alignments, component and strand are decided on the pairwise
  alignments exactly as in 1.0.0; the reported identity and aligned_frac are those of the graph
  alignment (3.8), and "partial alignment" (< 0.9) refers to it. If the graph alignment aligns
  less than min_aligned of the query (pairwise alignments usable but anchors that do not chain),
  the genome is treated as having no usable alignment (new component, or unplaced with
  --no-components), as Python's decision rule on its graph alignment. Not observed on the
  benchmark.
- Anchors (3.2): anchor_min = 12 (Options::anchor_min, run.json "graph_align").
- Rotation (3.3), changed after review: q0 = (p - min(d, gap)) mod Lq, where p and d are those
  of the anchor with the smallest d and gap is the number of query bases between p and the
  previous anchored query position (circularly, among the closest relative's anchors). The
  designed q0 = p - d extrapolates back from the first anchor after G0 by its full distance: a
  query lacking the sequence just after G0 (a fragment, a partial genome, a deletion) was cut d
  bases inside its own homologous sequence, those bases sat at the head of the frame out of
  collinear order and were added to the graph as new bases. Reviewers' cases: apes6 plus
  GU189665.1[5000:15000] 59.7% aligned (4 kb of an exact copy added as new bases) -> 100%;
  plus GU189665.1[3000:3150] identity 0.83 -> 1.0; sim_n50_d0.1 with 3 kb deleted after G0:
  76.1% -> 97.9% aligned. For a complete genome gap >= d, so the rule is unchanged except where
  anchors are sparse next to G0. tests/test_pipeline.cpp ("fragment frag7k": 57% -> 100%).
  The rotation is taken from the closest relative WITH ANCHORS WHOSE PATH VISITS G0 (else, as
  designed, the closest relative with anchors, d counted from its path position 0). Reason:
  once a genome lacking the region after G0 starts its path after the gap (the clamp above), a
  complete genome whose closest relative it is would be rotated to that relative's path start,
  ~2 kb after G0, and its own copy of the region would sit at the tail of its frame.
  emp_suina_shift_partial_r1 (MW534270.1 lacks 2082 bp after G0 next to its partial
  inversion): with the clamp alone AP003428.1 fell from 99.6% to 89.8% aligned; with both
  changes it is 97.4%, GU147934.1 rises from 80.8% to 88.9%, the mean over the 8 genomes from
  0.896 to 0.906 and the graph shrinks from 32.5 to 31.2 kb; starts unchanged.
- Anchor fallback (new). The anchors of a query position come from the closest relative that
  has one there, so a query can get anchors on two branches of a bubble that no path joins: e.g.
  emp_suina_shift_partial_r4, where a genome with a partial inversion (MW534270.1) had its copy
  of the region next to the inversion added as new bases; its close relative GU147934.1 (99.9%)
  took anchors on that copy from MW534270.1 and, where MW534270.1 is inverted, on the seed's
  copy from the seed; the chain kept one branch and 919 bp were left as chance. When >= 100
  anchored query positions end up outside homologous match/mismatch columns, the query is also
  aligned with the anchors of each relative alone (in parallel; the graph is const), and the
  alignment with the most homologous matches is kept (ties: all anchors first). GU147934.1: 94.4%
  -> 100% aligned. Measured with -v: triggered for 3 genomes (2 replaced) in
  emp_suina_shift_partial_r0, 3 (1) in emp_suina_shift_partial_r4, 3 of 136 (3) in
  emp_sarcopterygii_shift_r0, none in sim_n10_d0.4, sim_n50_d0.3 and emp_mammals22; the extra
  graph alignments are cheap (tens of ms).
- Notes and log messages: those of 1.0.0 for placement ("founded a new component (no usable
  alignment: ...)", "partial alignment (...)"), those of 0.1.0 where they refer to the graph:
  "no node shared with the backbone", "graph component N: start tied to the reference component
  by k-mer voting (lower confidence)", "its graph component could not be related to the
  reference component", "start moved N bp to the nearest node shared by the most sequences".
- Path components (4, _path_components): the graph component of every path (Graph::path_comp;
  components never merge, since a genome is aligned only to its own component), labeled in the
  order of their first member in progressive order, as Python's labels.
- Projection (4, graph.project): ported on the compacted graph. Every path visits a node at
  most once and on the forward strand, so relative_strand is always '+' (disagree_bp = 0) and
  _longest_minority_run is 0; shared_bp = bp of the backbone nodes the path visits. ref:NAME
  uses NAME's own path as the backbone (as Python), so 1.0.0's special case for a reference that
  is not a component founder is gone.
- _coverage, _core_anchor, _snap: Python's, per node of the backbone path (coverage = number of
  good paths visiting the node). With --start seed, the snap keeps 1.0.0's preference for RUNS
  (kSnapRun = 4 bp, kSnapPenalty = 20 bp per missing base), on nodes: a run is a stretch of
  consecutive max-coverage backbone nodes that every path visiting them also traverses
  consecutively. Reason: with Python's rule, in divergent regions the start often stays in a
  1-3 bp node shared by all paths only by chance (clades joined with an indel placed
  differently) and is projected off in some genomes: 7 simulated benchmark cases had start
  errors of 3-39 columns (e.g. sim_n10_d0.1_shift_r3: one genome 39 columns off; with the rule:
  0). ref:/motif: keep Python's rule exactly (tests/test_pipeline.cpp checks it).
- Fragments in the snap and the core anchor (new, after review; also in 0.1.0 and 1.0.0): the
  paths whose nodes shared with the backbone path cover less than half of the backbone's length
  are left out of the coverage used by the snap (all modes) and by --start anchor (all members
  are used if none is left). Python's good set (aligned_frac >= 0.9) keeps a fully aligned
  150-bp fragment, and the nodes shared by the most paths are then inside the fragment: one
  fragment moved the start of every genome by 2.6-7 kb (apes6 plus GU189665.1[3000:3150]:
  "start moved 2667 bp"; with --start anchor the start moved likewise). Test: "fragment
  frag300" in tests/test_pipeline.cpp (the start moved 7.6 kb before).
- --start motif: align_motif on the path sequence of each candidate backbone (one per component)
  with 1.0.0's significance test against shuffled motifs, instead of vg giraffe on the graph.
  After review, N (in the motif or the sequence) scores 0 in align_motif instead of a mismatch,
  consistent with the significance floor, which counts only non-N motif bases: a 60-bp homolog
  with 20 internal Ns scored 4 and was rejected as not above chance (also in 1.0.0).
- Components that cannot be tied to the reference (new, after review; 0.1.0 and 1.0.0 leave all
  their members unrotated): a component of two or more sequences whose start cannot be tied to
  the reference component by k-mer voting is projected through its own graph from its
  founder's input start (as --start seed, without snap). Its members keep placed=False (exit
  status 2) but get their component number and the note "graph component N could not be
  related to the reference component; rotated to the start of its founder X (consistent within
  the component only)"; they are skipped by the k-mer rotation of unplaced sequences. A single
  unrelated sequence is handled as before. Reviewers' cases: two copies of a 5-kb plasmid (one
  rotated, reverse-complemented, 5% divergent) next to apes6 came out unrotated and in opposite
  orientations; with --start ref:rand16k (an unrelated 16-kb sequence) all six apes were left
  unrotated, now they come out as with --start seed. Test: "unrelated component" in
  tests/test_pipeline.cpp.
- Compaction: Graph::compact(32) (0.1.0: vg mod -X 32); the construction graph is freed after
  compaction. GFA: P lines in placement order, named by sequence name; run.json adds
  "implementation": "graph", options "graph_align" and "graph": {nodes, edges, bp, paths}.
- Tests (6): test_pipeline checks the GFA (every path spells a rotation of its sequence or of its
  reverse complement, links between consecutive steps, increasing node ids), thread invariance
  of FASTA, report and GFA, and start errors of 0 ancestral bp on its simulated sets in every
  start mode. example_apes6_identical (byte identity with 1.0.0's article build) is replaced by
  example_apes6_threads (-t 1 vs -t 4: identical FASTA, report, GFA, tree, order, distances).
  Regression tests for the review fixes (each fails on 887c6d7): fragments lacking the sequence
  after G0 and short fragments (test_pipeline), an unrelated two-member component
  (test_pipeline), a motif with internal Ns (test_pipeline and test_align).
