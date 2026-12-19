# pipeline.cpp / main.cpp: Python behaviors not ported 1:1

Reference: `src/pandia/pipeline.py` and `cli.py`. Everything not listed here is a line-by-line
port (same arithmetic, thresholds, tie-breaking, notes and log wording). The distance matrix, the
tree and the order (`.distances.tsv`, `.tree.nwk`, `.order.txt`) are byte-identical to
Python's on the benchmark cases checked (e.g. emp_mammals22_shift_rc_r0).

## Replaced by design (the vg graph)

| Python | pandia-cpp | Why |
|---|---|---|
| `_progressive`: batches of up to 8 queries per index build, deferral of poor batch members, `_haplotype_subset` (16 nearest paths), giraffe retry ladder of minimizers (19/5 → 15/3 → 13/2), `_prerotate` second pass, giraffe failure handling | Strictly sequential placement: each sequence aligned to its R = `--relatives` nearest placed frames (by D, ties by index), in parallel; one retry with relatives R+1..2R if no alignment is usable (DESIGN.md) | No graph index to amortize; nothing to defer since every sequence sees all placed ones |
| `passes` = giraffe calls | number of pairwise alignments done (relatives incl. the retry) | DESIGN.md |
| `min_k` = minimizer k of the chosen alignment (19/15/13); founders: smallest k tried | `k_used` (15 or 11) of the closest usable relative; founders: smallest `k_used` among their seeded alignments, else min(`AlignOpts::ks`) | No minimizer ladder |
| founder coordinates of a new sequence: its one giraffe alignment to the graph | DESIGN.md says "closest relative first, the next ones fill the gaps"; implemented as a weighted vote per position over the usable relatives (same component and strand): each relative that maps p proposes the founder coordinate of its aligned base, with weight 1 / (D + 0.01); the largest total weight wins, ties to the closest relative. Then duplicate coordinates are dropped (the closer relative's position kept) and the map is made circular collinear, like a graph path: only the longest circular-increasing subsequence of mapped positions is kept (`keep_collinear`, read from an anchor in the longest run of consecutive coordinates) | A pairwise alignment of divergent sequences misplaces an indel now and then (a stretch of tens to hundreds of bases shifted); independent alignments to the other relatives rarely repeat the error. sim_n10_d0.4_shift_rc_r4: map correctness of the 4-sequence clade that inherited such an error 0.84-0.89 → 0.91-0.94. Per-position voting let neighbors come from relatives whose indels are placed differently, so maps crossed themselves (48 of 50 maps on sim_n50_d0.3_shift_r1, 117 of 123 on tetrapoda); the positions in crossings were mostly wrong (42-58% correct vs 91-94% overall). Collinearity removes them: sim_n50_d0.3_shift_r1 wrong positions 65,604 → 63,321, mean map correctness 0.914 → 0.916 (with the other fixes of this round) |
| `identity` = vg's identity of the one graph alignment | composite (over the positions of the final map): matches of the positions each relative supplied / (those columns + each relative's gap columns `ins + del` scaled by the fraction of its aligned bases it supplied); equals the relative's identity when one relative supplies everything | The map is a composite of several pairwise alignments. Values are lower than vg's (vg's identity ignores soft clips and counts differently) |
| `aligned_frac` = giraffe aligned bases / length | positions of the final map (after the duplicate and collinearity passes) / length | DESIGN.md |
| founded component: "found" also when the best alignment is usable but < min_aligned | the same rule is kept, but it cannot trigger: an alignment is usable only if its own aligned_frac >= min_aligned, and the composite covers at least as much | — |
| `found` message `why` = vg summary of the best giraffe attempt | the best pairwise attempt by `_better`'s order (identity >= min_identity, then seeded, then aligned bases; ties: closer relative); "no alignment" when no attempt had seed evidence | — |
| `locate` path ↔ input; "path mismatch" note | not needed: each frame stores its strand and rotation, `path_to_input`/`input_to_path` use them directly | The frame is built from the input, it cannot mismatch |
| `_path_components` (paths sharing a node) | component = the founder the sequence was placed under; components never merge | No graph; a sequence joins one component (most aligned bp among its usable alignments) |
| `graph.project` over shared single-copy nodes (`relative_strand` of the paths, nearest usable node start/end) | per base on the coordinate maps (`project_to_member`, `member_to_founder`): nearest mapped coordinate at or before cB vs after it, ties backward, signed distance `(cB - c + LB//2) % LB - LB//2`, same as Python's `e` | All frames of a component share the founder's orientation, so the projected strand is always '+' |
| `shared_bp` = bp of shared single-copy nodes | number of the member's positions with a founder coordinate | — |
| `_coverage` per backbone node | per founder coordinate: a member covers c if it maps a position to c **and its base equals the founder's base** (N excluded). DESIGN.md says "whose map contains that coordinate"; that version moved the start by 0-5 bp on every dataset where Python moved it by hundreds (animals10: 802 bp), because almost every aligned column is "shared by all". In vg a path shares a backbone node only where it spells the same sequence, so the identity version is the faithful per-base equivalent | — |
| `_snap`: nearest base of any node with maximum coverage (1-bp nodes included) | `--start ref:`/`motif:` (the user chose the start): Python's rule per base, i.e. stay if cB has maximum coverage, else the nearest max-coverage coordinate, whatever its run length (ties: the first coordinate). `--start seed`: nearest max-coverage coordinate with a preference for RUNS: consecutive max-coverage coordinates that every good member maps collinearly with identical bases (the analog of a node, or adjacent nodes, shared by all). Cost = circular distance + 20 bp per base the run is shorter than 4 (so a 4-bp run up to 60 bp farther beats a 1-bp one). The run preference was tuned on seed-mode data only and is not applied to user-anchored starts: there it moved a motif start that already had maximum coverage by 6-8 bp, and a ref: start 4 bp instead of Python's 1 bp | A 1-bp column shared by all is fragile without the graph: in divergent regions a member whose pairwise map places an indel differently (often an equally good placement) matches the founder's base there by chance (~1/4) and its start is projected that far off. 80 simulated cases: sequences > 10 columns off 5 → 0 (Python 0), mean start error 0.160 → 0.025 columns (Python 0.095). See integration_results.md |
| `_core_anchor`: longest node with max coverage, ties first in path order | nodes rebuilt from the maps: the founder's 32-bp grid from its coordinate 0 (`vg construct` / `vg mod -X 32`), split wherever a member leaves or rejoins the founder's sequence (substitution, insertion, deletion); the longest max-coverage node, ties the first; no node spans coordinate LB-1 → 0 | Node boundaries produced by alignment choices inside vg (e.g. two adjacent indels merged) cannot be reproduced exactly |
| `_motif_coord`: giraffe of the motif on the whole graph; the backbone touched by the most aligned bases; "motif does not align to the graph" if giraffe does not map it | `align_motif` against every component founder's frame; best score wins (ties: first component). The hit must be above chance: score >= max(best score of 20 shuffled copies of the motif against the same frame + 6, 0.2 × match × non-N motif bases), else "motif does not align to the graph" (same message as Python; a warning gives the scores) | DESIGN.md. align_motif accepts any positive score, and an unrelated motif of up to ~100 bp almost always scores a few points against both strands of a 16 kb circle: random 60-mers were accepted 6 times out of 6 and silently rotated every genome to an arbitrary place. With the rule: 0 of 480 random 25-40-mers accepted; homologous 40-mers at 0.2 subst./site: 33 of 40 accepted |
| `--start ref:NAME`: B = NAME's own path, coverage and snap in NAME's coordinates | cB = NAME's input 0 carried into its founder's coordinates (`member_to_founder`); coverage and snap in founder coordinates; NAME itself is projected in its own frame (cut = its input 0) unless the snap moved the start | Projecting NAME through its own map could land a few bp off when its input 0 lies in an insertion relative to the founder |
| graph sequence `graph_seq` (IUPAC resolved by context) for vg, `vg_safe` (U → N) for k-mers | `acgtn` (U → T, other non-ACGT → N) for everything: profiles, conserved_origin, alignments, frame_offset, checks and `_flag_inversions` | DESIGN.md. Differences only for U and IUPAC codes; Python's `_flag_inversions` runs on the raw output (lowercase would be invalid k-mers there, ACGT-only here) |

## Other deviations

* **Start mode validation happens before any work.** Python raises "unknown --start mode X",
  "--start ref: sequence 'X' not found" and "motif FASTA is empty" only when `_cut` is reached
  (after the whole graph is built); pandia-cpp checks them right after reading the input, with the
  same messages. "was not placed in the graph" and "motif does not align to the graph" can only be
  known after placement and are raised there.
* **Exit codes**: 0 success, 2 if a sequence is unplaced, 1 on any error, including command-line
  errors (argparse exits with 2 on usage errors; DESIGN.md asks for 1). Usage errors print the
  usage line and `pandia-cpp: error: MESSAGE` like argparse. Runtime errors print
  `pandia: ERROR: MESSAGE` (Python prints a traceback).
* **Logging**: `pandia: LEVEL: message` on stderr (util.cpp) instead of Python's
  `HH:MM:SS LEVEL message`; the message texts are Python's. The per-sequence progress line has no
  " (batch of N)" suffix (no batches). `-vv` enables debug messages, as in cli.py.
* **check_prefix**: the `.gfa` output is not checked (pandia-cpp writes no graph). An output path
  is compared to the input with `realpath()`; a path that does not exist cannot be the input, so
  it is not compared (Python's `os.path.realpath` also resolves non-existent paths, with the same
  result).
* **run.json**: keys `pandia_version` ("0.1.0"), `implementation` ("pandia-cpp"), `options`
  (pandia-cpp's options, with every used aligner option under `align`), `elapsed_s`,
  `n_sequences`, `n_placed`, `n_flipped`, `start_snap_bp`, `n_components`, `n_start_flags`. The vg
  keys (`vg_version`, `vg_timings_s`, `n_giraffe_failures`, ...) do not exist. Layout follows
  `json.dump(indent=1)`. `align` lists the AlignOpts fields in use (including those added after
  DESIGN.md: `chain_ks`, `chain_gap_scale`, `chain_gap_cap`, `gap_ks`, `gap_depth`,
  `clean_switch`, `clean_floor_sub`, `clean_adapt`, `clean_adapt_floor`, `clean_adapt_max_run`); the unused `clean_window` and
  `clean_min_identity` are not written.
* **Threads**: the profiles, the distance matrix rows, the R alignments of one sequence and the
  per-sequence work of `_check_starts` and `_flag_inversions` run in parallel; notes and log
  lines are applied afterwards in input order, so the output does not depend on `-t`
  (tests/test_pipeline.cpp checks 1 vs 2 threads).
* **Rounding**: `int(round(x/2))` (`_check_starts`) uses `nearbyint` (round half to even, as
  Python); `int(np.median(offs))` is the mean of the two middle values truncated toward zero;
  `_tie_component`'s median uses floor division like Python's `//`.
* **Ties in `largest()`**: the key is (members, contains the seed, -smallest INPUT index), as in
  Python (the input index, not the order position).

## Known behavioral differences vs Python on the benchmark (expected, from the graph replacement)

* Where vg left the seed's start region unshared by some paths, Python's snap moved the start by
  hundreds of bp (animals10 r0: 802 bp, eutheria: 930 bp) to a node shared by all; the pairwise
  maps align that region, the seed's start column is shared and the start stays at the seed's
  input start (outputs are still consistent: `kmer_start_diff` within a few bp). Every sequence
  is then shifted by the same homologous offset relative to Python's output.
* `partial alignment` notes are rarer: the pairwise aligner maps more of each sequence than
  giraffe did (e.g. eutheria: 0 partial vs 10 in Python).

## Debugging aid

With the environment variable `PANDIA_DUMP_MAPS` set, pandia-cpp also writes `PREFIX.maps.tsv`:
one line per placed sequence (name, component, frame strand, frame rotation, relatives whose
alignments built the map, frame sequence, comma-separated founder coordinates). The integration
scripts compare these maps with the true alignment of the simulated cases.

## Resolved: spurious islands and fragile snap targets

The open problem reported earlier (sim_n10_d0.1_shift_r1: a clade 18 columns off because a
spurious 2-bp island split a 39-bp deletion and the snap picked the island; also
sim_n10_d0.4_shift_r1 and _rc_r4) is resolved by the run-based snap and the weighted vote above;
see integration_results.md for the numbers on all 80 simulated cases.
