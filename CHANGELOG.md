# Changelog

## 2.0.0 (2026-12-20)

Pandia 2.0.0 returns to the pangenome variation graph of 0.1.0, now built in-house: the graph
replaces the pairwise coordinate maps of 1.0.0. Pandia remains a self-contained C++17 program that
depends only on the C++ standard library and zlib (no vg, no Python, no external program), with
the same command line and the same build (CMake or make) and prebuilt binaries for Linux x86-64
and ARM64 (fully static) and for macOS on Apple silicon.

### Method

- In guide-tree order, each genome is oriented by circular pairwise alignment to its closest
  placed relatives (as in 1.0.0), then aligned to the graph, which holds the variation of all
  genomes placed so far, by partial-order alignment between anchors taken from those pairwise
  alignments, and added to the graph as a circular path. In 1.0.0 each genome was mapped onto
  the coordinates of the founder genome through its pairwise alignments alone.
- The start is a position on the seed's path. It is moved to the nearest node shared by the
  most sequences, as in 0.1.0 (with `--start seed`, runs of shared nodes are preferred, as in
  1.0.0), and projected through the graph onto every path.
- Unchanged from 1.0.0: k-mer distances, neighbor-joining guide tree and placement order, the
  circular pairwise aligner, the start modes (`seed`, `ref:NAME`, `anchor`, `motif:FASTA`), the
  k-mer checks of orientation, start and partial inversions, the options and the exit status.
  The output does not depend on the number of threads.

### Outputs

- New file `PREFIX.gfa`: the compacted graph in GFA 1.0 (nodes of at most 32 bp, links, and one
  P line per sequence in the graph, named after it, in placement order).
- `PREFIX.run.json`: `"implementation"` is `"graph"` (1.0.0: `"pandia-cpp"`); new entries
  `options.graph_align` (the parameters of the graph alignment) and `graph` (numbers of nodes,
  edges, base pairs and paths).
- `PREFIX.report.tsv` keeps its columns, but four now refer to the graph: `identity` and
  `aligned_frac` describe the alignment of the sequence to the graph (higher than the pairwise
  values of 1.0.0 for divergent genomes, since the graph holds the variation of all placed
  relatives); `shared_bp` is the length of the backbone nodes that the sequence's path visits;
  `extrapolated_bp` is the distance from the start to the shared node it was projected from.
- Log and notes: the graph size is logged ("graph: N nodes, N edges, N bp, N paths"); notes and
  warnings about components refer to graph components ("graph component N: start tied to the
  reference component by k-mer voting (lower confidence)", "... has no usable alignment to the
  graph ...").

### Fixes (each with a regression test)

- A fragment or partial genome lacking the region at the graph's origin is no longer cut inside
  its own homologous sequence before the graph alignment (for example, a 10-kb fragment was 60%
  aligned, now 100%). This step is new in the graph version.
- Sequences whose path covers less than half of the backbone (fragments) no longer steer the
  move of the start to a shared node or `--start anchor` (one 150-bp fragment moved every start
  by 2.7 kb; also affected 0.1.0 and 1.0.0).
- A component of several sequences that cannot be related to the reference component is
  rotated consistently within itself, from its founder's start, instead of being left
  unrotated; its sequences stay unplaced, with a note (also affected 0.1.0 and 1.0.0).
- N in a `--start motif:` motif (or in the sequence) scores 0 instead of a mismatch, so a motif
  with internal Ns is no longer rejected (also affected 1.0.0).

### Benchmark

- On the 142 benchmark cases (2,850 mitogenomes), every sequence is correctly oriented. The
  comparison with MARS, circuclust and anvi'o is in the README (section Benchmark); details:
  `cpp/tests/graph_benchmark.md` and `analysis/paper_graph_results/`.

## 1.0.0

- The same results on every platform: Pandia uses its own random variates (for the calibration
  of its aligner) instead of the C++ library distributions, which differ between macOS and Linux,
  and is compiled without fused multiply-add contraction. Outputs are byte-identical to those of
  the build used for the article.
- Pandia is now a **self-contained program**, written in C++17 (directory `cpp/`). It depends only
  on the C++ standard library and zlib and calls no external program: the vg toolkit is no
  longer needed.
- Build with CMake from the repository root (`cmake -S . -B build && cmake --build build`, tests
  with `ctest`, `cmake --install`) or with `make` in `cpp/`. The executable is named `pandia`
  (`build/pandia` or `cpp/bin/pandia`). Prebuilt binaries are provided for Linux x86-64 and
  ARM64 (fully static) and for macOS on Apple silicon, each with a SHA-256 checksum.
- The variation graph is replaced by progressive coordinate maps: each genome, in guide-tree
  order, is aligned with Pandia's own circular pairwise aligner to its closest already placed
  relatives and mapped onto the coordinates of one founder genome; the common start is projected
  through these maps.
- Unchanged from 0.1.0: k-mer distances, neighbor-joining guide tree and its order, start modes
  (`seed`, `ref:NAME`, `anchor`, `motif:FASTA`), per-sequence k-mer checks of start, orientation and
  partial inversions, and the output files (except the graph, which no longer exists).
- On the 142 benchmark cases, every sequence is correctly oriented, with a fraction of the run
  time and memory of 0.1.0.

## 0.1.0

- First release: Python package using vg v1.79.0 (doi:10.5281/zenodo.25398849).
