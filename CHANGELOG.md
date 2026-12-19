# Changelog

## 1.0.0

- Pandia is now a **self-contained program**, written in C++17 (directory `cpp/`). It depends only
  on the C++ standard library and zlib and calls no external program: the vg toolkit is no
  longer needed. Build with `make` in `cpp/`; the executable is `cpp/bin/pandia-cpp`.
- The variation graph is replaced by progressive coordinate maps: each genome, in guide-tree
  order, is aligned with Pandia's own circular pairwise aligner to its closest already placed
  relatives and mapped onto the coordinates of one founder genome; the common start is projected
  through these maps.
- Unchanged from 0.1.0: k-mer distances, neighbor-joining guide tree and its order, start modes
  (`seed`, `ref:NAME`, `anchor`, `motif:FASTA`), per-sequence k-mer checks of start, orientation and
  partial inversions, and the output files (except the graph, which no longer exists).
- On the 142 benchmark cases, run time fell from 3.4 h to 2.4 min in total and peak memory to at
  most 111 MB, with every sequence correctly oriented.

## 0.1.0

- First release: Python package using vg v1.79.0 (doi:10.5281/zenodo.25398849).
