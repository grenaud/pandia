# Pandia: C++ sources (developer notes)

This directory holds the sources of Pandia 2.0.0, a self-contained C++17
program that depends only on the C++ standard library and zlib, built around an in-house
variation graph (DESIGN_GRAPH.md). Installation, usage, options and output files are
described in the [top-level README](../README.md).

## Layout

| Path | Content |
|---|---|
| `src/main.cpp` | command line |
| `src/pipeline.{hpp,cpp}` | progressive graph construction, start projection through the graph paths, checks, report |
| `src/graph.{hpp,cpp}` | variation graph: one node per base during construction, paths, augmentation, compaction, GFA output |
| `src/poa.{hpp,cpp}` | anchor-chained partial-order alignment of a genome to the graph |
| `src/align.{hpp,cpp}` | circular pairwise aligner (strand, component and anchors of the graph alignment) |
| `src/kmers.{hpp,cpp}` | k-mer profiles, Mash distances, k-mer voting and checks |
| `src/tree.{hpp,cpp}` | neighbor joining, midpoint rooting, ladderization, Newick |
| `src/seqio.{hpp,cpp}` | FASTA input (plain or gzipped, zlib) and output, reverse complement, rotation |
| `src/util.{hpp,cpp}` | logging, thread helper |
| `src/version.hpp` | the version (`PANDIA_VERSION`), the only place to change it; CMake reads it from there |
| `tests/test_align.cpp`, `tests/test_graph.cpp`, `tests/test_pipeline.cpp` | unit tests (no framework; each program runs its checks and exits with status 1 if any failed) |
| `tests/run_example.cmake` | end-to-end tests on `examples/apes6.fasta`: truth table, and identical outputs with `-t 1` and `-t 4` (CMake only) |
| `tests/kmers_cli.cpp`, `tests/*.py` | helper program and Python scripts that compare with version 0.1.0 and with simulated truth |
| `DESIGN_GRAPH.md` | design of this version (graph, graph alignment, start projection), deviations and measurements (written during development, as 0.2.0-dev on branch `graph`) |
| `tests/graph_benchmark.md`, `tests/graph_bench_*.py` | benchmark of this version against 0.1.0 and other tools |
| `DESIGN.md`, `tests/pipeline_notes.md`, `tests/integration_results.md` | design of 1.0.0 (coordinate maps, branch `cpp`), from which this version starts |
| `Makefile` | alternative to the CMake build |

## Building and testing

With CMake, from the repository root (`../CMakeLists.txt`):

    cmake -S . -B build                 # Release build by default
    cmake --build build -j              # build/pandia
    (cd build && ctest)                 # unit tests, example run, version
    cmake --install build --prefix ~/.local

`-DPANDIA_STATIC=ON` links fully statically (Linux release binaries) and
`-DPANDIA_BUILD_TESTS=OFF` skips the tests.

With make, in this directory:

    make                                # bin/pandia
    make test                           # builds every tests/*.cpp and runs tests/test_*.cpp
    make install PREFIX=~/.local        # PREFIX/bin/pandia
    make clean

Both builds compile with `-ffp-contract=off` (the Makefile adds it, with `-std=c++17` and
`-pthread`, even when `CXXFLAGS` is set; the default optimization is `-O3`): without fused multiply-add contraction, the
k-mer distances and the guide tree are identical on every platform. Results must not depend on
the number of threads (`tests/test_pipeline.cpp` checks this).

Random variates come from `src/rng.hpp`, not from the `std::` distributions, whose algorithms
differ between standard libraries (libc++ on macOS, older and newer libstdc++); `test_rng` checks
that a build gives the same numbers. `example_apes6_threads` checks that the outputs (FASTA,
report, GFA) are identical with 1 and 4 threads.
