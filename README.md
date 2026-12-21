# Pandia

[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.17.774946-b31b1b.svg)](https://doi.org/10.64898/2026.12.17.774946)
[![GitHub release](https://img.shields.io/github/v/release/grenaud/pandia)](https://github.com/grenaud/pandia/releases/latest)
[![install with bioconda](https://img.shields.io/conda/vn/bioconda/pandia.svg?label=bioconda&color=brightgreen)](https://bioconda.github.io/recipes/pandia/README.html)
[![Ubuntu PPA](https://img.shields.io/badge/Ubuntu%20PPA-grenaud%2Fpandia-E95420.svg?logo=ubuntu&logoColor=white)](https://launchpad.net/~grenaud/+archive/ubuntu/pandia)
[![License](https://img.shields.io/github/license/grenaud/pandia)](LICENSE)

Pandia rotates and reverse-complements a set of circular genomes (mitogenomes, plasmids,
bacterial chromosomes) so that they all start at the same homologous position and are in the
same orientation. Database records of circular genomes are linearized at arbitrary positions
and deposited on either strand, which breaks multiple sequence alignment (MSA). Pandia orders
the genomes with an alignment-free k-mer guide tree and builds a pangenome variation graph in
that order: each genome is oriented by its own circular pairwise aligner against its closest
already placed relatives, aligned to the graph, which holds the variation of all genomes added
so far, and added to it as a circular path. A common start is projected through the graph onto
every path, and every genome is cut at the position homologous to it. The output is a FASTA
file ready to be passed to an MSA tool, and the graph is written in GFA format.

This README describes Pandia 2.0.0, a self-contained C++17 program. It depends only on the C++
standard library and zlib and calls no external program; the graph is built in-house. Changes
between versions are listed in [CHANGELOG.md](CHANGELOG.md), and earlier versions in
[Earlier versions](#earlier-versions).

![Pandia overview in five panels. 1, Input: five genomes, A to E, drawn as bars with two marker genes; the genes lie at different positions, some point in the opposite direction (reverse strand), and one gene is split across the two ends of a record. 2, k-mer tree: a midpoint-rooted, ladderized neighbor-joining tree of k-mer distances; its leaf order, 1 to 5, is the progressive order. 3, Graph alignment: genome 4 is aligned to the graph built from genomes 1 to 3; anchors tie stretches of genome 4 to graph nodes, partial-order alignment (POA) fills the gaps between anchors against every branch of the graph, a differing base becomes a new node, and genome 4 is added to the graph as a new path. 4, Start: each genome is a path through the compacted graph; the start, at position 0 of the seed, is moved to the nearest node shared by all paths and projected onto every path. 5, Output: all five genomes begin at the same position, with both genes in the same order and orientation, as FASTA ready for MSA.](docs/overview.svg)

**Scope.** Pandia rotates, flips and writes FASTA ready for MSA; it does not compute the MSA
itself. Align its output with the tool of your choice (MAFFT, MUSCLE, Clustal Omega, ...).

## Method

1. **k-mer profiles of both strands.** Each genome is treated as circular (its first k-1
   bases are appended before k-mers are extracted) and k-mers are canonicalized (the smaller
   of a k-mer and its reverse complement), so the profile depends neither on where the record
   was cut nor on the strand it was deposited on. k is chosen from the median genome length
   (Mash rule) unless set with `-k`; inputs with a sequence longer than 500 kb use bottom-s sketches of 20,000
   k-mers.
2. **Mash distance** between every pair of profiles.
3. **Neighbor-joining** tree from the distance matrix, **midpoint rooted**.
4. **Ladderization.** At every internal node the child on the shorter branch is placed on
   the left, recursively. The left-to-right leaf order is the order in which genomes are
   placed, so each genome is placed after its close relatives.
5. **Seed.** The leftmost genome (the seed) founds the graph: its sequence becomes the first
   circular path. Unless k-mer sketches are used, this path begins at the center of the seed's
   most conserved window (the 300-bp window whose k-mers are shared by the most other genomes;
   `--no-conserved-origin` disables this). This sets the origin of the graph, not the start of
   the output.
6. **Progressive placement by circular pairwise alignment.** In tree order, each genome is
   aligned to its closest already placed relatives (by Mash distance; 4 by default,
   `--relatives`). The aligner treats both sequences as circular and tries both strands:
   k-mers unique in both sequences (k = 15, or 11 if 15 gives too little evidence) vote on
   the strand and the rotation, they are chained, and the gaps between them, including the
   gap across the circular junction, are filled by affine-gap dynamic programming; stretches
   whose similarity is no higher than expected by chance are then left unaligned. An
   alignment is used only if its identity and its aligned fraction are both at least 0.5
   (`--min-identity`, `--min-aligned`); if no alignment to these relatives is usable, the next
   closest relatives are tried once. The genome takes the strand of its closest usable
   relative.
7. **Alignment to the graph and augmentation.** Runs of at least 12 identical aligned bases in
   these pairwise alignments are anchors between the genome and the graph (closer relatives
   first). The genome is rotated into the frame of the graph, the anchors forming the best
   collinear chain are kept, and the gaps between them are filled by partial-order dynamic
   programming against all graph paths between the two anchors (affine gaps, banded for large
   gaps), so the genome is aligned to the variation of every genome placed so far, not to a
   single relative; stretches no more similar than expected by chance are left unaligned. The
   genome is then added to the graph as a new circular path: aligned bases with the same letter
   reuse the graph's bases, the others become new bases. Every placed genome is thereby
   available to the genomes placed after it.
8. **Components.** A genome without a usable alignment founds a new component of the graph:
   it is oriented and rotated by k-mer voting against its closest placed genome, and genomes
   placed later can be added to it. The start of such a component is tied to the main
   component by k-mer voting at the end (see
   [Unplaced sequences, components and flags](#unplaced-sequences-components-and-flags)).
9. **Common start and cut.** The graph is compacted into nodes of at most 32 bp (written to
   `PREFIX.gfa`). By default the start is the first base of the seed as given in the input, a
   position on the seed's path. It is moved to the nearest node of that path visited by the
   most genomes (all of them when such a node exists); in this default mode, runs of at least
   4 bp of such nodes, traversed consecutively by every genome, are preferred to isolated
   ones. Genomes whose path covers less than half of the seed's path (fragments) and genomes
   less than 90% aligned are not counted. The start is then projected onto each genome's
   path: the node it shares with the seed's path nearest to the start is found, and the cut
   is moved from it by the remaining distance. The original input sequence is rotated and,
   if needed, reverse-complemented, so N and IUPAC ambiguity codes are preserved in the output.
10. **Quality control.** Every output is checked against its four closest relatives by k-mer
   voting (orientation, start offset, partial inversions); disagreements are flagged in the
   report (`PREFIX.report.tsv`). The start offset (`kmer_start_diff`) is estimated from k-mer
   anchors near the start, not across the whole circle; when no close relative has such local
   evidence, the start is not checked: `kmer_start_diff` is `NA`, the note reads "start not
   checked (no local k-mer evidence near the start)", and it is not flagged.

The output does not depend on the number of threads.

## Installation

### Bioconda

With [Bioconda](https://bioconda.github.io/) set up:

```
conda install -c bioconda pandia
```

### Ubuntu PPA

On Ubuntu 24.04 LTS (noble) and 26.04 (resolute), install pandia from the author's
[Launchpad PPA](https://launchpad.net/~grenaud/+archive/ubuntu/pandia):

```
sudo add-apt-repository ppa:grenaud/pandia
sudo apt update
sudo apt install pandia
```

### Homebrew (macOS and Linux)

```
brew install grenaud/tap/pandia
```

### Prebuilt binaries

Each release on the [GitHub Releases page](https://github.com/grenaud/pandia/releases) provides
one archive per platform, each with a SHA-256 checksum file. For version 2.0.0:

| Archive | Platform |
|---|---|
| `pandia-2.0.0-linux-x86_64.tar.gz` | Linux, x86-64; fully static, runs on any Linux distribution |
| `pandia-2.0.0-linux-aarch64.tar.gz` | Linux, ARM64; fully static, runs on any Linux distribution |
| `pandia-2.0.0-macos-arm64.tar.gz` | macOS 11 or later on Apple silicon |

An archive unpacks to a directory `pandia-2.0.0-<platform>/` with the executable
`bin/pandia`, this README, the license and the changelog. On Linux (x86-64 shown; replace
`linux-x86_64` by `linux-aarch64` on ARM64):

```
url=https://github.com/grenaud/pandia/releases/download/v2.0.0
curl -LO $url/pandia-2.0.0-linux-x86_64.tar.gz
curl -LO $url/pandia-2.0.0-linux-x86_64.tar.gz.sha256
sha256sum -c pandia-2.0.0-linux-x86_64.tar.gz.sha256
tar -xzf pandia-2.0.0-linux-x86_64.tar.gz
pandia-2.0.0-linux-x86_64/bin/pandia --version
```

On macOS:

```
url=https://github.com/grenaud/pandia/releases/download/v2.0.0
curl -LO $url/pandia-2.0.0-macos-arm64.tar.gz
curl -LO $url/pandia-2.0.0-macos-arm64.tar.gz.sha256
shasum -a 256 -c pandia-2.0.0-macos-arm64.tar.gz.sha256
tar -xzf pandia-2.0.0-macos-arm64.tar.gz
pandia-2.0.0-macos-arm64/bin/pandia --version
```

If the archive was downloaded with a web browser instead, macOS may refuse to run the
executable; `xattr -d com.apple.quarantine pandia-2.0.0-macos-arm64/bin/pandia` removes the
quarantine attribute. To call `pandia` from anywhere, copy `bin/pandia` to a directory on your
`PATH`, for example `~/.local/bin`.

### Building from source with CMake

Requirements: a C++17 compiler (tested with GCC 9 and Clang 10 or later, and Apple Clang), CMake >= 3.13
and the zlib development headers. To install them:

| System | Command |
|---|---|
| Debian, Ubuntu | `sudo apt install g++ make cmake zlib1g-dev` |
| Fedora, RHEL | `sudo dnf install gcc-c++ make cmake zlib-devel` |
| macOS | `xcode-select --install` (Apple Clang and zlib), then `brew install cmake` |
| conda | `conda install -c conda-forge cxx-compiler make cmake zlib` |

Then:

```
git clone https://github.com/grenaud/pandia
cd pandia
cmake -S . -B build
cmake --build build -j
(cd build && ctest)
cmake --install build --prefix ~/.local
```

This builds `build/pandia` (a Release build unless `-DCMAKE_BUILD_TYPE` says otherwise), runs
the tests (unit tests of the aligner, the graph and the pipeline, runs on
`examples/apes6.fasta` checked against `examples/apes6.truth.tsv` and for identical outputs
with 1 and 4 threads, and the version) and installs the executable as
`~/.local/bin/pandia`. With CMake >= 3.20, `ctest --test-dir build` also works; with
CMake 3.13 or 3.14, which have no `cmake --install`, configure with
`-DCMAKE_INSTALL_PREFIX=~/.local` and run `cmake --build build --target install`. With a conda
toolchain, add `-DCMAKE_PREFIX_PATH="$CONDA_PREFIX"` to the first `cmake` command so that
conda's zlib is used.

Options: `-DPANDIA_STATIC=ON` links the executable fully statically, as for the Linux release
binaries (this needs the static zlib library, `libz.a`), and
`-DPANDIA_BUILD_TESTS=OFF` skips the tests.

### Building from source with make

The directory `cpp/` also has a plain Makefile (GCC or Clang, zlib):

```
cd cpp
make
make test
make install PREFIX=~/.local
```

`make` builds `cpp/bin/pandia`, `make test` runs the unit tests, and `make install` copies the
executable to `PREFIX/bin` (default `PREFIX`: `/usr/local`). Another compiler can be chosen
with, for example, `make CXX=clang++`.

## Quick start

The repository includes a small test set, `examples/apes6.fasta`: the complete mitogenomes of
six great apes (two bonobos, a chimpanzee, two gorillas and an orangutan; accessions in
`bench_data/empirical/apes6.json`). Each genome was rotated to a random start and three of them
were reverse-complemented (`python bench/manipulate.py bench_data/empirical/apes6.fasta examples/apes6 shift_rc 20`,
after downloading the accessions with `bench/fetch.py` as in [Reproducing the benchmark](#reproducing-the-benchmark)).
`examples/apes6.truth.tsv` gives, for every genome, the database coordinate of its first base
(`offset`) and whether it was reverse-complemented (`rc`).

With `pandia` on your `PATH` (otherwise give the path of the executable, for example
`build/pandia` or `cpp/bin/pandia`):

```
git clone https://github.com/grenaud/pandia
cd pandia
pandia -i examples/apes6.fasta -o quickstart/apes6 -t 4
```

The run takes about half a second and 24 MB of memory with 4 threads. Pandia logs
to standard error:

```
pandia: INFO: k-mer profiles: k=11
pandia: INFO: seed: JN191188.1 (16568 bp)
pandia: INFO: [1/5] GU189665.1: identity 0.990, aligned 100.0%, passes 1
pandia: INFO: [2/5] KU308539.1: identity 0.965, aligned 100.0%, passes 2
pandia: INFO: [3/5] NC_011120.1: identity 0.912, aligned 99.7%, passes 3
pandia: INFO: [4/5] KF914214.1: identity 0.995, aligned 100.0%, passes 4
pandia: INFO: [5/5] NC_002083.1: identity 0.895, aligned 99.7%, passes 4
pandia: INFO: graph: 9546 nodes, 13042 edges, 20472 bp, 6 paths
pandia: 6 sequences, 3 reverse-complemented, 0 unplaced; output in quickstart/apes6.fasta
```

Each genome after the seed is aligned to its closest placed relatives (`passes` = number of
alignments; at most four here, the default of `--relatives`);
`identity` and `aligned` describe its alignment to the graph, whose anchors come from these
alignments. The graph identity is higher than a pairwise identity for divergent genomes, since
the graph holds the variation of all relatives placed before.

In the input, the genomes start at unrelated positions:

```
$ awk '/^>/{name=substr($1,2); getline; print substr($0,1,40), name}' examples/apes6.fasta
TGTTTAACCTAAATTTCTATAAGATCATTAGTATGAAAGG GU189665.1
TTACTGAAGGAGAGTCTGAACTAGTCTCAGGCTTCAACAT JN191188.1
GATTATGATAGGCATTACTATGAAGAAAATTATTACGAAC KF914214.1
CCAACATACTCGGATTCTACCCTGACATTATACACCGCTC KU308539.1
CTGCGGCGTATTCAGTGTTAAAGCCCGAAACTAGTTCGGA NC_002083.1
TAATGCACAGCACCACAAATGTCCGATCACCTGTAACACA NC_011120.1
```

In the output, they all start at the position homologous to the start of the seed
(JN191188.1, the first genome placed), on the same strand:

```
$ awk '/^>/{name=substr($1,2); getline; print substr($0,1,40), name}' quickstart/apes6.fasta
TTACTGAAGGAGAATCCGAACTAGTCTCAGGCTTCAACAT GU189665.1
TTACTGAAGGAGAGTCTGAACTAGTCTCAGGCTTCAACAT JN191188.1
TCGCTGAAGGAGAATCTGAACTGGTCTCAGGCTTTAATAT KF914214.1
TTACTGAAGGAGAATCTGAACTAGTCTCAGGCTTTAACAT KU308539.1
TCACCGAAGGAGAATCCGAACTAGTTTCGGGCTTTAACAC NC_002083.1
TCGCTGAAGGAGAATCTGAACTAGTCTCAGGCTTTAATAT NC_011120.1
```

The report gives, for every genome, the strand (`-` = reverse-complemented by Pandia) and the
cut (the input coordinate of the first output base). The three genomes marked `-` are the three
with `rc` = 1 in `examples/apes6.truth.tsv`, and the k-mer checks agree with every placement:

```
$ cut -f1,5-7,17,19 quickstart/apes6.report.tsv | column -t
name         placed  strand  cut   kmer_agrees  kmer_start_diff
GU189665.1   True    -       1624  yes          0
JN191188.1   True    +       0     yes          0
KF914214.1   True    -       2226  yes          0
KU308539.1   True    +       6559  yes          0
NC_002083.1  True    -       53    yes          0
NC_011120.1  True    +       4190  yes          0
```

The output is ready for MSA, for example
`mafft --auto quickstart/apes6.fasta > quickstart/apes6.aln.fasta`.

## Usage

```
pandia -i genomes.fasta -o out/mito -t 8
```

The input (`-i`) is a multi-FASTA file (optionally gzipped) of circular sequences with unique
names (the first word of the header line), each at least 100 bp long. `-o` is an output
prefix: the directory part (`out/`) is created if missing, and every output file name starts
with the prefix (see [Output files](#output-files)); an output that would overwrite the input
is refused. The rotated and oriented genomes are written to `out/mito.fasta`, in input order by
default. Pandia exits with status 0 on success, 2 if some sequence could not be placed (all
outputs are still written; see
[Unplaced sequences, components and flags](#unplaced-sequences-components-and-flags)), and 1
on an error.

Then align, for example:

```
mafft --auto out/mito.fasta > aligned.fasta
```

### Command-line options

| Option | Default | Description |
|---|---|---|
| `-i`, `--input FASTA` | (required) | multi-FASTA of circular sequences (optionally `.gz`) |
| `-o`, `--output PREFIX` | (required) | output prefix, e.g. `out/mito`: writes `out/mito.fasta`, `out/mito.report.tsv`, ... (the directory is created if missing) |
| `-t`, `--threads N` | 4 | number of threads |
| `-v`, `--verbose` | off | debug messages |
| `--version` | | print the version and exit |
| `-h`, `--help` | | print the help and exit |
| **Guide tree** | | |
| `-k`, `--kmer K` | automatic | k-mer size for distances (1-31) |
| `--sketch S` | exact; 20000 if a sequence is longer than 500 kb | bottom-s sketch size (0 = exact) |
| `--ladder {branch,height,mean}` | `branch` | child ordering at each tree node: by branch length (shorter first), by branch length plus subtree height, or by branch length plus mean subtree depth |
| `--order {tree,input}` | `tree` | order in which sequences are placed |
| **Start position** | | |
| `--start MODE` | `seed` | `seed`, `ref:NAME`, `anchor` or `motif:FASTA` (see [Start-position modes](#start-position-modes)) |
| `--no-snap` | off | do not move the start to the nearest position shared by the most sequences |
| `--snap-max BP` | 100 | maximum distance (bp) the start may be moved in the `ref:` and `motif:` modes |
| `--start-check-bp BP` | 250 | flag starts that disagree with the k-mer evidence from the closest relatives by more than `BP` |
| **Placement (circular pairwise alignment)** | | |
| `--relatives R` | 4 | number of closest placed sequences each sequence is aligned to |
| `--min-identity X` | 0.5 | minimum identity of a usable alignment |
| `--min-aligned X` | 0.5 | minimum aligned fraction of a usable alignment |
| `--no-components` | off | leave sequences without a usable alignment unplaced instead of founding a new component |
| `--no-conserved-origin` | off | do not start the seed's path (the graph's origin) at its most conserved window |
| **Output** | | |
| `--output-order {input,tree}` | `input` | order of the sequences in `PREFIX.fasta` |

Options that take a value also accept the form `--option=value`.

### Output files

For `-o PREFIX`:

| File | Content |
|---|---|
| `PREFIX.fasta` | the input sequences, rotated and reverse-complemented where needed (header lines unchanged, 70 bases per line) |
| `PREFIX.report.tsv` | one row per sequence, in input order (columns below) |
| `PREFIX.tree.nwk` | midpoint-rooted, ladderized neighbor-joining guide tree (Newick; not written for fewer than three sequences or with `--order input`) |
| `PREFIX.order.txt` | order in which the sequences were placed, one name per line (the seed first) |
| `PREFIX.distances.tsv` | pairwise Mash distance matrix |
| `PREFIX.gfa` | the compacted variation graph (GFA 1.0: nodes of at most 32 bp, links, and one P line per sequence in the graph, named after it, spelling its oriented sequence rotated to the graph's origin rather than to the output start, in upper case, with U as T and other non-ACGT codes as N; sequences left unplaced with `--no-components` have none) |
| `PREFIX.run.json` | Pandia version, options (including the parameters of the pairwise aligner), run time (`elapsed_s`), summary counts (`n_sequences`, `n_placed`, `n_flipped`, `start_snap_bp`, `n_components`, `n_start_flags`), `"implementation": "graph"`, the graph-alignment options and the graph size (`graph`: nodes, edges, bp, paths) |

Columns of `PREFIX.report.tsv`:

| Column | Content |
|---|---|
| `name` | sequence name |
| `index` | position in the input (0-based) |
| `order` | position in the placement order (0 = seed) |
| `length` | length (bp) |
| `placed` | `True` if the sequence was placed, `False` if not |
| `strand` | `+` as in the input, `-` reverse-complemented by Pandia |
| `cut` | 0-based input coordinate of the first output base |
| `identity` | identity of the sequence's alignment to the graph (`NA` for founders of new components) |
| `aligned_frac` | fraction of the sequence aligned to the graph (`NA` for founders of new components) |
| `passes` | number of pairwise alignments done for the sequence (0 for the seed) |
| `min_k` | seed k-mer size of the aligner (15 or 11) in the alignment to the closest usable relative (0 for the seed) |
| `extrapolated_bp` | distance between the start and the shared node it was projected from (-1 if not projected) |
| `shared_bp` | length (bp) of the nodes of the backbone path (the seed's, or the founder's in other components) that the sequence's path visits |
| `inversion_bp` | longest stretch that matches the closest relatives on the opposite strand |
| `kmer_cis`, `kmer_trans` | k-mers shared with the reference sequence (by default the seed) on the same strand and on the opposite strand of the input |
| `kmer_agrees` | whether the output strand agrees with this k-mer evidence (`yes`, `NO`, or `NA` if the evidence is weak or the sequence is unplaced) |
| `component` | 0 for the main component, 1, 2, ... for other components, -1 if unplaced (see below for components that cannot be related to the main one) |
| `kmer_start_diff` | start offset (bp) to the closest relatives estimated from k-mers near the start (`NA` if not checked) |
| `note` | notes and flags, separated by `; ` |

### Start-position modes

- `--start seed` (default): the start and orientation of the seed (the leftmost genome of
  the ladderized tree, as given in the input). If the seed is not in the largest component,
  the founder of the largest component is used instead, with a warning. The start is moved
  to the nearest position shared by the most sequences (all of them when such a position
  exists) unless `--no-snap` is given; `start_snap_bp` in `PREFIX.run.json` records the move.
- `--start ref:NAME`: the start and orientation of the sequence named `NAME`, which must be
  placed. The start is moved to the nearest position shared by the most sequences only if
  that is at most `--snap-max` bp (default 100) away; otherwise it is kept, with a warning.
- `--start anchor`: the start of the longest node of the seed's path visited by the most
  sequences (all of them when such a node exists; fragments covering less than half of the
  seed's path are not counted). The start is not moved afterward.
- `--start motif:FASTA`: the start of a gene or motif (for example tRNA-Phe or COX1 for
  mitogenomes, dnaA for bacterial chromosomes), given as the first sequence of `FASTA`. The
  motif is aligned over its whole length, on both strands, to the founder of every
  component; the best alignment must score clearly above those of shuffled copies of the
  motif, otherwise Pandia stops with an error. The output starts at the motif's first base,
  on its strand (moved as for `ref:`).

An unknown start mode is rejected with the other command-line errors; a missing `ref:` sequence
or an empty motif file is reported right after the input is read, before any alignment.

### Unplaced sequences, components and flags

A sequence is placed when at least one of its alignments to its closest placed relatives is
usable (identity and aligned fraction >= 0.5). A sequence without a usable alignment, after
the second set of relatives has been tried, or whose alignment to the graph covers less than
`--min-aligned` of it, founds a new component of the graph (log warning "... has no usable
alignment to the graph (...); it founds a new component", note "founded a new component (no
usable alignment: ...)"), and sequences placed after it can be aligned to it. At the end, the
component with the most sequences is the main component, and the start of every other
component is tied to it by k-mer voting of its members against their closest outputs in the
main component. Those members are placed, with `component` 1, 2, ..., and carry the note
"graph component N: start tied to the reference component by k-mer voting (lower
confidence)".

A component of two or more sequences that cannot be tied to the main component is still
rotated consistently within itself: its sequences are projected through the graph from the
input start of its founder. They keep their `component` number but are unplaced (`placed` =
`False`), with the note "graph component N could not be related to the reference component;
rotated to the start of its founder NAME (consistent within the component only)".

Other sequences are unplaced (`placed` = `False`, `component` = -1) if they form a component of
their own that cannot be tied to the main component (note "its graph component could not be
related to the reference component"), if their path shares no node with the backbone (note
"no node shared with the backbone"), or, with `--no-components`, as soon as they have no
usable alignment (note "unplaced: no usable alignment (...)"). An unplaced sequence is still written to
`PREFIX.fasta`: it is rotated and oriented by k-mer voting against its closest placed outputs
(note "rotated by k-mer voting only (low confidence)"), or, without such evidence, only
oriented by its k-mers shared with the seed when that evidence is strong, and otherwise left
as in the input (note "not rotated (no k-mer evidence)"). Pandia then exits with status 2.

For example, with an unrelated random sequence of 16 kb (`random1`) appended to the
quick-start input (`apes6_random.fasta`, output prefix `mix/apes6_random`), Pandia ends with

```
pandia: WARNING: random1 has no usable alignment to the graph (no alignment); it founds a new component
pandia: INFO: [6/6] random1: identity 0.000, aligned 0.0%, passes 6
pandia: INFO: graph: 10046 nodes, 13542 edges, 36472 bp, 7 paths
pandia: 7 sequences, 3 reverse-complemented, 1 unplaced; output in mix/apes6_random.fasta
pandia: check mix/apes6_random.report.tsv for 1 flagged sequence(s): random1
```

and exits with status 2; the six apes are placed as in the quick start, and the note of
`random1` reads "founded a new component (no usable alignment: no alignment); its graph
component could not be related to the reference component; not rotated (no k-mer evidence)".

The last line of the log lists (up to 10 of) the sequences to check in the report: those with
`kmer_agrees` = `NO` or with one of these notes:

- "orientation disagrees with k-mer evidence from its closest relatives";
- "start disagrees with k-mer evidence from its closest relatives (~N bp)", when
  `kmer_start_diff` is larger than `--start-check-bp` (default 250 bp) in absolute value;
- "possible partial inversion (~N bp on the opposite strand of its closest relatives)", when
  that stretch is at least 500 bp and at least 3% of the sequence;
- the component and unplaced notes above ("lower confidence", "low confidence", "not
  rotated", "could not be related").

Two further notes are informative and not flagged: "partial alignment (N% aligned)", when less
than 90% of a sequence is aligned to the graph (such sequences are also left out when the
start is moved to a shared node), and "start extrapolated over N bp (start region not
shared)", when the start was projected from a shared node more than 200 bp away.

## Benchmark

Pandia 2.0.0 was compared with [MARS](https://github.com/lorrainea/MARS), circuclust v2.0
(minimum identity 0.5, and 0.3 as a sensitivity check) and anvi'o v9 (`anvi-reorient-genomes`)
on 142 cases: 80 simulated sets of 10, 25 or 50 mitogenomes (tree depths 0.02 to 0.4), each
rotated at random (R) or rotated and partly reverse-complemented (R+RC), and 62 empirical sets of
6 to 136 mitogenomes from NCBI (R, R+RC, and R with partial inversions), 2,850 genomes in all.
The weighted column entropy of a MAFFT alignment of each output measures how well it aligns
(lower is better). The numbers below come from
[`analysis/paper_graph_results/paper_out/numbers.md`](analysis/paper_graph_results/paper_out/numbers.md).

| Tool | Cases with every genome correctly oriented | Misoriented genomes | Failed runs | Total wall time | Peak memory (max) |
|---|---|---|---|---|---|
| Pandia 2.0.0 | 142 | 0 | 0 | 0.07 h | 295 MB |
| circuclust, identity 0.5 | 141 | 7 | 0 | 0.32 h | 2,597 MB |
| circuclust, identity 0.3 | 142 | 0 | 0 | 0.32 h | 2,810 MB |
| MARS | 68 | 442 | 0 | 24.7 h | 2,920 MB |
| anvi'o | 103 | 0 | 39 | 0.24 h | 521 MB |

- **Per case** (orientation first, then entropy, with differences of at most 5e-4 counted as
  ties; a failed run loses), Pandia wins 76 cases against MARS and loses none (66 ties); against
  circuclust it wins 10 and loses 5 (identity 0.5; 127 ties) or wins 7 and loses 7 (identity
  0.3; 128 ties); against anvi'o it wins 65, 39 of them because anvi'o failed, and loses 2 (75
  ties). No Pandia output aligns worse than the raw input (MARS: 12 cases; circuclust, identity
  0.5: 2).
- **Start.** On the 80 simulated sets, the mean start error of Pandia is 0 alignment columns in
  79 sets and 3.0 in the last; every genome starts within 10 columns of the true start. On 80
  held-out simulations (new replicates of the same design), every genome is correctly oriented
  and the mean start error is 0 in 77 sets and at most 1.5 columns.
- **Speed and memory.** Pandia takes 0.5 to 4.3 s and 23 to 62 MB on the sets of up to 50
  genomes and 8.4 to 21.7 s and 125 to 295 MB on the 7 sets of 111 to 136 mitogenomes. With 640
  simulated mitogenomes, it takes 35.5 s and 515 MB (circuclust 178 s, anvi'o 211 s). Pandia
  ran one job at a time with four threads; the times of the other tools come from earlier passes
  with four threads and other jobs running at the same time, so the ratios are indicative.
- **Deep divergence.** On 21 simulated sets with tree depths of 0.3 to 1.0, Pandia orients every
  genome correctly; its mean start error is at most 5 columns in 15 sets and at most 54.5 in all.
  anvi'o fails on all 21 sets and circuclust (identity 0.5) misorients genomes in 2.
- **136 sarcopterygian mitogenomes as deposited** in NCBI: Pandia takes 20.1 s and 252 MB,
  reverse-complements the two records deposited on the minority strand, and the MAFFT alignment
  of its output has 32,678 columns and an entropy of 0.1750, against 42,687 columns and 0.1890
  for the records as deposited.

## Reproducing the benchmark

The benchmark scripts are in Python 3 (with numpy; matplotlib for the figures) and import
helper modules (FASTA input and output, k-mer functions) from the Python package of version
0.1.0 in `src/pandia`, which needs no installation. They compare Pandia with
[MARS](https://github.com/lorrainea/MARS), circuclust and anvi'o (`anvi-reorient-genomes`),
which must be installed separately (`mars`, `circuclust` and anvi'o on `PATH`). They also need
IQ-TREE 2 (AliSim, for the simulations), MAFFT and MstatX (for the evaluation) and GNU time
(`/usr/bin/time`). Run everything from the repository root.

Inputs in `bench_data/`:

- `sim_root.fasta`: the root mitogenome of the simulations (NC_000845.1, *Sus scrofa*).
- `empirical/*.json`: the accession lists of the empirical datasets. The FASTA files are not
  tracked; download exactly these accessions from NCBI with

  ```
  python bench/fetch.py bench_data/empirical --from-json bench_data/empirical
  ```

Benchmark plans are in `bench/`. `bench/run_benchmark.py PLAN OUTDIR` runs every case of a plan
with the plan's tools (or the subset given with `--tools`) and the raw-input baseline (tool
`input`). Pandia 2.0.0 is the tool `pandia_graph`: it runs `cpp/bin/pandia`, or the executable
given by the environment variable `PANDIA_GRAPH`, as
`pandia -i input.fasta -o pandia_graph/pandia -t THREADS` in the case directory. The tool
`pandia_cpp` (variable `PANDIA_CPP`) in the other plans is version 1.0.0, and the tool `pandia`
in `plan_full.json`, `plan_pilot.json` and `plan_scaling.json` is version 0.1.0 (see
[Earlier versions](#earlier-versions)). Relative input paths in a plan are resolved against
`--data-dir` (default: the repository root). Each case gets a directory in the run directory
(for example `bench_runs/pandia_graph/<case_id>/`) with the input, the truth, one subdirectory
of outputs per tool (`pandia_graph/pandia.fasta`, `pandia_graph/pandia.report.tsv`, ...;
`mars/rotated.fasta`) and the evaluations; results are appended to `results.jsonl`. Re-running
a plan resumes where it stopped.

```
export PANDIA_GRAPH=$PWD/build/pandia    # default: cpp/bin/pandia
python bench/run_benchmark.py bench/plan_pandia_graph.json bench_runs/pandia_graph --tools pandia_graph --jobs 1 --threads 4
python bench/run_benchmark.py bench/plan_full.json bench_runs/full --tools mars,input --jobs 2 --threads 4
python bench/run_benchmark.py bench/plan_full.json bench_runs/mars_rerun --tools mars --jobs 2 --threads 4 \
    --only '^emp_(sarcopterygii_shift_r0|sarcopterygii_shift_rc_r0|eutheria_shift_rc_r0|tetrapoda_shift_r0)$'
python bench/run_benchmark.py bench/plan_circuclust.json bench_runs/circuclust --jobs 2 --threads 4
python bench/run_benchmark.py bench/plan_anvio.json bench_runs/anvio --jobs 2 --threads 4
only='^sim_n10_.*_r[5-9]$|^sim_n25_.*_r[3-5]$|^sim_n50_.*_r[23]$'
python bench/run_benchmark.py bench/plan_heldout_graph.json bench_runs/heldout_graph --tools pandia_graph --jobs 1 --threads 4 --only "$only"
python bench/run_benchmark.py bench/plan_heldout.json bench_runs/heldout --tools circuclust,circuclust_id03,anvio --jobs 2 --threads 4 --only "$only"
python bench/run_benchmark.py bench/plan_scaling_graph.json bench_runs/scaling_graph --tools pandia_graph --jobs 1 --threads 4
python bench/run_benchmark.py bench/plan_scaling_cpp.json bench_runs/scaling_cpp --tools circuclust,circuclust_id03,anvio --jobs 1 --threads 4
python bench/run_benchmark.py bench/plan_scaling.json bench_runs/scaling --tools mars --jobs 1 --threads 4
```

The first command is the main benchmark of Pandia (142 cases). The second runs MARS and the
raw-input baseline on the same cases, and the third repeats four MARS runs alone; their results
replace those of `bench_runs/full`. The next two run circuclust (minimum identity 0.5 and 0.3)
and anvi'o on the same cases. The held-out plans repeat the simulated design with new
replicates, selected with `--only`; the case name seeds the simulation, so these are new data
sets. The last three commands measure how run time and memory grow with the number of genomes
(MARS up to 160 genomes). Use `--jobs 1` for timing-quality runs. The supplementary comparison
with rotate uses `bench/plan_rotate.json` and `analysis/rotate_masked.py`,
`analysis/rotate_masked_msa.py` and `analysis/supp_rotate.py` (usage at the top of each script).

Numbers, tables and figures of the article:

```
python analysis/paper_cpp.py --bench bench_runs -o paper_out
```

`paper_cpp.py` reads the run directories above from `--bench` and writes `numbers.json`,
`numbers.md`, LaTeX tables and figures to the output directory. Its optional blocks (scaling,
held-out simulations, deep divergence, Sarcopterygii mitogenomes as deposited) are skipped,
with a message, when their input does not exist; the expected files are listed at the top of
the script. The results of version 2.0.0 reported above, with the scripts of those runs,
are in [`analysis/paper_graph_results/`](analysis/paper_graph_results/README.md).

## Earlier versions

- **0.1.0**: a Python program that built the variation graph with the vg toolkit. Tag
  [`v0.1.0`](https://github.com/grenaud/pandia/tree/v0.1.0); doi:10.5281/zenodo.25398849.
- **1.0.0**: the first self-contained C++17 version, without a graph: each genome was mapped
  onto the coordinates of a founder genome through progressive pairwise coordinate maps, and
  the start was projected through these maps. Tag
  [`v1.0.0`](https://github.com/grenaud/pandia/tree/v1.0.0) and branch
  [`cpp`](https://github.com/grenaud/pandia/tree/cpp); doi:10.5281/zenodo.25436956.

Version 2.0.0 has the same command line, output files and report columns as 1.0.0, plus the
graph (`PREFIX.gfa`); see [CHANGELOG.md](CHANGELOG.md).

## Citation

If you use Pandia, please cite the preprint:

> Alexandra Balicki\*, André Jørgensen\*, Nicola Alexandra Vogel, Joshua D. Rubin, Peter Wad Sackett,
> Gabriel Renaud. Pandia: rotating and orienting circular genomes for multiple sequence
> alignment by progressive variation-graph alignment.
> bioRxiv (2026). https://doi.org/10.64898/2026.12.17.774946
>
> \*Equal contribution.

BibTeX:

```bibtex
@article{Balicki2026Pandia,
  author    = {Balicki, Alexandra and J{\o}rgensen, Andr{\'e} and Vogel, Nicola Alexandra and Rubin, Joshua D. and Sackett, Peter Wad and Renaud, Gabriel},
  title     = {{Pandia}: rotating and orienting circular genomes for multiple sequence alignment by progressive variation-graph alignment},
  journal   = {bioRxiv},
  year      = {2026},
  publisher = {{openRxiv}},
  doi       = {10.64898/2026.12.17.774946},
  url       = {https://doi.org/10.64898/2026.12.17.774946}
}
```

Software archive: each release is archived on Zenodo. Version 0.1.0:
https://doi.org/10.5281/zenodo.25398849; version 1.0.0: https://doi.org/10.5281/zenodo.25436956;
version 2.0.0: https://doi.org/10.5281/zenodo.25466490.

## License

MIT; see [LICENSE](LICENSE).
