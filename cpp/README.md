# Pandia 1.0.0 (C++)

Pandia 1.0.0 is a self-contained program: it is written in C++17, depends only on the C++
standard library and zlib, and calls no external program (no vg, no external aligner).

    make            # builds bin/pandia-cpp (g++ or clang++ with C++17, zlib headers)
    make test       # unit tests
    bin/pandia-cpp -i genomes.fasta -o out/prefix -t 4

Outputs: `prefix.fasta` (rotated and oriented genomes, original headers, input order),
`prefix.report.tsv` (per-sequence report and checks), `prefix.tree.nwk`, `prefix.order.txt`,
`prefix.distances.tsv` and `prefix.run.json`. Run `bin/pandia-cpp -h` for all options.
The algorithm is described in DESIGN.md and tests/pipeline_notes.md.
