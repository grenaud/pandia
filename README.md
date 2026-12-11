# panthous

Rotate and reverse-complement circular genomes (mitogenomes, plasmids, bacterial
chromosomes) so that they share one start position and one orientation, ready for
multiple sequence alignment.

Method:
1. orientation- and rotation-invariant k-mer distances (canonical k-mers of the circularised sequence, Mash distance);
2. neighbor-joining tree, midpoint-rooted;
3. ladderized so the shorter branch is always on the left; the left-to-right leaf order is the insertion order;
4. a vg variation graph is built from the first sequence (circularised), and each following sequence is aligned with `vg giraffe` and added with `vg augment`;
5. every sequence is cut at the position homologous to a common start (by default the start of the first sequence, snapped to the nearest node shared by all sequences), in the orientation of that sequence; the original input sequence is rotated / reverse-complemented, so N and IUPAC codes are preserved.

```
panthous genomes.fasta -o out/ -t 8 [--start seed|anchor|ref:NAME|motif:gene.fasta]
```
Outputs: `rotated.fasta`, `report.tsv` (strand, cut, alignment QC, flags), `tree.nwk`, `order.txt`, `distances.tsv`, `graph.gfa`, `run.json`.

Requires vg (tested with v1.79.0) and numpy.
