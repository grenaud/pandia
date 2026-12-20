// Circular pairwise aligner that replaces vg giraffe (see DESIGN.md, "Circular pairwise
// aligner"). Inputs are working sequences (acgtn).
#pragma once
#include <string>
#include <vector>

namespace pandia {

// Defaults tuned on simulated pairs (16.5 kb, 0.01-0.3 substitutions/site, indels, a long
// insertion, a 0.2-2 kb partial inversion) and on real vertebrate mitogenome pairs up to Mash
// distance 0.32 (tests/test_align.cpp). Changes from DESIGN.md:
//  - scores 1/-1/-2/-1 instead of 2/-4/-4/-2: fewer misaligned bases in divergent gaps (2 kb
//    aligned without anchors at 0.3 subst./site: 90.5% of the bases exactly right vs 86%) and
//    chance alignments that are easier to tell from homologs;
//  - chain_ks {11}: k=11 anchors added for chaining when the voting k is 15 (3-4x fewer DP
//    cells in divergent pairs);
//  - chain_gap_cap: the chaining gap cost is capped, so a long indel (duplicated control
//    region, 1-8 kb) does not break the chain; max_gap 20000 instead of 5000 (and the main chain
//    also allows the length difference on top) so that such an indel is crossed by one link
//    instead of hops through chance anchors inside the inserted sequence;
//  - gap_ks/gap_depth: large gaps are re-seeded with k-mers unique within the gap;
//  - band_threshold 50000 instead of 4e6 (same accuracy, 1.5-3x faster);
//  - clean-up: two-state segmentation (clean_*) instead of identity windows, which cannot tell
//    a chance alignment from a homolog (clean_window and clean_min_identity are unused).
struct AlignOpts {
    std::vector<int> ks{15, 11};   // seed sizes tried in order (voting: strand and rotation)
    int bin_bp = 64;               // diagonal vote bins
    int min_votes = 20;            // votes needed in the winning bin (with +-1 smoothing)
    int lookback = 50;             // chaining lookback (segments)
    int max_gap = 20000;           // max |dr|,|dq| between chained segments (main chain: plus |Lr - Lq|)
    // Gotoh scores: a gap of length L scores gap_open + L * gap_ext (1 bp: -3). N scores mismatch.
    int match = 1, mismatch = -1, gap_open = -2, gap_ext = -1;
    long long band_threshold = 50000;    // rectangles with more cells are banded
    int band_pad = 64;             // band: diagonals min(0,dq-dr)-pad .. max(0,dq-dr)+pad
    long long max_dp_cells = 50000000;   // larger gaps are left unaligned
    int clean_window = 64;         // unused (DESIGN.md window clean-up, replaced: see clean_*)
    double clean_min_identity = 0.5;  // unused (idem)
    // --- additions ---
    // smaller seed sizes whose unique matches are added to the anchors of the voting k for
    // chaining (skipped where the voting anchors already cover >= 95% of the query)
    std::vector<int> chain_ks{11};
    double chain_gap_scale = 0.01; // chaining gap cost: min(chain_gap_scale*k*g, chain_gap_cap)
    double chain_gap_cap = 20.0;   //   + 0.5*log2(g), g = indel length
    // gaps with more than band_threshold cells are re-seeded with k-mers of size gap_ks[depth]
    // unique within the gap, chained and filled recursively, up to gap_depth levels
    std::vector<int> gap_ks{11, 9};
    int gap_depth = 3;
    double clean_switch = 10.0;    // clean-up: switch penalty (nats) homologous <-> chance
    double clean_floor_sub = 0.3;  // clean-up: least similar homolog model (substitutions/site)
    double clean_adapt = 2.0;      // clean-up: stricter homolog model for close pairs (0: off),
    double clean_adapt_floor = 0.12;    //   at least this substitution rate,
    long long clean_adapt_max_run = 400;  //   deciding only stretches shorter than this (columns)
};

struct PairAln {
    bool ok = false;               // false: no usable seed evidence on either strand
    char strand = '+';             // query strand relative to ref ('-': reverse complement)
    // qmap[p] for p in the ORIENTED, UNROTATED query (query if '+', revcomp(query) if '-'):
    // the aligned ref position, or -1. Size = query length when ok.
    std::vector<int> qmap;
    long long matches = 0, mismatches = 0, ins = 0, del = 0;  // ins: query bases in gaps; del: ref bases in gaps
    long long aligned = 0;         // mapped query bases
    double identity = 0.0;         // matches / (matches + mismatches + ins + del)
    double aligned_frac = 0.0;     // aligned / query length
    // match status per oriented query position: 1 = mapped to an identical base, 0 = mapped to
    // a different base (or N), -1 = unmapped. Used to compute composite identities.
    std::vector<signed char> qmatch;
    int k_used = 0;
    int segments = 0;
    int votes = 0;
};

PairAln align_circular(const std::string& ref, const std::string& query, const AlignOpts& opts = AlignOpts());

// Clean-up of an alignment (align.cpp, step 5), shared with the graph aligner (poa.cpp).
// cls[i] = class of column i: 0 match, 1 mismatch (N mismatches everything), 2 gap opening,
// 3 gap extension (same gap kind as the previous column, circularly), -1 forced chance (a
// region left unaligned). The alignment is circular (the last column precedes the first).
// Output lab[i] = 1 if column i is homologous, 0 if it is a chance alignment (two-state
// Viterbi with the calibrated homolog and chance models and the adaptive pass; parameters
// clean_* and the scores of o). Deterministic and thread-safe.
void clean_circular(const std::vector<signed char>& cls, const AlignOpts& o, std::vector<char>& lab);

// Semi-global alignment of a short motif (fully aligned) to a circular sequence, both strands.
// Returns false if no alignment scores > 0. pos = ref position of the motif's first base,
// strand = '+' if the motif matches ref as given, '-' if its reverse complement does (then
// pos is the ref position aligned to the motif's first base read on the reverse strand, i.e.
// the LAST ref base of the hit). score = best score. Scores as opts, except that N (in the
// motif or the reference) scores 0.
bool align_motif(const std::string& ref, const std::string& motif, long long& pos, char& strand, long long& score,
                 const AlignOpts& opts = AlignOpts());

}  // namespace pandia
