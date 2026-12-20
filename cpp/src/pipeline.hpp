// Placement, cut, checks and report (port of pipeline.py with the vg graph replaced by the
// in-house variation graph of graph.hpp / poa.hpp; see DESIGN_GRAPH.md).
#pragma once
#include <string>
#include <vector>

#include "align.hpp"

namespace pandia {

struct Options {
    int threads = 4;
    int k = 0;                       // 0 = auto
    int sketch = -1;                 // -1 = automatic (20000 if max length > 500 kb), 0 = exact
    std::string ladder = "branch";
    std::string order = "tree";
    std::string start = "seed";
    bool snap = true;
    int snap_max = 100;
    int relatives = 4;
    double min_identity = 0.5;
    double min_aligned = 0.5;
    bool components = true;
    bool conserved_origin = true;
    int start_check_bp = 250;
    std::string output_order = "input";
    // graph alignment: anchors are runs of >= anchor_min identical bases in the pairwise
    // alignments to the closest relatives (DESIGN_GRAPH.md, section 3.2)
    int anchor_min = 12;
    AlignOpts align;
};

// Same fields and report column order as pipeline.SeqResult.
struct SeqResult {
    std::string name;
    int index = 0;
    int order = -1;
    long long length = 0;
    bool placed = false;
    char strand = '+';
    long long cut = 0;
    double identity = 0.0 / 0.0;      // NaN
    double aligned_frac = 0.0 / 0.0;  // NaN
    int passes = 0;
    int min_k = 0;
    long long extrapolated_bp = -1;
    long long shared_bp = 0;
    long long inversion_bp = 0;
    int kmer_cis = 0;
    int kmer_trans = 0;
    std::string kmer_agrees = "NA";
    int component = -1;
    std::string kmer_start_diff = "NA";
    std::string note;
};

// check_prefix (pipeline.check_prefix); throws std::invalid_argument with Python's messages.
void check_prefix(const std::string& prefix, const std::vector<std::string>& inputs);

// Runs the whole pipeline (pipeline.Pandia.run) and writes the outputs. Returns the results in
// input order. Throws std::runtime_error / std::invalid_argument on errors.
std::vector<SeqResult> run_pandia(const std::string& fasta, const std::string& prefix, const Options& opts);

}  // namespace pandia
