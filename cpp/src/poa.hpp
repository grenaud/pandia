// Anchor-chained, gap-filling partial-order aligner (DESIGN_GRAPH.md, section 3.4-3.6).
//
// Graph::align(frame, anchors, opts) (implemented here) aligns a query FRAME to the graph:
//   chain  anchors (graph base, frame position) are grouped into runs (consecutive frame
//          positions on consecutive bases joined by a non-closing edge; a run never crosses the
//          circular junction of either coordinate) and the runs forming the heaviest chain
//          increasing in both rank and frame position are kept (weighted LIS, O(R log R)).
//          Consecutive chained runs whose bases are not connected in the graph (anchors from
//          relatives that took different branches of a bubble) are resolved by dropping the
//          shorter run. Then anchor_trim bases are removed from both ends of every run, so that
//          the DP chooses the branch next to a variant.
//   fill   pieces between consecutive chained runs are aligned by partial-order DP (affine
//          gaps, Gotoh) against all bases on paths between the two anchor bases (global in
//          both); before the first and after the last run, global in the query and free in the
//          graph, over the bases within (query gap + end_pad) of the anchor. Pieces with more
//          than band_threshold cells are banded (per base: the query offsets consistent with
//          the shortest and longest graph distances to both anchors, +- band_pad). Between two
//          anchors the band is the intersection of the two ranges (the hull if they do not
//          overlap); when no path fits in the band, or the banded optimum touches a band edge
//          or scores poorly, the piece is redone once with the hull of the two ranges, which
//          also covers a query indel inside a bubble whose branches differ in length (the
//          intersection is then non-empty but offset by the indel). Pieces with more than
//          max_dp_cells banded cells, or with no path through the band, are left unaligned
//          (query bases inserted, graph bases skipped).
//   clean  the columns of the whole (circular) query go through the two-state clean-up of
//          align.cpp (clean_circular); chance columns are treated as insertions by augment.
// Scores as align.cpp (match 1, mismatch -1, gap open -2, gap extension -1; N mismatches).
//
// PoaDP is the DP engine on an explicit DAG piece (LocalDag), exposed for tests.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "graph.hpp"

namespace pandia {

// A DAG piece for the DP. Nodes 0..n-1 are in topological order (preds have smaller indices).
// The virtual source SRC (-1) stands for the anchor before the piece, the virtual end for the
// anchor after it. Query offsets j = 0..m (number of query bases consumed).
struct LocalDag {
    static constexpr int SRC = -1;
    std::vector<char> base;
    std::vector<int> pstart{0};    // preds of node v: plist[pstart[v] .. pstart[v+1])
    std::vector<int> plist;        // local index < v, or SRC
    std::vector<int> end_preds;    // nodes (or SRC: the empty path) joined to the virtual end
    std::vector<int> lo, hi;       // optional band: offsets j in [lo[v], hi[v]] after consuming v
    // The path may start at any node, nothing charged before it (no deletion is opened at the
    // source). A path made only of deleted nodes is then not considered: give SRC in end_preds
    // (the empty path, which scores better) or free_end, as the head piece does.
    bool free_start = false;
    bool free_end = false;         // the path may end at any node, or be empty (end_preds unused)

    int size() const { return (int)base.size(); }
    void clear() {
        base.clear();
        pstart.assign(1, 0);
        plist.clear();
        end_preds.clear();
        lo.clear();
        hi.clear();
        free_start = free_end = false;
    }
    void add_node(char c) {
        base.push_back(c);
        pstart.push_back(pstart.back());
    }
    void add_pred(int u) {  // to the last node added
        plist.push_back(u);
        ++pstart.back();
    }
};

// DP operation, in alignment order: (v, j) = node v aligned to query offset j (match/mismatch),
// (-1, j) = query base j inserted, (v, -1) = node v deleted.
struct PoaOp {
    int v;
    int j;
};

class PoaDP {
public:
    // Best alignment of q[0..m) to a path of g (global in the query; in the graph global from
    // the source to the end unless free_start / free_end). Returns false if no alignment exists
    // within the band. Ties: diagonal over insertion over deletion, then the first predecessor.
    bool align(const LocalDag& g, const char* q, int m, int match, int mismatch, int gap_open, int gap_ext,
               int& score, std::vector<PoaOp>& ops);
    // Cells the DP computes for g and m (with the band if g has one).
    static long long cells(const LocalDag& g, int m);

private:
    struct Row {
        std::vector<int> H, F;
    };
    std::vector<Row> rows_;
    std::vector<int> free_rows_, slot_, last_, lo_, hi_;
    std::vector<size_t> tbo_, sideo_;
    std::vector<uint8_t> tb_;
    std::vector<uint16_t> sideD_, sideF_;
    std::vector<int> D_;
    std::vector<uint16_t> Dp_, Fp_;
    std::vector<uint8_t> Fx_;
    std::vector<int> prof_;
    std::vector<char> isend_;
    std::vector<PoaOp> rev_;
};

// Anchors of one pairwise alignment (align_circular of the query, as oriented by pa.strand, to a
// placed genome whose path steps are `steps`): every base of each run of >= min_run consecutive
// query positions mapped to consecutive path positions with identical bases (qmatch == 1).
// Appends (steps[qmap[p]], p): p in the ORIENTED, UNROTATED query (the caller rotates them into
// the frame).
void pair_anchors(const std::vector<int>& steps, const PairAln& pa, int min_run, std::vector<GAnchor>& out);

// Workspace of Graph::align (buffers reused between calls; Graph::align keeps one per thread).
// Cost: O(anchors log anchors) for the chain, O(rank window) per piece for its extraction, and
// the DP cells (reported in GraphAln::dp_cells); 16.5-kb genomes take ~5 ms at 1-10% and ~35 ms
// at 20-30% divergence (tests/test_graph.cpp --speed).
class GraphAligner {
public:
    GraphAln align(const Graph& g, const std::string& frame, const std::vector<GAnchor>& anchors, const PoaOpts& o);

private:
    struct Run {
        int i0, i1;  // anchors a_[i0 .. i1]
    };
    bool forward(const Graph& g, int b1, int b2, bool dist);
    void piece_between(const Graph& g, int b1, int b2, int p0, int m, const PoaOpts& o, GraphAln& out);
    void piece_head(const Graph& g, int b1, int m, const PoaOpts& o, GraphAln& out);
    void piece_tail(const Graph& g, int b0, int p0, int m, const PoaOpts& o, GraphAln& out);
    void run_dp(const PoaOpts& o, int p0, int m, GraphAln& out, bool widen = false);
    void unaligned(int p0, int m, GraphAln& out);
    void stamp_resize(int n);

    const std::string* frame_ = nullptr;
    std::vector<GAnchor> a_;
    std::vector<Run> runs_;
    // per-base scratch, valid where mark == epoch
    int epoch_ = 0;
    std::vector<int> fmark_, bmark_, dmin_, dmax_, emin_, emax_, local_;
    std::vector<int> nodes_;  // graph bases of the current piece, in rank order
    LocalDag dag_;
    std::vector<int> hlo_, hhi_;  // hull band of the current piece (piece_between), for run_dp's retry
    PoaDP dp_;
    std::vector<PoaOp> ops_, wops_;
};

}  // namespace pandia
