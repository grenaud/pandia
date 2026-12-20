// In-house variation graph (DESIGN_GRAPH.md, sections 1, 3.4-3.7, 4 and 5).
//
// The construction graph has ONE NODE PER BASE (as SPOA/abPOA): directed, every path forward.
// Each placed genome is a circular path that spells its FRAME (its working sequence, oriented and
// rotated as placed): step i is followed by step i+1 and the last step by the first through a
// CLOSING edge. Invariants (Graph::check):
//   P  a path spells exactly its frame, visits each base at most once, and consecutive steps
//      are joined by a (non-closing) edge; a closing edge joins the last step to the first.
//   D  the graph without closing edges is acyclic; order()/rank() is a topological order of it
//      (Kahn, one component after the other, FIFO with sources by increasing base id),
//      recomputed after every add_founder / augment.
// Every founder (the seed, a genome that founds a new component) starts a disconnected
// component; augment() only joins bases of the component of the anchors.
//
// Typical use by the pipeline (one genome at a time, in guide-tree order):
//     Graph g;
//     int s = g.add_founder(seed_frame);                       // path 0, component 0
//     ...
//     std::vector<GAnchor> anchors = ...;                      // (base, frame position) pairs
//     GraphAln a = g.align(frame, anchors, popts);             // poa.cpp
//     int p = g.augment(frame, a);                             // new path, graph updated
//     ...
//     CompactGraph cg = g.compact(32);                         // GFA nodes, paths as node lists
//     write_gfa(cg, names, "out.gfa");
//
// Memory: 1 byte + 4 ints per base plus 2 inline edges each way (most bases have one
// predecessor and one successor; more spill to an overflow store), int32 ids.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "align.hpp"

namespace pandia {

// --------------------------------------------------------------------------------------------
// Alignment of a genome to the graph (computed by poa.cpp, consumed by Graph::augment).

// One anchor: query frame position p is homologous to (and has the same base as) graph base b.
struct GAnchor {
    int b;
    int p;
};

// Column of a graph alignment, in query order: b = graph base or -1 (query base inserted),
// q = query frame position or -1 (graph base deleted, i.e. skipped between used bases).
struct GCol {
    int b;
    int q;
};

struct PoaOpts {
    // Scores (match, mismatch, gap_open, gap_ext; a gap of length L scores gap_open + L*gap_ext,
    // N mismatches everything) and clean-up parameters (clean_*) are taken from `align`, so the
    // graph alignment uses the same model as the pairwise aligner.
    AlignOpts align;
    long long band_threshold = 50000;   // pieces with more cells are banded
    int band_pad = 64;                  // band half-width added to the expected query offset range
    long long max_dp_cells = 50000000;  // larger (banded) pieces are left unaligned
    int end_pad = 64;                   // free ends: graph bases within (query gap + end_pad) of the anchor
    bool clean = true;                  // two-state clean-up of the columns (align.hpp clean_circular)
    // Bases removed from each end of every chained anchor run, so that the DP (not the
    // relative's route) chooses among the branches next to a variant: without it, two genomes
    // sharing a variant can create two routes with the same spelling (redundant bubbles).
    int anchor_trim = 3;
};

struct GraphAln {
    std::vector<GCol> cols;            // every query base exactly once, in frame order
    std::vector<signed char> cls;      // column class: 0 match, 1 mismatch, 2 gap open, 3 gap ext, -1 unaligned
    std::vector<char> lab;             // 1 = homologous, 0 = chance (clean-up) or unaligned
    // statistics over homologous columns (lab == 1)
    long long matches = 0, mismatches = 0, ins = 0, del = 0;
    long long aligned = 0;             // query bases in homologous match/mismatch columns
    double identity = 0.0;             // matches / (matches + mismatches + ins + del)
    double aligned_frac = 0.0;         // aligned / query length
    // work done
    int anchors_in = 0;                // anchors given (after removing invalid / duplicate ones)
    int runs = 0, runs_chained = 0;    // anchor runs, runs kept in the chain
    int anchors_chained = 0;           // anchors in the chained runs
    int pieces = 0, pieces_banded = 0, pieces_unaligned = 0;  // DP pieces (incl. the two free ends)
    int pieces_widened = 0;            // banded pieces redone with the hull band (see poa.hpp)
    long long unaligned_bp = 0;        // query bases in pieces left unaligned
    long long dp_cells = 0;            // DP cells computed
};

// --------------------------------------------------------------------------------------------
// Compacted graph (GFA nodes) with path indexes.

struct CompactGraph {
    std::vector<std::string> seq;             // node id i (1-based) has sequence seq[i-1]
    std::vector<std::pair<int, int>> edges;   // (from, to), 1-based ids, all '+' -> '+', sorted, unique
    // Paths in the same order as Graph::path(): node ids, all '+'. A path visits each node at
    // most once and node ids are in topological order, so every path is strictly increasing in
    // node id (find_step is a binary search). starts[i][s] = path coordinate of the first base
    // of step s; length[i] = path length (bp).
    std::vector<std::vector<int>> paths;
    std::vector<std::vector<long long>> starts;
    std::vector<long long> length;
    std::vector<int> node_of_base;            // construction base -> node id
    std::vector<int> offset_of_base;          // construction base -> offset in its node

    int n_nodes() const { return (int)seq.size(); }
    int node_len(int id) const { return (int)seq[(size_t)id - 1].size(); }
    long long total_bp() const;
    // Step index of node `id` in path i, -1 if the path does not visit it.
    int find_step(int i, int id) const;
    // Step containing path coordinate x (0 <= x < length[i]).
    int step_at(int i, long long x) const;
};

// Writes GFA 1.0: H, S, L ("+", "+", "0M"; closing edges included) and P lines (P-line name =
// names[i], steps "id+", overlaps "*"). names.size() must equal cg.paths.size(). Throws
// std::runtime_error if the file cannot be written.
void write_gfa(const CompactGraph& cg, const std::vector<std::string>& names, const std::string& path);

// --------------------------------------------------------------------------------------------

class Graph {
public:
    // ---- bases and edges
    int n_bases() const { return (int)base_.size(); }
    char base(int b) const { return base_[(size_t)b]; }
    int comp(int b) const { return comp_[(size_t)b]; }
    int add_base(char c, int comp);
    // Adds a -> b (no-op if an edge a -> b with the same flag exists).
    void add_edge(int a, int b, bool closing);
    bool has_edge(int a, int b) const;          // non-closing edge a -> b
    long long n_edges() const { return n_edges_; }
    // f(int other, bool closing) for every successor / predecessor
    template <class F>
    void for_succ(int a, F&& f) const {
        visit(out_[(size_t)a], f);
    }
    template <class F>
    void for_pred(int b, F&& f) const {
        visit(in_[(size_t)b], f);
    }

    // ---- topological order (invariant D)
    const std::vector<int>& order() const { return order_; }
    int rank(int b) const { return rank_[(size_t)b]; }
    void update_order();

    // ---- paths and components
    int n_paths() const { return (int)paths_.size(); }
    const std::vector<int>& path(int i) const { return paths_[(size_t)i]; }
    int path_comp(int i) const { return path_comp_[(size_t)i]; }
    std::string path_seq(int i) const;
    int n_components() const { return n_comp_; }

    // A genome that starts a new component (the seed, or a founder of a new component): its
    // frame becomes a chain of new bases with a closing edge last -> first. Returns the path id.
    int add_founder(const std::string& frame);

    // Aligns a query frame to the graph (poa.cpp): anchors chained, pieces between them filled by
    // partial-order DP, clean-up. Does not modify the graph. Uses a thread-local workspace, so
    // concurrent calls on a const graph are safe. Anchors must refer to the query FRAME
    // coordinates (0 <= p < frame.size()); invalid, duplicate (same p or same b: the first one
    // is kept, so give the closest relatives' anchors first) or non-collinear ones are ignored.
    // Without anchors the query is left unaligned (augment would add it as new bases).
    GraphAln align(const std::string& frame, const std::vector<GAnchor>& anchors, const PoaOpts& opts) const;

    // Adds the aligned query as a new path: a query base aligned (homologous column) to a graph
    // base with the same letter reuses that base, any other query base becomes a new base;
    // missing edges are added, last -> first by a closing edge; the order is recomputed.
    // The path joins the component of its reused bases (a new component if it reuses none).
    // Returns the path id.
    int augment(const std::string& frame, const GraphAln& aln);

    // Checks invariants P (frames[i] = sequence of path i, if frames != nullptr) and D, the
    // edge store and the components. Returns false and sets *err on the first violation.
    bool check(const std::vector<std::string>* frames, std::string* err) const;

    // Maximal non-branching runs of bases (not across a closing edge or a path's first base),
    // chopped to at most `chop` bp; node ids 1.. in topological order.
    CompactGraph compact(int chop = 32) const;

private:
    struct Adj {
        int e[2] = {-1, -1};  // (other << 1) | closing; -1 empty
        int spill = -1;       // index into spill_ for edges beyond two
    };
    template <class F>
    void visit(const Adj& a, F& f) const {
        if (a.e[0] < 0) return;
        f(a.e[0] >> 1, (a.e[0] & 1) != 0);
        if (a.e[1] < 0) return;
        f(a.e[1] >> 1, (a.e[1] & 1) != 0);
        if (a.spill < 0) return;
        for (int x : spill_[(size_t)a.spill]) f(x >> 1, (x & 1) != 0);
    }
    bool adj_has(const Adj& a, int code) const;
    void adj_add(Adj& a, int code);

    std::vector<char> base_;
    std::vector<int> comp_;
    std::vector<Adj> out_, in_;
    std::vector<std::vector<int>> spill_;
    long long n_edges_ = 0;
    std::vector<int> order_, rank_;
    std::vector<std::vector<int>> paths_;
    std::vector<int> path_comp_;
    int n_comp_ = 0;
};

}  // namespace pandia
