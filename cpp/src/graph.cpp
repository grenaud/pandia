// Construction graph, topological order, augmentation, compaction and GFA output (graph.hpp).
#include "graph.hpp"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <stdexcept>

namespace pandia {

// --------------------------------------------------------------------------------------------
// bases and edges

int Graph::add_base(char c, int comp) {
    const int id = (int)base_.size();
    base_.push_back(c);
    comp_.push_back(comp);
    out_.emplace_back();
    in_.emplace_back();
    rank_.push_back(-1);
    return id;
}

bool Graph::adj_has(const Adj& a, int code) const {
    if (a.e[0] == code || a.e[1] == code) return true;
    if (a.spill < 0) return false;
    const std::vector<int>& s = spill_[(size_t)a.spill];
    return std::find(s.begin(), s.end(), code) != s.end();
}

void Graph::adj_add(Adj& a, int code) {
    if (a.e[0] < 0) a.e[0] = code;
    else if (a.e[1] < 0) a.e[1] = code;
    else {
        if (a.spill < 0) {
            a.spill = (int)spill_.size();
            spill_.emplace_back();
        }
        spill_[(size_t)a.spill].push_back(code);
    }
}

void Graph::add_edge(int a, int b, bool closing) {
    const int cb = (b << 1) | (closing ? 1 : 0), ca = (a << 1) | (closing ? 1 : 0);
    if (adj_has(out_[(size_t)a], cb)) return;
    adj_add(out_[(size_t)a], cb);
    adj_add(in_[(size_t)b], ca);
    ++n_edges_;
}

bool Graph::has_edge(int a, int b) const { return adj_has(out_[(size_t)a], b << 1); }

// --------------------------------------------------------------------------------------------
// topological order: Kahn on the non-closing edges, component after component, FIFO queue
// seeded with the sources of the component by increasing base id. Components stay contiguous
// in the order and parallel branches interleave by distance from the sources, which keeps the
// rank window of a DP piece close to the piece itself.

void Graph::update_order() {
    const int n = n_bases();
    std::vector<int> indeg((size_t)n, 0);
    for (int b = 0; b < n; ++b)
        for_pred(b, [&](int, bool closing) {
            if (!closing) ++indeg[(size_t)b];
        });
    std::vector<std::vector<int>> src((size_t)n_comp_);
    for (int b = 0; b < n; ++b)
        if (indeg[(size_t)b] == 0) src[(size_t)comp_[(size_t)b]].push_back(b);
    order_.clear();
    order_.reserve((size_t)n);
    rank_.assign((size_t)n, -1);
    for (int c = 0; c < n_comp_; ++c) {
        size_t head = order_.size();
        for (int b : src[(size_t)c]) order_.push_back(b);
        while (head < order_.size()) {
            const int a = order_[head++];
            for_succ(a, [&](int b, bool closing) {
                if (!closing && --indeg[(size_t)b] == 0) order_.push_back(b);
            });
        }
    }
    if ((int)order_.size() != n) throw std::logic_error("graph: cycle without closing edges (invariant D)");
    for (int r = 0; r < n; ++r) rank_[(size_t)order_[(size_t)r]] = r;
}

// --------------------------------------------------------------------------------------------
// paths

std::string Graph::path_seq(int i) const {
    const std::vector<int>& p = paths_[(size_t)i];
    std::string s(p.size(), 'N');
    for (size_t t = 0; t < p.size(); ++t) s[t] = base_[(size_t)p[t]];
    return s;
}

int Graph::add_founder(const std::string& frame) {
    const int c = n_comp_++;
    std::vector<int> steps(frame.size());
    for (size_t t = 0; t < frame.size(); ++t) {
        steps[t] = add_base(frame[t], c);
        if (t > 0) add_edge(steps[t - 1], steps[t], false);
    }
    if (!steps.empty()) add_edge(steps.back(), steps.front(), true);
    paths_.push_back(std::move(steps));
    path_comp_.push_back(c);
    update_order();
    return n_paths() - 1;
}

int Graph::augment(const std::string& frame, const GraphAln& aln) {
    const int Lq = (int)frame.size();
    std::vector<int> use((size_t)Lq, -1);
    // Reused bases must be strictly increasing in rank along the frame (true for alignments
    // made by align(); checked anyway so that invariants P and D hold for any input).
    int last_rank = -1, comp = -1;
    for (size_t i = 0; i < aln.cols.size(); ++i) {
        const GCol& c = aln.cols[i];
        if (c.b < 0 || c.q < 0 || c.q >= Lq || c.b >= n_bases()) continue;
        if (!aln.lab.empty() && !aln.lab[i]) continue;
        if (base_[(size_t)c.b] != frame[(size_t)c.q] || use[(size_t)c.q] >= 0) continue;
        if (rank_[(size_t)c.b] <= last_rank || (comp >= 0 && comp_[(size_t)c.b] != comp)) continue;
        last_rank = rank_[(size_t)c.b];
        comp = comp_[(size_t)c.b];
        use[(size_t)c.q] = c.b;
    }
    if (comp < 0) comp = n_comp_++;
    std::vector<int> steps((size_t)Lq);
    for (int p = 0; p < Lq; ++p) {
        steps[(size_t)p] = use[(size_t)p] >= 0 ? use[(size_t)p] : add_base(frame[(size_t)p], comp);
        if (p > 0) add_edge(steps[(size_t)p - 1], steps[(size_t)p], false);
    }
    if (Lq > 0) add_edge(steps.back(), steps.front(), true);
    paths_.push_back(std::move(steps));
    path_comp_.push_back(comp);
    update_order();
    return n_paths() - 1;
}

bool Graph::check(const std::vector<std::string>* frames, std::string* err) const {
    auto fail = [&](const std::string& m) {
        if (err) *err = m;
        return false;
    };
    const int n = n_bases();
    if ((int)order_.size() != n || (int)rank_.size() != n) return fail("order size");
    for (int r = 0; r < n; ++r)
        if (order_[(size_t)r] < 0 || order_[(size_t)r] >= n || rank_[(size_t)order_[(size_t)r]] != r)
            return fail("order is not a permutation");
    long long ne = 0;
    for (int a = 0; a < n; ++a) {
        bool bad = false;
        for_succ(a, [&](int b, bool closing) {
            ++ne;
            if (b < 0 || b >= n) {
                bad = true;
                return;
            }
            if (!closing && rank_[(size_t)a] >= rank_[(size_t)b]) bad = true;     // D
            if (comp_[(size_t)a] != comp_[(size_t)b]) bad = true;                 // components
            if (!adj_has(in_[(size_t)b], (a << 1) | (closing ? 1 : 0))) bad = true;  // symmetric store
        });
        if (bad) return fail("edge out of " + std::to_string(a) + " violates D, components or the edge store");
    }
    if (ne != n_edges_) return fail("edge count");
    std::vector<int> seen((size_t)n, -1);
    for (int i = 0; i < n_paths(); ++i) {
        const std::vector<int>& p = paths_[(size_t)i];
        const std::string who = "path " + std::to_string(i) + ": ";
        if (frames && (size_t)i < frames->size() && path_seq(i) != (*frames)[(size_t)i])
            return fail(who + "does not spell its frame");
        for (size_t t = 0; t < p.size(); ++t) {
            const int b = p[t];
            if (b < 0 || b >= n) return fail(who + "bad base id");
            if (seen[(size_t)b] == i) return fail(who + "visits a base twice");
            seen[(size_t)b] = i;
            if (comp_[(size_t)b] != path_comp_[(size_t)i]) return fail(who + "leaves its component");
            if (t > 0 && !has_edge(p[t - 1], b)) return fail(who + "consecutive steps without an edge");
        }
        if (!p.empty() && !adj_has(out_[(size_t)p.back()], (p.front() << 1) | 1)) return fail(who + "no closing edge");
    }
    return true;
}

// --------------------------------------------------------------------------------------------
// compaction

CompactGraph Graph::compact(int chop) const {
    if (chop < 1) chop = 1;
    const int n = n_bases();
    CompactGraph cg;
    // A base continues the node of its predecessor a iff it has exactly one incoming edge, which
    // is a non-closing edge from a, a has exactly one outgoing edge (to it), and no path starts
    // at it (implied: a path's first base has a closing in-edge, except a 1-base path).
    std::vector<char> path_start((size_t)n, 0);
    for (const auto& p : paths_)
        if (!p.empty()) path_start[(size_t)p.front()] = 1;
    auto continues = [&](int b, int& a) {
        int cnt = 0;
        bool closing_in = false;
        for_pred(b, [&](int u, bool closing) {
            ++cnt;
            a = u;
            closing_in |= closing;
        });
        if (cnt != 1 || closing_in || path_start[(size_t)b]) return false;
        int out = 0;
        for_succ(a, [&](int, bool) { ++out; });
        return out == 1;
    };
    std::vector<int> chain_of((size_t)n, -1), off((size_t)n, 0);
    std::vector<int> chain_first, chain_len;
    for (int r = 0; r < n; ++r) {
        const int b = order_[(size_t)r];
        int a = -1;
        if (continues(b, a)) {
            const int c = chain_of[(size_t)a];
            chain_of[(size_t)b] = c;
            off[(size_t)b] = off[(size_t)a] + 1;
            ++chain_len[(size_t)c];
        } else {
            chain_of[(size_t)b] = (int)chain_first.size();
            chain_first.push_back(b);
            chain_len.push_back(1);
        }
    }
    // node ids: chains in order of their first base's rank (a topological order of the chains,
    // since an edge between chains goes from a last base to a later first base), pieces of a
    // chain consecutive
    std::vector<int> chain_node0(chain_first.size());
    int next_id = 1;
    for (size_t c = 0; c < chain_first.size(); ++c) {
        chain_node0[c] = next_id;
        next_id += (chain_len[c] + chop - 1) / chop;
    }
    cg.seq.assign((size_t)next_id - 1, std::string());
    cg.node_of_base.assign((size_t)n, 0);
    cg.offset_of_base.assign((size_t)n, 0);
    for (int b = 0; b < n; ++b) {
        const int c = chain_of[(size_t)b];
        const int id = chain_node0[(size_t)c] + off[(size_t)b] / chop;
        cg.node_of_base[(size_t)b] = id;
        cg.offset_of_base[(size_t)b] = off[(size_t)b] % chop;
    }
    for (size_t c = 0; c < chain_first.size(); ++c) {
        int b = chain_first[c];
        for (int t = 0; t < chain_len[c]; ++t) {
            cg.seq[(size_t)cg.node_of_base[(size_t)b] - 1].push_back(base_[(size_t)b]);
            if (t + 1 < chain_len[c]) {
                int nx = -1;
                for_succ(b, [&](int s, bool) { nx = s; });
                b = nx;
            }
        }
    }
    for (int a = 0; a < n; ++a) {
        const int id = cg.node_of_base[(size_t)a];
        if (cg.offset_of_base[(size_t)a] != cg.node_len(id) - 1) continue;  // not the node's last base
        for_succ(a, [&](int b, bool) { cg.edges.emplace_back(id, cg.node_of_base[(size_t)b]); });
    }
    std::sort(cg.edges.begin(), cg.edges.end());
    cg.edges.erase(std::unique(cg.edges.begin(), cg.edges.end()), cg.edges.end());
    for (const auto& p : paths_) {
        std::vector<int> steps;
        std::vector<long long> starts;
        long long pos = 0;
        for (size_t t = 0; t < p.size(); ++t) {
            const int b = p[t];
            if (cg.offset_of_base[(size_t)b] == 0) {
                steps.push_back(cg.node_of_base[(size_t)b]);
                starts.push_back(pos);
            } else if (t == 0 || cg.node_of_base[(size_t)p[t - 1]] != cg.node_of_base[(size_t)b]) {
                throw std::logic_error("compact: a path enters a node after its first base");
            }
            ++pos;
        }
        cg.paths.push_back(std::move(steps));
        cg.starts.push_back(std::move(starts));
        cg.length.push_back(pos);
    }
    return cg;
}

long long CompactGraph::total_bp() const {
    long long t = 0;
    for (const auto& s : seq) t += (long long)s.size();
    return t;
}

int CompactGraph::find_step(int i, int id) const {
    const std::vector<int>& p = paths[(size_t)i];
    const auto it = std::lower_bound(p.begin(), p.end(), id);
    return (it != p.end() && *it == id) ? (int)(it - p.begin()) : -1;
}

int CompactGraph::step_at(int i, long long x) const {
    const std::vector<long long>& s = starts[(size_t)i];
    return (int)(std::upper_bound(s.begin(), s.end(), x) - s.begin()) - 1;
}

void write_gfa(const CompactGraph& cg, const std::vector<std::string>& names, const std::string& path) {
    if (names.size() != cg.paths.size()) throw std::runtime_error("write_gfa: one name per path is needed");
    std::FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("cannot write " + path);
    std::vector<char> buf(1 << 20);
    std::setvbuf(f, buf.data(), _IOFBF, buf.size());
    std::fputs("H\tVN:Z:1.0\n", f);
    for (size_t i = 0; i < cg.seq.size(); ++i) std::fprintf(f, "S\t%zu\t%s\n", i + 1, cg.seq[i].c_str());
    for (const auto& e : cg.edges) std::fprintf(f, "L\t%d\t+\t%d\t+\t0M\n", e.first, e.second);
    for (size_t i = 0; i < cg.paths.size(); ++i) {
        std::fprintf(f, "P\t%s\t", names[i].c_str());
        const std::vector<int>& p = cg.paths[i];
        for (size_t t = 0; t < p.size(); ++t) std::fprintf(f, t ? ",%d+" : "%d+", p[t]);
        std::fputs("\t*\n", f);
    }
    const bool ok = std::ferror(f) == 0;
    if (std::fclose(f) != 0 || !ok) throw std::runtime_error("error writing " + path);
}

}  // namespace pandia
