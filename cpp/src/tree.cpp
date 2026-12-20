// Port of src/pandia/tree.py (neighbor joining, midpoint rooting, ladderization) and of
// pipeline._rename_newick. The arithmetic follows numpy step by step so that the tree, its
// branch lengths and the leaf order are bit-identical to the Python ones:
//  * row sums of the NJ matrix use numpy's pairwise summation (np.add.reduce on a
//    contiguous row),
//  * Q, branch lengths and the new distance row keep the Python evaluation order,
//  * ladderization keys are rounded like Python's round(x, 12) (correctly rounded decimal),
//    ties broken by the smallest leaf label compared as a string.
// Fused multiply-add contraction would change the last bits, so it is disabled here.
#pragma GCC optimize("fp-contract=off")

#include "tree.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace pandia {

namespace {

// numpy's pairwise_sum for float64 (numpy/_core/src/umath/loops_utils.h.src): blocks of
// 128 summed with 8 accumulators, larger arrays split in two halves (multiple of 8).
// np.add.reduce adds the result to the identity 0.0.
double pairwise_sum(const double* a, size_t n) {
    if (n < 8) {
        double res = 0.0;
        for (size_t i = 0; i < n; ++i) res += a[i];
        return res;
    }
    if (n <= 128) {
        double r[8];
        for (int j = 0; j < 8; ++j) r[j] = a[j];
        size_t i = 8;
        for (; i < n - (n % 8); i += 8)
            for (int j = 0; j < 8; ++j) r[j] += a[i + j];
        double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for (; i < n; ++i) res += a[i];
        return res;
    }
    size_t n2 = n / 2;
    n2 -= n2 % 8;
    return pairwise_sum(a, n2) + pairwise_sum(a + n2, n - n2);
}

struct Edge {
    int to;
    double w;
};
using Adj = std::vector<std::vector<Edge>>;  // node ids: leaves 0..n-1, then internal nodes

// tree.neighbor_joining. M is kept in n x n "slots": a joined node reuses the slot of its
// first child, since rows of removed nodes are never read again.
Adj neighbor_joining(const std::vector<double>& D, size_t n) {
    if (D.size() != n * n) throw std::invalid_argument("distance matrix shape mismatch");
    Adj adj(n);
    if (n == 1) return adj;
    if (n == 2) {
        adj[0].push_back({1, D[1]});
        adj[1].push_back({0, D[1]});
        return adj;
    }
    std::vector<double> M(D);                // slot matrix, row-major n x n
    std::vector<size_t> slot(2 * n, 0);      // node id -> slot
    for (size_t i = 0; i < n; ++i) slot[i] = i;
    std::vector<int> active(n);
    for (size_t i = 0; i < n; ++i) active[i] = static_cast<int>(i);
    int next_id = static_cast<int>(n);
    std::vector<double> row, r;
    std::vector<size_t> as;  // slots of the active nodes, in active order
    adj.reserve(2 * n);
    while (active.size() > 2) {
        const size_t m = active.size();
        as.resize(m);
        for (size_t a = 0; a < m; ++a) as[a] = slot[active[a]];
        // r = sub.sum(axis=1)
        r.resize(m);
        row.resize(m);
        for (size_t a = 0; a < m; ++a) {
            const double* Ma = &M[as[a] * n];
            for (size_t b = 0; b < m; ++b) row[b] = Ma[as[b]];
            r[a] = pairwise_sum(row.data(), m);
        }
        // Q = (m - 2) * sub - r[:, None] - r[None, :], diagonal = inf; first minimum in
        // row-major order
        const double fm2 = static_cast<double>(m - 2);
        double best = std::numeric_limits<double>::infinity();
        size_t ba = 0, bb = 0;
        bool found = false;
        for (size_t a = 0; a < m; ++a) {
            const double* Ma = &M[as[a] * n];
            for (size_t b = 0; b < m; ++b) {
                const double qv = a == b ? std::numeric_limits<double>::infinity() : fm2 * Ma[as[b]] - r[a] - r[b];
                // np.argmin: first minimum; a NaN (not expected) wins like in numpy
                const bool take = !found || (!std::isnan(best) && (std::isnan(qv) || qv < best));
                if (take) {
                    best = qv;
                    ba = a;
                    bb = b;
                    found = true;
                }
            }
        }
        const int i = active[ba], j = active[bb];
        const size_t si = slot[i], sj = slot[j];
        const double dij = M[si * n + sj];
        double li = 0.5 * dij + (r[ba] - r[bb]) / static_cast<double>(2 * (m - 2));
        double lj = dij - li;
        if (li < 0) {  // move the negative length to the sister branch
            li = 0.0;
            lj = (0.0 > dij) ? 0.0 : dij;  // max(dij, 0.0)
        } else if (lj < 0) {
            li = (0.0 > dij) ? 0.0 : dij;
            lj = 0.0;
        }
        const int u = next_id++;
        adj.push_back({{i, li}, {j, lj}});
        adj[i].push_back({u, li});
        adj[j].push_back({u, lj});
        // newrow = 0.5 * (M[i, :] + M[j, :] - dij) for the nodes that stay active
        std::vector<int> nact;
        nact.reserve(m - 1);
        for (int x : active)
            if (x != i && x != j) nact.push_back(x);
        const size_t su = si;
        for (int x : nact) {
            const size_t sx = slot[x];
            const double v = 0.5 * (M[si * n + sx] + M[sj * n + sx] - dij);
            M[su * n + sx] = v;
            M[sx * n + su] = v;
        }
        M[su * n + su] = 0.0;
        slot[u] = su;
        nact.push_back(u);
        active.swap(nact);
    }
    const int i = active[0], j = active[1];
    double d = M[slot[i] * n + slot[j]];
    if (0.0 > d) d = 0.0;  // max(M[i, j], 0.0)
    adj[i].push_back({j, d});
    adj[j].push_back({i, d});
    return adj;
}

// tree._farthest: farthest leaf from start (largest distance, then smallest id) and the
// parent pointers (node -> (parent, branch length)) of the traversal.
int farthest(const Adj& adj, int start, double& dist_out, std::vector<std::pair<int, double>>& parent) {
    const size_t N = adj.size();
    std::vector<double> dist(N, 0.0);
    std::vector<char> seen(N, 0);
    parent.assign(N, {-1, 0.0});
    seen[start] = 1;
    std::vector<int> stack{start};
    while (!stack.empty()) {
        const int x = stack.back();
        stack.pop_back();
        for (const Edge& e : adj[x]) {
            if (seen[e.to]) continue;
            seen[e.to] = 1;
            dist[e.to] = dist[x] + e.w;
            parent[e.to] = {x, e.w};
            stack.push_back(e.to);
        }
    }
    int best = -1;
    for (size_t v = 0; v < N; ++v) {
        if (adj[v].size() > 1 || static_cast<int>(v) == start) continue;
        if (best < 0 || dist[v] > dist[best]) best = static_cast<int>(v);
    }
    if (best < 0) best = start;
    dist_out = dist[best];
    return best;
}

std::unique_ptr<TreeNode> build(const Adj& adj, int v, int frm, double length, const std::vector<std::string>& labels) {
    auto node = std::make_unique<TreeNode>();
    if (static_cast<size_t>(v) < labels.size()) node->name = labels[v];
    node->length = length;
    for (const Edge& e : adj[v])
        if (e.to != frm) node->children.push_back(build(adj, e.to, v, e.w, labels));
    return node;
}

// tree.midpoint_root
std::unique_ptr<TreeNode> midpoint_root(const Adj& adj, const std::vector<std::string>& labels) {
    const size_t n = labels.size();
    if (n == 1) {
        auto leaf = std::make_unique<TreeNode>();
        leaf->name = labels[0];
        return leaf;
    }
    std::vector<std::pair<int, double>> parent;
    double total = 0.0;
    const int a = farthest(adj, 0, total, parent);
    const int b = farthest(adj, a, total, parent);
    const double half = total / 2.0;
    int x = b;
    double acc = 0.0;
    for (;;) {
        const auto pw = parent[x];
        if (pw.first == -1) throw std::runtime_error("midpoint not found");
        if (acc + pw.second >= half) break;
        acc += pw.second;
        x = pw.first;
    }
    const int p = parent[x].first;
    const double w = parent[x].second;
    const double dx = half - acc;
    double dp = w - dx;
    if (0.0 > dp) dp = 0.0;  // max(w - dx, 0.0)
    auto root = std::make_unique<TreeNode>();
    root->children.push_back(build(adj, x, p, dx, labels));
    root->children.push_back(build(adj, p, x, dp, labels));
    return root;
}

// Python's round(x, 12): x rounded to the nearest 12-decimal value (half-even on the exact
// binary value, as glibc's printf), converted back to the nearest double.
double round12(double x) {
    if (!std::isfinite(x)) return x;
    char buf[512];
    std::snprintf(buf, sizeof buf, "%.12f", x);
    return std::strtod(buf, nullptr);
}

struct Stats {
    double h = 0.0;        // _h: height
    double m = 0.0;        // _m: mean depth
    size_t nleaves = 1;
    std::string minleaf;   // min(node.leaves())
};

// tree.ladderize (with _cache_stats); returns the node's statistics.
Stats ladderize(TreeNode& node, int mode) {
    Stats st;
    if (node.is_leaf()) {
        st.minleaf = node.name;
        return st;
    }
    std::vector<Stats> cs;
    cs.reserve(node.children.size());
    for (auto& c : node.children) cs.push_back(ladderize(*c, mode));
    // _cache_stats, with the children still in their current order
    bool first = true;
    double tot = 0.0;
    size_t cnt = 0;
    for (size_t i = 0; i < cs.size(); ++i) {
        const double hv = node.children[i]->length + cs[i].h;
        if (first || hv > st.h) st.h = hv;
        first = false;
        tot += (node.children[i]->length + cs[i].m) * static_cast<double>(cs[i].nleaves);
        cnt += cs[i].nleaves;
        if (i == 0 || cs[i].minleaf < st.minleaf) st.minleaf = cs[i].minleaf;
    }
    st.m = tot / static_cast<double>(cnt);
    st.nleaves = cnt;

    struct Key {
        double k0, k1;
        const std::string* leaf;
        size_t idx;
    };
    std::vector<Key> keys(cs.size());
    for (size_t i = 0; i < cs.size(); ++i) {
        const double len = node.children[i]->length;
        double a, b;
        if (mode == 0) {         // branch
            a = len;
            b = cs[i].h;
        } else if (mode == 1) {  // height
            a = len + cs[i].h;
            b = len;
        } else {                 // mean
            a = len + cs[i].m;
            b = len;
        }
        keys[i] = Key{round12(a), round12(b), &cs[i].minleaf, i};
    }
    std::stable_sort(keys.begin(), keys.end(), [](const Key& x, const Key& y) {
        if (x.k0 != y.k0) return x.k0 < y.k0;
        if (x.k1 != y.k1) return x.k1 < y.k1;
        return *x.leaf < *y.leaf;
    });
    std::vector<std::unique_ptr<TreeNode>> sorted;
    sorted.reserve(keys.size());
    for (const Key& k : keys) sorted.push_back(std::move(node.children[k.idx]));
    node.children.swap(sorted);
    return st;
}

void collect_leaves(const TreeNode& node, std::vector<const TreeNode*>& out) {
    if (node.is_leaf()) {
        out.push_back(&node);
        return;
    }
    for (const auto& c : node.children) collect_leaves(*c, out);
}

// tree._nwk_label
std::string nwk_label(const std::string& s) {
    if (s.find_first_of(" ():;,[]'") == std::string::npos) return s;
    std::string q = "'";
    for (char c : s) {
        if (c == '\'') q += "''";
        else q += c;
    }
    return q + "'";
}

std::string fmt_g6(double x) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.6g", x);
    return buf;
}

std::unordered_map<std::string, int> label_index(const std::vector<std::string>& labels) {
    std::unordered_map<std::string, int> idx;
    for (size_t i = 0; i < labels.size(); ++i) idx.emplace(labels[i], static_cast<int>(i));
    return idx;
}

void newick_rec(const TreeNode& n, const std::unordered_map<std::string, int>& idx,
                const std::vector<std::string>& names, std::string& out) {
    if (n.is_leaf()) {
        out += nwk_label(names.at(static_cast<size_t>(idx.at(n.name))));
    } else {
        out += '(';
        for (size_t i = 0; i < n.children.size(); ++i) {
            if (i) out += ',';
            newick_rec(*n.children[i], idx, names, out);
        }
        out += ')';
    }
    out += ':';
    out += fmt_g6(n.length);
}

}  // namespace

std::vector<int> ladder_order(const std::vector<double>& D, const std::vector<std::string>& labels,
                              const std::string& mode, std::unique_ptr<TreeNode>& root) {
    int imode;
    if (mode == "branch") imode = 0;
    else if (mode == "height") imode = 1;
    else if (mode == "mean") imode = 2;
    else throw std::invalid_argument("unknown ladder mode " + mode);
    const size_t n = labels.size();
    if (n == 0) {
        root.reset();
        return {};
    }
    Adj adj = neighbor_joining(D, n);
    root = midpoint_root(adj, labels);
    ladderize(*root, imode);
    std::vector<const TreeNode*> leaves;
    collect_leaves(*root, leaves);
    const auto idx = label_index(labels);
    std::vector<int> order;
    order.reserve(leaves.size());
    for (const TreeNode* l : leaves) order.push_back(idx.at(l->name));
    return order;
}

std::string newick_named(const TreeNode& root, const std::vector<std::string>& labels,
                         const std::vector<std::string>& names) {
    const auto idx = label_index(labels);
    if (root.is_leaf()) return nwk_label(names.at(static_cast<size_t>(idx.at(root.name)))) + ";";
    std::string out = "(";
    for (size_t i = 0; i < root.children.size(); ++i) {
        if (i) out += ',';
        newick_rec(*root.children[i], idx, names, out);
    }
    out += ");";
    return out;
}

}  // namespace pandia
