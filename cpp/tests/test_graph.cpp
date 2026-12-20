// Tests of the in-house variation graph (src/graph.cpp) and the partial-order aligner
// (src/poa.cpp); DESIGN_GRAPH.md section 6.
//
// usage: test_graph [--quick] [--speed | --only-speed] [--seed N] [-v]
//   (no argument: every test, with the speed runs at reduced size; --speed: full-size speed
//   runs, 100 + 50 genomes; --only-speed: only those)
//
//  (a) PoaDP against brute force on small random DAGs: best score over all allowed paths with
//      Gotoh pairwise alignment == DP score, for global / free start / free end pieces; the
//      returned operations are a valid path and rescore to the DP score; full-width bands give
//      the same score, random bands a valid alignment no better than the unbanded one.
//  (b) simulated progressive runs (random 16.5 kb genomes with substitutions, short indels, a
//      long insertion, an inversion, a duplicated region): invariants P and D after every
//      augmentation; compaction (paths spell the frames, GFA written and read back); homology
//      of the reused bases against the simulation truth.
//  (c) re-adding a genome already in the graph, with sparse anchors (so the DP crosses the
//      bubbles), gives an all-match path equal to its existing path and adds nothing.
//  (d) SNP, insertion, deletion, inversion and duplicated region each give the expected bubble.
//  (e) band widening: a query indel inside a bubble of unequal branches, in one banded piece.
//  speed: align + augment of 100 genomes at 1-10% divergence and 50 at 20-30% (ms per genome,
//      DP cells), anchors from align_circular to the 4 closest placed genomes.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "align.hpp"
#include "graph.hpp"
#include "poa.hpp"
#include "rng.hpp"

using namespace pandia;

static int g_fail = 0;
static bool g_verbose = false;
static int g_trim = -1;  // --trim N: PoaOpts::anchor_trim (default: the library's)
#define CHECK(cond, ...)                                              \
    do {                                                              \
        if (!(cond)) {                                                \
            ++g_fail;                                                 \
            std::fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            std::fprintf(stderr, __VA_ARGS__);                        \
            std::fprintf(stderr, "\n");                               \
        }                                                             \
    } while (0)

using Rng = std::mt19937_64;
static const int MA = 1, MI = -1, GO = -2, GE = -1;

static double now_ms() {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static int rnd(Rng& r, int a, int b) { return pandia::uniform_int_distribution<int>(a, b)(r); }
static double unif(Rng& r) { return pandia::uniform_real_distribution<double>(0, 1)(r); }

static std::string random_seq(Rng& r, int n) {
    static const char* B = "ACGT";
    std::string s((size_t)n, 'A');
    for (char& c : s) c = B[rnd(r, 0, 3)];
    return s;
}

static std::string rc(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
    return r;
}

// =============================================================================================
// (a) brute force

static int gotoh_global(const std::string& a, const std::string& b) {
    const int n = (int)a.size(), m = (int)b.size();
    const int NEG = -1000000;
    std::vector<std::vector<int>> H(n + 1, std::vector<int>(m + 1, NEG)), E = H, F = H;
    H[0][0] = 0;
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= m; ++j) {
            if (i == 0 && j == 0) continue;
            int e = NEG, f = NEG, h = NEG;
            if (j > 0) e = std::max(H[i][j - 1] + GO + GE, E[i][j - 1] + GE);
            if (i > 0) f = std::max(H[i - 1][j] + GO + GE, F[i - 1][j] + GE);
            if (i > 0 && j > 0) h = H[i - 1][j - 1] + ((a[i - 1] == b[j - 1] && a[i - 1] != 'N') ? MA : MI);
            E[i][j] = e;
            F[i][j] = f;
            H[i][j] = std::max(h, std::max(e, f));
        }
    return H[n][m];
}

struct BruteDag {
    LocalDag d;
    std::vector<std::vector<int>> succ;
};

static bool has_pred(const LocalDag& d, int v, int u) {
    for (int k = d.pstart[(size_t)v]; k < d.pstart[(size_t)v + 1]; ++k)
        if (d.plist[(size_t)k] == u) return true;
    return false;
}
static bool is_end(const LocalDag& d, int v) {
    return d.free_end || std::find(d.end_preds.begin(), d.end_preds.end(), v) != d.end_preds.end();
}

static void enum_paths(const BruteDag& g, int v, std::string& s, const std::string& q, int& best) {
    s.push_back(g.d.base[(size_t)v]);
    if (is_end(g.d, v)) best = std::max(best, gotoh_global(s, q));
    for (int w : g.succ[(size_t)v]) enum_paths(g, w, s, q, best);
    s.pop_back();
}

static int brute(const BruteDag& g, const std::string& q) {
    int best = INT32_MIN;
    if (g.d.free_end || is_end(g.d, LocalDag::SRC)) best = gotoh_global("", q);
    std::string s;
    for (int v = 0; v < g.d.size(); ++v)
        if (g.d.free_start || has_pred(g.d, v, LocalDag::SRC)) enum_paths(g, v, s, q, best);
    return best;
}

// Validates ops (a path of the DAG, query consumed in order, inside the band) and rescores them.
static bool rescore(const LocalDag& d, const std::string& q, const std::vector<PoaOp>& ops, int& score,
                    std::string& why) {
    score = 0;
    int prev_v = LocalDag::SRC, j = 0;
    char prev_kind = 0;
    for (const PoaOp& op : ops) {
        const char kind = op.v < 0 ? 'I' : op.j < 0 ? 'D' : 'M';
        if (op.v >= 0) {
            if (op.v >= d.size()) return why = "bad node", false;
            const bool ok_pred = has_pred(d, op.v, prev_v) || (prev_v == LocalDag::SRC && d.free_start);
            if (!ok_pred) return why = "not a path", false;
            prev_v = op.v;
        }
        if (op.j >= 0) {
            if (op.j != j) return why = "query out of order", false;
            ++j;
        }
        if (op.v >= 0 && !d.lo.empty()) {
            const int jj = j;  // query offset after the operation
            if (jj < d.lo[(size_t)op.v] || jj > d.hi[(size_t)op.v]) return why = "outside the band", false;
        }
        if (kind == 'M') score += (d.base[(size_t)op.v] == q[(size_t)op.j] && q[(size_t)op.j] != 'N') ? MA : MI;
        else score += (kind == prev_kind ? 0 : GO) + GE;
        prev_kind = kind;
    }
    if (j != (int)q.size()) return why = "query not consumed", false;
    if (!d.free_end && !is_end(d, prev_v)) return why = "bad end", false;
    return true;
}

static void test_bruteforce(Rng& rng, int cases) {
    PoaDP dp;
    int n_ok = 0, n_band = 0;
    static const char* B = "ACGTN";
    for (int c = 0; c < cases; ++c) {
        BruteDag g;
        LocalDag& d = g.d;
        const int n = rnd(rng, 0, 7);
        const int mode = rnd(rng, 0, 3);
        d.free_start = mode & 1;
        d.free_end = (mode & 2) != 0;
        g.succ.assign((size_t)n, {});
        for (int v = 0; v < n; ++v) {
            d.add_node(B[rnd(rng, 0, c % 5 == 0 ? 4 : 3)]);
            if (!d.free_start && (v == 0 || unif(rng) < 0.3)) d.add_pred(LocalDag::SRC);
            for (int u = 0; u < v; ++u)
                if (unif(rng) < 0.4) {
                    d.add_pred(u);
                    g.succ[(size_t)u].push_back(v);
                }
        }
        if (!d.free_end) {
            if (d.free_start || unif(rng) < 0.3) d.end_preds.push_back(LocalDag::SRC);  // see poa.hpp: free start
            for (int v = 0; v < n; ++v)
                if (v == n - 1 || unif(rng) < 0.3) d.end_preds.push_back(v);
        }
        const int m = rnd(rng, 0, 7);
        std::string q;
        for (int j = 0; j < m; ++j) q.push_back(B[rnd(rng, 0, c % 7 == 0 ? 4 : 3)]);
        const int bf = brute(g, q);
        int sc = 0;
        std::vector<PoaOp> ops;
        const bool ok = dp.align(d, q.data(), m, MA, MI, GO, GE, sc, ops);
        CHECK(ok == (bf > INT32_MIN), "case %d: DP ok=%d, brute force %d", c, ok, bf);
        if (!ok || bf == INT32_MIN) continue;
        CHECK(sc == bf, "case %d: DP score %d != brute force %d (n=%d m=%d mode=%d)", c, sc, bf, n, m, mode);
        int rs = 0;
        std::string why;
        CHECK(rescore(d, q, ops, rs, why), "case %d: invalid ops: %s", c, why.c_str());
        CHECK(rs == sc, "case %d: ops rescore to %d, DP %d", c, rs, sc);
        n_ok += sc == bf && rs == sc;
        // full-width band: same score; random band: valid and not better
        LocalDag db = d;
        db.lo.assign((size_t)n, 0);
        db.hi.assign((size_t)n, m);
        int sb = 0;
        CHECK(dp.align(db, q.data(), m, MA, MI, GO, GE, sb, ops) && sb == sc, "case %d: full band %d != %d", c, sb, sc);
        for (int v = 0; v < n; ++v) {
            db.lo[(size_t)v] = rnd(rng, -1, m);
            db.hi[(size_t)v] = db.lo[(size_t)v] + rnd(rng, 0, 3);
        }
        if (dp.align(db, q.data(), m, MA, MI, GO, GE, sb, ops)) {
            ++n_band;
            CHECK(sb <= sc, "case %d: banded %d > unbanded %d", c, sb, sc);
            CHECK(rescore(db, q, ops, rs, why) && rs == sb, "case %d: banded ops invalid (%s) or rescore %d != %d", c,
                  why.c_str(), rs, sb);
        }
    }
    std::printf("(a) brute force: %d cases, %d exact matches; %d random-band alignments checked\n", cases, n_ok,
                n_band);
}

// =============================================================================================
// simulation with truth: anc[i] = ancestral coordinate of base i (-1 inserted, -2 ambiguous)

struct Genome {
    std::string seq;
    std::vector<int> anc;
};

static Genome mutate(Rng& r, const Genome& a, double sub, double indel_ratio = 0.1) {
    static const char* B = "ACGT";
    pandia::geometric_distribution<int> geo(1.0 / 3.0);
    Genome g;
    for (size_t i = 0; i < a.seq.size(); ++i) {
        if (unif(r) < indel_ratio * sub) {
            const int len = 1 + geo(r);
            if (unif(r) < 0.5) {
                for (int t = 0; t < len; ++t) {
                    g.seq.push_back(B[rnd(r, 0, 3)]);
                    g.anc.push_back(-1);
                }
            } else {
                i += (size_t)len - 1;
                continue;
            }
        }
        char c = a.seq[i];
        if (unif(r) < sub) {
            char d;
            do d = B[rnd(r, 0, 3)];
            while (d == c);
            c = d;
        }
        g.seq.push_back(c);
        g.anc.push_back(a.anc[i]);
    }
    return g;
}

static void insert_random(Rng& r, Genome& g, int at, int len) {
    const std::string s = random_seq(r, len);
    g.seq.insert((size_t)at, s);
    g.anc.insert(g.anc.begin() + at, (size_t)len, -1);
}
static void invert(Genome& g, int at, int len) {
    g.seq.replace((size_t)at, (size_t)len, rc(g.seq.substr((size_t)at, (size_t)len)));
    for (int t = 0; t < len; ++t) g.anc[(size_t)(at + t)] = -1;
}
static void duplicate(Genome& g, int at, int len) {  // tandem: [at, at+len) twice
    const std::string s = g.seq.substr((size_t)at, (size_t)len);
    g.seq.insert((size_t)(at + len), s);
    for (int t = 0; t < len; ++t) g.anc[(size_t)(at + t)] = -2;
    g.anc.insert(g.anc.begin() + at + len, (size_t)len, -2);
}

// Anchors for `frame` from its alignments to placed paths (closest first), as the pipeline
// does (frames are not rotated in these simulations, so frame position = query position).
static std::vector<GAnchor> anchors_for(const Graph& g, const std::string& frame, const std::vector<int>& rel_paths,
                                        const AlignOpts& ao, double& t_ms) {
    const double t0 = now_ms();
    std::vector<GAnchor> an;
    for (int pth : rel_paths) {
        const PairAln pa = align_circular(g.path_seq(pth), frame, ao);
        if (!pa.ok || pa.strand != '+') continue;
        pair_anchors(g.path(pth), pa, 12, an);
    }
    t_ms += now_ms() - t0;
    return an;
}

struct RunStats {
    double t_anchor = 0, t_align = 0, t_augment = 0;
    long long cells = 0, max_cells = 0;
    int pieces = 0, banded = 0, unal = 0;
    long long unal_bp = 0;
    long long reuse_ok = 0, reuse_bad = 0, reuse_bad_near = 0, reuse_ins = 0, reuse_insg = 0;
    double max_align_ms = 0;
    int n = 0;
};

// Progressive run: genomes in order, each aligned to the graph with anchors from its R closest
// placed genomes (closest = smallest `branch` sum, star phylogeny), then augmented. Checks
// invariants after every augmentation and the homology of reused bases.
static Graph progressive(const std::vector<Genome>& gs, const std::vector<double>& branch, const PoaOpts& po,
                         RunStats& st, bool check_each, const char* label) {
    Graph g;
    std::vector<std::string> frames;
    std::vector<int> label_of;  // graph base -> ancestral coordinate of the genome base that created it
    frames.push_back(gs[0].seq);
    g.add_founder(gs[0].seq);
    label_of = gs[0].anc;
    std::string err;
    CHECK(g.check(&frames, &err), "%s founder: %s", label, err.c_str());
    for (size_t i = 1; i < gs.size(); ++i) {
        std::vector<int> rel(i);
        for (size_t j = 0; j < i; ++j) rel[j] = (int)j;
        std::stable_sort(rel.begin(), rel.end(), [&](int a, int b) { return branch[(size_t)a] < branch[(size_t)b]; });
        if (rel.size() > 4) rel.resize(4);
        const std::vector<GAnchor> an = anchors_for(g, gs[i].seq, rel, po.align, st.t_anchor);
        const double t0 = now_ms();
        const GraphAln a = g.align(gs[i].seq, an, po);
        const double t1 = now_ms();
        const int nb0 = g.n_bases();
        const int pid = g.augment(gs[i].seq, a);
        const double t2 = now_ms();
        st.t_align += t1 - t0;
        st.t_augment += t2 - t1;
        st.max_align_ms = std::max(st.max_align_ms, t1 - t0);
        st.cells += a.dp_cells;
        st.max_cells = std::max(st.max_cells, a.dp_cells);
        st.pieces += a.pieces;
        st.banded += a.pieces_banded;
        st.unal += a.pieces_unaligned;
        st.unal_bp += a.unaligned_bp;
        ++st.n;
        frames.push_back(gs[i].seq);
        const std::vector<int>& p = g.path(pid);
        for (size_t t = 0; t < p.size(); ++t) {
            const int b = p[t], x = gs[i].anc[t];
            if (b >= nb0) {
                label_of.push_back(x);
                continue;
            }
            if (x == -2 || label_of[(size_t)b] == -2) continue;
            const int lb = label_of[(size_t)b];
            if (x < 0) ++st.reuse_ins;              // inserted query base reused (chance match)
            else if (lb == x) ++st.reuse_ok;
            else if (lb < 0) ++st.reuse_insg;       // reuses an inserted graph base (indel placement)
            else {
                ++st.reuse_bad;
                st.reuse_bad_near += std::abs(lb - x) <= 10;
                if (g_verbose && std::abs(lb - x) > 10)
                    std::printf("    far: genome %zu pos %zu anc %d reuses base %d (anc %d)\n", i, t, x, b, lb);
            }
        }
        if (g_verbose)
            std::printf("  %s %zu: L=%zu anchors=%d runs=%d/%d id=%.3f al=%.3f pieces=%d banded=%d unal=%d cells=%lld "
                        "align %.2f ms augment %.2f ms bases=%d\n",
                        label, i, gs[i].seq.size(), a.anchors_in, a.runs_chained, a.runs, a.identity, a.aligned_frac,
                        a.pieces, a.pieces_banded, a.pieces_unaligned, a.dp_cells, t1 - t0, t2 - t1, g.n_bases());
        if (check_each || i + 1 == gs.size()) CHECK(g.check(&frames, &err), "%s after genome %zu: %s", label, i, err.c_str());
    }
    // compaction: paths spell the frames
    const CompactGraph cg = g.compact(32);
    for (int i = 0; i < g.n_paths(); ++i) {
        std::string s;
        for (int id : cg.paths[(size_t)i]) s += cg.seq[(size_t)id - 1];
        CHECK(s == frames[(size_t)i], "%s: compacted path %d does not spell its frame", label, i);
        CHECK((long long)s.size() == cg.length[(size_t)i], "%s: path length", label);
        for (size_t t = 1; t < cg.paths[(size_t)i].size(); ++t)
            CHECK(cg.paths[(size_t)i][t] > cg.paths[(size_t)i][t - 1], "%s: path not increasing in node id", label);
    }
    for (const auto& e : cg.edges) CHECK(e.first >= 1 && e.second >= 1, "%s: bad edge", label);
    for (const auto& s : cg.seq) CHECK(!s.empty() && s.size() <= 32, "%s: node length %zu", label, s.size());
    return g;
}

// Writes the GFA and reads it back: segments, links, paths consistent.
static void check_gfa(const Graph& g, const std::string& path) {
    const CompactGraph cg = g.compact(32);
    std::vector<std::string> names;
    for (int i = 0; i < g.n_paths(); ++i) names.push_back("g" + std::to_string(i));
    write_gfa(cg, names, path);
    std::ifstream in(path);
    std::string line;
    std::map<int, std::string> seg;
    std::set<std::pair<int, int>> links;
    std::map<std::string, std::vector<int>> paths;
    bool header = false;
    while (std::getline(in, line)) {
        std::vector<std::string> f;
        std::stringstream ss(line);
        for (std::string x; std::getline(ss, x, '\t');) f.push_back(x);
        if (f.empty()) continue;
        if (f[0] == "H") header = true;
        else if (f[0] == "S") seg[std::stoi(f[1])] = f[2];
        else if (f[0] == "L") {
            CHECK(f[2] == "+" && f[4] == "+" && f[5] == "0M", "GFA link format");
            links.insert({std::stoi(f[1]), std::stoi(f[3])});
        } else if (f[0] == "P") {
            std::vector<int> st;
            std::stringstream ps(f[2]);
            for (std::string x; std::getline(ps, x, ',');) {
                CHECK(x.back() == '+', "GFA path orientation");
                st.push_back(std::stoi(x.substr(0, x.size() - 1)));
            }
            paths[f[1]] = st;
        }
    }
    CHECK(header, "GFA header");
    CHECK((int)seg.size() == cg.n_nodes(), "GFA segment count");
    CHECK(links.size() == cg.edges.size(), "GFA link count");
    for (int i = 0; i < g.n_paths(); ++i) {
        const std::vector<int>& st = paths[names[(size_t)i]];
        std::string s;
        for (size_t t = 0; t < st.size(); ++t) {
            s += seg[st[t]];
            CHECK(links.count({st[t], st[(t + 1) % st.size()]}), "GFA: path %d step %zu without a link", i, t);
        }
        CHECK(s == g.path_seq(i), "GFA: path %d does not spell its sequence", i);
    }
}

// (c) re-adding genome i with sparse anchors (runs of 15 every 300 bp) gives an all-match path
// and changes nothing. With `exact`, the path must be the existing one; otherwise it may take an
// equivalent route (same spelling: e.g. a deletion in a homopolymer placed at two offsets by two
// genomes gives two routes spelling the same sequence). Returns the number of differing steps.
static size_t check_readd(const Graph& g0, int i, const PoaOpts& po, bool exact, const char* label) {
    Graph g = g0;
    const std::string frame = g.path_seq(i);
    std::vector<GAnchor> an;
    for (size_t p = 0; p < frame.size(); ++p)
        if (p % 300 < 15) an.push_back({g.path(i)[p], (int)p});
    const GraphAln a = g.align(frame, an, po);
    CHECK(a.mismatches == 0 && a.ins == 0 && a.del == 0 && a.matches == (long long)frame.size(),
          "%s re-add %d: matches %lld mismatches %lld ins %lld del %lld (L=%zu)", label, i, a.matches, a.mismatches,
          a.ins, a.del, frame.size());
    const int nb = g.n_bases();
    const long long ne = g.n_edges();
    const int pid = g.augment(frame, a);
    CHECK(g.n_bases() == nb && g.n_edges() == ne, "%s re-add %d: graph changed (%d -> %d bases, %lld -> %lld edges)",
          label, i, nb, g.n_bases(), ne, g.n_edges());
    size_t nd = 0;
    for (size_t u = 0; u < frame.size(); ++u) nd += g.path(pid)[u] != g.path(i)[u];
    CHECK(!exact || nd == 0, "%s re-add %d: path differs from the existing one at %zu of %zu steps", label, i, nd,
          frame.size());
    return nd;
}

// (b) and (c). snp_only: substitutions only (no indel, no rearrangement), so the true homology
// is unambiguous (almost every reused base must be the true homolog) and re-adding must give the
// same path.
static void test_progressive(Rng& rng, int n_genomes, int L, bool snp_only) {
    const Genome anc = [&] {
        Genome a;
        a.seq = random_seq(rng, L);
        for (int i = 0; i < L; ++i) a.anc.push_back(i);
        return a;
    }();
    std::vector<Genome> gs;
    std::vector<double> br;
    for (int i = 0; i < n_genomes; ++i) {
        const double b = 0.005 + 0.045 * unif(rng);
        Genome g = mutate(rng, anc, b, snp_only ? 0.0 : 0.1);
        const int k = snp_only ? 0 : i % 4;
        if (i > 0 && k == 1) insert_random(rng, g, rnd(rng, 100, (int)g.seq.size() - 100), rnd(rng, 300, 1000));
        if (i > 0 && k == 2) invert(g, rnd(rng, 100, (int)g.seq.size() - 2200), rnd(rng, 200, 2000));
        if (i > 0 && k == 3) duplicate(g, rnd(rng, 100, (int)g.seq.size() - 700), rnd(rng, 100, 500));
        gs.push_back(g);
        br.push_back(b);
    }
    PoaOpts po;
    if (g_trim >= 0) po.anchor_trim = g_trim;
    RunStats st;
    const char* label = snp_only ? "(b, SNPs)" : "(b)";
    const Graph g = progressive(gs, br, po, st, true, label);
    const std::string gfa = "pandia_test_graph.gfa";  // in the working directory (ctest: the build directory)
    check_gfa(g, gfa);
    std::remove(gfa.c_str());
    const double tot = (double)(st.reuse_ok + st.reuse_bad);
    std::printf("%s progressive: %d genomes of %d bp (%s): invariants P and D checked after each; graph %d bases %lld "
                "edges; homologous query bases reused: %lld with the true homolog, %lld with another one (%lld within "
                "10 bp), %lld an inserted graph base; inserted query bases reused %lld; GFA written and read back\n",
                label, n_genomes, L,
                snp_only ? "substitutions" : "substitutions, indels, long insertions, inversions, duplications",
                g.n_bases(), g.n_edges(), st.reuse_ok, st.reuse_bad, st.reuse_bad_near, st.reuse_insg, st.reuse_ins);
    // Substitutions only: an indel pair can outscore a cluster of mismatches (the DP, like the
    // pairwise aligner, then shifts a few bases locally), so a few misplaced bases are expected.
    // With indels, the truth itself is ambiguous where an indel can shift (repeats, homopolymers).
    if (snp_only) CHECK(st.reuse_bad <= 0.001 * tot, "%s reused bases with the wrong homolog: %lld", label, st.reuse_bad);
    else CHECK(st.reuse_bad <= 0.003 * tot, "%s too many reused bases with the wrong homolog: %lld of %.0f", label,
               st.reuse_bad, tot);
    size_t nd = 0, nl = 0;
    for (int i : {0, 1, 2, 3, n_genomes / 2, n_genomes - 1}) {
        nd += check_readd(g, i, po, snp_only, "(c)");
        nl += gs[(size_t)i].seq.size();
    }
    std::printf("(c%s) re-adding genomes 0-3, %d, %d with anchors every 300 bp: all-match, graph unchanged, %s "
                "(%zu of %zu steps on an equivalent route)\n",
                snp_only ? ", SNPs" : "", n_genomes / 2, n_genomes - 1,
                snp_only ? "same path" : "same spelling", nd, nl);
}

// =============================================================================================
// (d) bubbles

struct BubbleResult {
    int new_bases;
    int reused;
    long long new_edges;
    GraphAln aln;
    std::vector<int> path;
};

static BubbleResult add_variant(const std::string& founder, const std::string& var, int drop_lo, int drop_hi) {
    Graph g;
    g.add_founder(founder);
    PoaOpts po;
    if (g_trim >= 0) po.anchor_trim = g_trim;
    const PairAln pa = align_circular(founder, var, po.align);
    std::vector<GAnchor> an, kept;
    pair_anchors(g.path(0), pa, 12, an);
    for (const GAnchor& a : an)
        if (a.p < drop_lo || a.p >= drop_hi) kept.push_back(a);
    BubbleResult r;
    const long long ne = g.n_edges();
    r.aln = g.align(var, kept, po);
    const int pid = g.augment(var, r.aln);
    r.new_bases = g.n_bases() - (int)founder.size();
    r.new_edges = g.n_edges() - ne;
    r.path = g.path(pid);
    r.reused = 0;
    for (int b : r.path) r.reused += b < (int)founder.size();
    std::string err;
    std::vector<std::string> fr{founder, var};
    CHECK(g.check(&fr, &err), "bubble: %s", err.c_str());
    return r;
}

// (e) band widening (review of 0.2.0-dev): a piece holding a bubble whose branches differ by
// 1 kb, and a query with its own 300-bp insertion in the same piece (anchors dropped over
// [4400, 7400) of the query). The intersection band is offset by the insertion and excluded the
// true alignment (0.944 aligned vs 0.980 unbanded); the piece must be redone with the hull band.
static void test_band_widen(Rng& rng) {
    std::printf("\n== (e) band widening\n");
    Genome A;
    A.seq = random_seq(rng, 16500);
    for (int i = 0; i < 16500; ++i) A.anc.push_back(i);
    Genome B = mutate(rng, A, 0.01), C = mutate(rng, A, 0.01);
    insert_random(rng, B, 5000, 1000);
    insert_random(rng, C, 5600, 300);
    PoaOpts po;
    if (g_trim >= 0) po.anchor_trim = g_trim;
    double t = 0;
    Graph g;
    g.add_founder(A.seq);
    g.augment(B.seq, g.align(B.seq, anchors_for(g, B.seq, {0}, po.align, t), po));
    std::vector<GAnchor> an;
    for (const GAnchor& x : anchors_for(g, C.seq, {0, 1}, po.align, t))
        if (x.p < 4400 || x.p >= 7400) an.push_back(x);
    const GraphAln banded = g.align(C.seq, an, po);
    PoaOpts pu = po;
    pu.band_threshold = (long long)4e18;
    const GraphAln unbanded = g.align(C.seq, an, pu);
    std::printf("banded: %.3f aligned, %d banded, %d widened, %lld cells; unbanded: %.3f aligned, %lld cells\n",
                banded.aligned_frac, banded.pieces_banded, banded.pieces_widened, banded.dp_cells,
                unbanded.aligned_frac, unbanded.dp_cells);
    CHECK(banded.pieces_banded >= 1 && banded.pieces_widened >= 1, "band widening: %d banded, %d widened",
          banded.pieces_banded, banded.pieces_widened);
    CHECK(banded.aligned_frac >= unbanded.aligned_frac - 0.002, "band widening: %.3f aligned banded vs %.3f unbanded",
          banded.aligned_frac, unbanded.aligned_frac);
}

static void test_bubbles(Rng& rng) {
    const int L = 3000;
    const std::string F = random_seq(rng, L);
    for (int dense = 0; dense < 2; ++dense) {
        const char* how = dense ? "dense anchors" : "no anchors within 100 bp";
        auto drop = [&](int x, int& lo, int& hi) {
            lo = dense ? 0 : x - 100;
            hi = dense ? 0 : x + 100;
        };
        int lo, hi;
        {  // SNP
            const int x = 1500;
            std::string v = F;
            v[x] = v[x] == 'A' ? 'C' : 'A';
            drop(x, lo, hi);
            const BubbleResult r = add_variant(F, v, lo, hi);
            CHECK(r.new_bases == 1 && r.reused == L - 1 && r.path[(size_t)x] == L, "SNP (%s): %d new bases, %d reused", how,
                  r.new_bases, r.reused);
            CHECK(r.new_edges == 2, "SNP (%s): %lld new edges", how, r.new_edges);
            bool ok = true;
            for (int t = 0; t < L; ++t)
                if (t != x && r.path[(size_t)t] != t) ok = false;
            CHECK(ok, "SNP (%s): path leaves the founder elsewhere", how);
            CHECK(r.aln.mismatches == 1 && r.aln.matches == L - 1, "SNP (%s): %lld mismatches", how, r.aln.mismatches);
        }
        {  // insertion of 7 bases
            const int x = 1200, k = 7;
            std::string v = F;
            v.insert((size_t)x, random_seq(rng, k));
            drop(x, lo, hi);
            const BubbleResult r = add_variant(F, v, lo, hi);
            CHECK(r.new_bases == k && r.reused == L && r.new_edges == k + 1, "insertion (%s): %d new bases %d reused %lld edges",
                  how, r.new_bases, r.reused, r.new_edges);
        }
        {  // deletion of 9 bases
            const int x = 1800, k = 9;
            std::string v = F;
            v.erase((size_t)x, (size_t)k);
            drop(x, lo, hi);
            const BubbleResult r = add_variant(F, v, lo, hi);
            CHECK(r.new_bases == 0 && r.reused == L - k && r.new_edges == 1, "deletion (%s): %d new %d reused %lld edges",
                  how, r.new_bases, r.reused, r.new_edges);
            CHECK(r.aln.del == k, "deletion (%s): %lld deleted", how, r.aln.del);
        }
        {  // inversion of 300 bases: a parallel branch (chance alignment cleaned up)
            const int x = 1000, k = 300;
            std::string v = F;
            v.replace((size_t)x, (size_t)k, rc(F.substr((size_t)x, (size_t)k)));
            drop(x + k / 2, lo, hi);
            const BubbleResult r = add_variant(F, v, lo, hi);
            CHECK(r.new_bases >= k - 12 && r.new_bases <= k + 6 && r.reused == L - r.new_bases,
                  "inversion (%s): %d new bases %d reused", how, r.new_bases, r.reused);
            bool ok = true;
            for (int t = 0; t < L; ++t)
                if ((t < x - 6 || t >= x + k + 6) && r.path[(size_t)t] != t) ok = false;
            CHECK(ok, "inversion (%s): path leaves the founder outside the inversion", how);
        }
        {  // tandem duplication of 250 bases: an insertion of one copy
            const int x = 2000, k = 250;
            std::string v = F;
            v.insert((size_t)(x + k), F.substr((size_t)x, (size_t)k));
            drop(x + k, lo, hi);
            const BubbleResult r = add_variant(F, v, lo, hi);
            CHECK(r.new_bases == k && r.reused == L && r.new_edges == k + 1, "duplication (%s): %d new %d reused %lld edges",
                  how, r.new_bases, r.reused, r.new_edges);
        }
    }
    {  // compaction of a SNP bubble: 4 chains (left, two alleles, right), chopped to 32 bp
        Graph g;
        const std::string a = random_seq(rng, 100);
        std::string b = a;
        b[50] = b[50] == 'G' ? 'T' : 'G';
        g.add_founder(a);
        std::vector<GAnchor> an;
        for (int p = 0; p < 100; ++p)
            if (p != 50) an.push_back({p, p});
        g.augment(b, g.align(b, an, PoaOpts()));
        const CompactGraph cg = g.compact(32);
        // left 50 bp -> 32 + 18, alleles 1 + 1, right 49 bp -> 32 + 17
        CHECK(cg.n_nodes() == 6 && cg.total_bp() == 101, "SNP compaction: %d nodes %lld bp", cg.n_nodes(), cg.total_bp());
        CHECK(cg.paths[0].size() == 5 && cg.paths[1].size() == 5, "SNP compaction: path lengths");
        CHECK(cg.node_len(1) == 32 && cg.node_len(2) == 18, "SNP compaction: chop");
        // edges: 1-2, 2-3, 2-4, 3-5, 4-5, 5-6, closing 6-1
        CHECK(cg.edges.size() == 7, "SNP compaction: %zu edges", cg.edges.size());
    }
    std::printf("(d) bubbles: SNP, 7-bp insertion, 9-bp deletion, 300-bp inversion, 250-bp duplication "
                "(dense anchors and none within 100 bp); SNP compaction\n");
}

// =============================================================================================
// speed

static void speed(Rng& rng, int n, int L, double bmin, double bmax, const char* label) {
    Genome anc;
    anc.seq = random_seq(rng, L);
    for (int i = 0; i < L; ++i) anc.anc.push_back(i);
    std::vector<Genome> gs;
    std::vector<double> br;
    for (int i = 0; i < n; ++i) {
        const double b = bmin + (bmax - bmin) * unif(rng);
        Genome g = mutate(rng, anc, b);
        if (i % 10 == 5) insert_random(rng, g, rnd(rng, 100, (int)g.seq.size() - 100), rnd(rng, 300, 1000));
        if (i % 10 == 7) invert(g, rnd(rng, 100, (int)g.seq.size() - 1200), rnd(rng, 200, 1000));
        gs.push_back(g);
        br.push_back(b);
    }
    PoaOpts po;
    if (g_trim >= 0) po.anchor_trim = g_trim;
    RunStats st;
    const Graph g = progressive(gs, br, po, st, false, label);
    const double k = (double)std::max(1, st.n);
    const double tot = (double)(st.reuse_ok + st.reuse_bad);
    std::printf("speed %s: %d genomes of %d bp, branch %.3f-%.3f subst./site (pairwise ~%.0f-%.0f%%): align %.2f ms + "
                "augment %.2f ms per genome (max align %.1f ms); DP cells %.0f per genome (max %lld); pieces %.0f, "
                "banded %d, unaligned %d (%lld bp); anchors (4 align_circular) %.1f ms per genome; graph %d bases "
                "%lld edges; reused with the true homolog %.4f\n",
                label, n, L, bmin, bmax, 200 * bmin, 200 * bmax, st.t_align / k, st.t_augment / k, st.max_align_ms,
                st.cells / k, st.max_cells, st.pieces / k, st.banded, st.unal, st.unal_bp, st.t_anchor / k, g.n_bases(),
                g.n_edges(), st.reuse_ok / std::max(1.0, tot));
}

int main(int argc, char** argv) {
    bool quick = false, full_speed = false, only_speed = false;
    unsigned long long seed = 7;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--quick")) quick = true;
        else if (!std::strcmp(argv[i], "--speed")) full_speed = true;
        else if (!std::strcmp(argv[i], "--only-speed")) full_speed = only_speed = true;
        else if (!std::strcmp(argv[i], "--seed") && i + 1 < argc) seed = std::strtoull(argv[++i], nullptr, 10);
        else if (!std::strcmp(argv[i], "-v")) g_verbose = true;
        else if (!std::strcmp(argv[i], "--trim") && i + 1 < argc) g_trim = std::atoi(argv[++i]);
        else {
            std::fprintf(stderr, "usage: test_graph [--quick] [--speed | --only-speed] [--seed N] [-v]\n");
            return 2;
        }
    }
    Rng rng(seed);
    if (!only_speed) {
        test_bruteforce(rng, quick ? 500 : 3000);
        test_bubbles(rng);
        test_band_widen(rng);
        test_progressive(rng, quick ? 6 : 12, 16500, true);
        test_progressive(rng, quick ? 8 : 16, 16500, false);
    }
    if (full_speed) {
        speed(rng, 100, 16500, 0.005, 0.05, "1-10%");
        speed(rng, 50, 16500, 0.10, 0.15, "20-30%");
    } else if (!quick) {
        speed(rng, 20, 16500, 0.005, 0.05, "1-10%");
        speed(rng, 10, 16500, 0.10, 0.15, "20-30%");
    }
    if (g_fail) {
        std::printf("%d check(s) FAILED\n", g_fail);
        return 1;
    }
    std::printf("all graph tests passed\n");
    return 0;
}
