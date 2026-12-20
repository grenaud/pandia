// Placement, cut, checks and report: port of src/pandia/pipeline.py (Pandia.run) with the vg
// variation graph replaced by the in-house graph of graph.hpp / poa.hpp (see DESIGN_GRAPH.md):
// every genome is aligned to the graph built from the genomes placed before it and added to it
// as a path; the start is projected through the paths of the compacted graph. Function and
// variable names follow the Python code where a function is a port (_order, _cut, _coverage,
// _snap, _core_anchor, _tie_component, _project_members, _check_starts, _flag_inversions,
// _report; graph.project), so the two can be read side by side.
#include "pipeline.hpp"

#include <limits.h>
#include <stdlib.h>
#include <sys/stat.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

#include "graph.hpp"
#include "kmers.hpp"
#include "poa.hpp"
#include "seqio.hpp"
#include "tree.hpp"
#include "util.hpp"
#include "version.hpp"

namespace pandia {

namespace {

const char* const kVersion = PANDIA_VERSION;
const double kNaN = std::numeric_limits<double>::quiet_NaN();

// ------------------------------------------------------------------ small helpers

std::string strf(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
std::string strf(const char* fmt, ...) {
    va_list ap, ap2;
    va_start(ap, fmt);
    va_copy(ap2, ap);
    int n = std::vsnprintf(nullptr, 0, fmt, ap);
    va_end(ap);
    std::string s(n > 0 ? n : 0, '\0');
    if (n > 0) std::vsnprintf(&s[0], n + 1, fmt, ap2);
    va_end(ap2);
    return s;
}

// Python's a % m (result has the sign of m) and a // m (floor division), m > 0.
long long pymod(long long a, long long m) {
    long long r = a % m;
    return r < 0 ? r + m : r;
}
long long pyfloordiv(long long a, long long m) { return (a - pymod(a, m)) / m; }

char mul(char a, char b) { return a == b ? '+' : '-'; }  // pipeline._mul
bool is_nan(double x) { return x != x; }

void add_note(SeqResult& r, const std::string& s) { r.note = r.note.empty() ? s : r.note + "; " + s; }

// Python repr() of a str (as used in error messages): single quotes unless the string contains
// a single quote and no double quote.
std::string py_repr(const std::string& s) {
    char q = (s.find('\'') != std::string::npos && s.find('"') == std::string::npos) ? '"' : '\'';
    std::string out(1, q);
    for (char c : s) {
        if (c == '\\' || c == q) out += '\\';
        if (c == '\n') out += "\\n";
        else if (c == '\t') out += "\\t";
        else if (c == '\r') out += "\\r";
        else out += c;
    }
    return out + q;
}

// pipeline._output_seq: the output starts at input base `cut`, read on `strand`.
std::string output_seq(const std::string& seq, const SeqResult& r) {
    if (r.strand == '+') return rotate(seq, r.cut);
    return rotate(revcomp(seq), (long long)seq.size() - 1 - r.cut);
}

// graph.path_to_input / input_to_path, with the "path" replaced by a frame: frame[p] =
// X[(p + rot) % L], X = the sequence ('+') or its reverse complement ('-').
long long path_to_input(long long pos, char strand, long long rot, long long L) {
    long long i = pymod(pos + rot, L);
    return strand == '+' ? i : L - 1 - i;
}
long long input_to_path(long long i, char strand, long long rot, long long L) {
    long long j = strand == '+' ? i : L - 1 - i;
    return pymod(j - rot, L);
}

// kmers.frame_offset(frame, q, k=15) or frame_offset(frame, q, k=11, min_votes=10)
std::optional<FrameOffset> frame_offset2(const std::string& frame, const std::string& q) {
    auto fo = frame_offset(frame, q, 15);
    if (!fo) fo = frame_offset(frame, q, 11, 64, 10);
    return fo;
}

// pipeline._sides_agree
bool sides_agree(const std::pair<std::optional<long long>, std::optional<long long>>& fl, long long tol = 50) {
    return fl.first && fl.second && std::llabs(*fl.first - *fl.second) <= tol;
}

// JSON helpers (json.dump(indent=1) layout of the Python run.json)
std::string json_str(const std::string& s) {
    std::string o = "\"";
    for (unsigned char c : s) {
        switch (c) {
            case '"': o += "\\\""; break;
            case '\\': o += "\\\\"; break;
            case '\n': o += "\\n"; break;
            case '\t': o += "\\t"; break;
            case '\r': o += "\\r"; break;
            default:
                if (c < 0x20) o += strf("\\u%04x", c);
                else o += (char)c;
        }
    }
    return o + "\"";
}
// Shortest representation that reads back to the same double (Python repr of a float).
std::string json_float(double x) {
    if (is_nan(x)) return "NaN";
    if (std::isinf(x)) return x > 0 ? "Infinity" : "-Infinity";
    char buf[64];
    for (int prec = 1; prec <= 17; ++prec) {
        std::snprintf(buf, sizeof buf, "%.*g", prec, x);
        if (std::strtod(buf, nullptr) == x) break;
    }
    std::string s = buf;
    if (s.find_first_of(".eEn") == std::string::npos) s += ".0";
    return s;
}

// ------------------------------------------------------------------ placement state

// The placement of one sequence: its FRAME (working sequence, oriented and rotated as placed),
// which is the sequence spelled by its path in the graph.
struct Frame {
    bool placed = false;
    int path = -1;           // path id in the graph (Graph::path, CompactGraph::paths)
    int comp = -1;           // graph component of the path (Graph::path_comp)
    char strand = '+';       // frame orientation vs the input ('-': reverse complement)
    long long rot = 0;       // frame[p] = X[(p + rot) % L], X = oriented working sequence
    std::string seq;         // the frame (= the path's sequence)
};

// ------------------------------------------------------------------ graph.py on the compacted graph
//
// Paths of the compacted graph (Graph::compact) visit every node at most once and always on the
// forward strand, so every node of a path is in graph.py's PathIndex.once, relative_strand is
// always '+' with disagree = 0 (every frame of a component is in the orientation of its founder)
// and _longest_minority_run is 0. The functions below are graph.project, Pandia._coverage,
// _snap and _core_anchor with those simplifications; paths are compacted-graph path ids.

struct Proj {
    long long pos;     // coordinate in the target path homologous to the backbone coordinate
    long long extrap;  // bp between the backbone coordinate and the anchor base used
    long long shared;  // bp of nodes shared with the backbone (agree_bp + disagree_bp)
};

// graph.project(B, cB, S): among the backbone steps whose node S also visits, the one containing
// cB, else the nearer of the last one before cB (its last base) and the next one after it (its
// first base), ties backward; the homologous coordinate of S is extrapolated from that base by
// the signed backbone distance to cB. None if S shares no node with B.
std::optional<Proj> project(const CompactGraph& cg, int B, long long cB, int S) {
    const std::vector<int>& bs = cg.paths[(size_t)B];
    const std::vector<long long>& bst = cg.starts[(size_t)B];
    const long long LB = cg.length[(size_t)B];
    std::vector<int> usable, sstep;  // steps of B whose node S visits, and the step of S there
    long long shared = 0;
    for (size_t i = 0; i < bs.size(); ++i) {
        const int j = cg.find_step(S, bs[i]);
        if (j < 0) continue;
        usable.push_back((int)i);
        sstep.push_back(j);
        shared += cg.node_len(bs[i]);
    }
    if (usable.empty() || LB <= 0) return std::nullopt;
    cB = pymod(cB, LB);
    const long long U = (long long)usable.size();
    // k = bisect_right(ustarts, cB) - 1: last usable step starting at or before cB (-1 wraps)
    long long k = (long long)(std::upper_bound(usable.begin(), usable.end(), cB,
                                               [&](long long x, int i) { return x < bst[(size_t)i]; }) -
                              usable.begin()) -
                  1;
    const long long kp = k < 0 ? U - 1 : k, kn = (k + 1) % U;
    const long long s = bst[(size_t)usable[(size_t)kp]], l = cg.node_len(bs[(size_t)usable[(size_t)kp]]);
    long long t, b;
    if (pymod(cB - s, LB) < l) {
        t = kp;
        b = cB;
    } else {
        const long long bwd = pymod(cB - (s + l - 1), LB);
        const long long fwd = pymod(bst[(size_t)usable[(size_t)kn]] - cB, LB);
        if (bwd <= fwd) {
            t = kp;
            b = s + l - 1;
        } else {
            t = kn;
            b = bst[(size_t)usable[(size_t)kn]];
        }
    }
    const long long f = b - bst[(size_t)usable[(size_t)t]];  // offset in the node (both '+')
    const long long sp = cg.starts[(size_t)S][(size_t)sstep[(size_t)t]] + f;
    const long long e = pymod(cB - b + LB / 2, LB) - LB / 2;  // signed backbone distance base -> cB
    return Proj{pymod(sp + e, cg.length[(size_t)S]), std::llabs(e), shared};
}

// Pandia._coverage: for every step of B, the number of paths in `names` that visit its node.
std::vector<int> coverage(const CompactGraph& cg, const std::vector<int>& names, int B) {
    const std::vector<int>& bs = cg.paths[(size_t)B];
    std::vector<int> at((size_t)cg.n_nodes() + 1, -1);
    for (size_t i = 0; i < bs.size(); ++i) at[(size_t)bs[i]] = (int)i;
    std::vector<int> cov(bs.size(), 0);
    for (int S : names)
        for (int id : cg.paths[(size_t)S])
            if (at[(size_t)id] >= 0) ++cov[(size_t)at[(size_t)id]];
    return cov;
}

// Pandia._snap: move cB to the nearest backbone base inside a node shared by the most paths
// (stay if cB is in one; ties: the first such node in backbone order, its first base before its
// last). Returns (new coordinate, distance moved).
std::pair<long long, long long> snap(const CompactGraph& cg, const std::vector<int>& names, int B, long long cB) {
    const std::vector<int> cov = coverage(cg, names, B);
    if (cov.empty()) return {cB, 0};
    const int cmax = *std::max_element(cov.begin(), cov.end());
    const long long LB = cg.length[(size_t)B];
    long long best = -1, bd = 0;
    for (size_t i = 0; i < cov.size(); ++i) {
        if (cov[i] != cmax) continue;
        const long long st = cg.starts[(size_t)B][i], l = cg.node_len(cg.paths[(size_t)B][i]);
        if (pymod(cB - st, LB) < l) return {cB, 0};
        for (long long b : {st, st + l - 1}) {
            const long long d = std::min(pymod(b - cB, LB), pymod(cB - b, LB));
            if (best < 0 || d < bd) {
                best = b;
                bd = d;
            }
        }
    }
    return best < 0 ? std::make_pair(cB, 0LL) : std::make_pair(best, bd);
}

// --start seed only (as in 1.0.0, branch cpp): Python's _snap stays in, or moves to, ANY node
// shared by the most paths, however short. In a divergent region, nodes of 1-3 bp shared by all
// paths are often chance agreements between paths that are locally misaligned (an indel placed
// differently when two clades were joined in the graph), and the start is then projected a few
// to tens of bases off in some genomes (simulated benchmark sets at 0.1-0.4 subst./site: up to
// 39 columns). Here every max-coverage node belongs to a RUN: consecutive backbone nodes of
// maximum coverage that every path visiting them traverses consecutively too (no path leaves or
// joins the backbone inside the run). The target minimizes
//     circular distance from cB + kSnapPenalty * max(0, kSnapRun - run length in bp),
// i.e. a run of >= kSnapRun bases is preferred to a shorter one up to kSnapPenalty bp per missing
// base (at most 60 bp); ties: the nearer, then the first base. Same rule and constants as 1.0.0
// (tests/integration_results.md), with nodes instead of coordinate-map columns.
constexpr int kSnapRun = 4;
constexpr double kSnapPenalty = 20.0;

std::pair<long long, long long> snap_runs(const CompactGraph& cg, const std::vector<int>& names, int B, long long cB) {
    const std::vector<int>& bs = cg.paths[(size_t)B];
    const long long n = (long long)bs.size();
    const std::vector<int> cov = coverage(cg, names, B);
    if (cov.empty()) return {cB, 0};
    const int cmax = *std::max_element(cov.begin(), cov.end());
    const long long LB = cg.length[(size_t)B];
    std::vector<int> at((size_t)cg.n_nodes() + 1, -1);
    for (long long i = 0; i < n; ++i) at[(size_t)bs[(size_t)i]] = (int)i;
    // join[i]: number of paths that go from backbone step i straight to step i + 1 (circular)
    std::vector<int> join((size_t)n, 0);
    for (int S : names) {
        const std::vector<int>& ss = cg.paths[(size_t)S];
        for (size_t j = 0; j < ss.size(); ++j) {
            const int u = at[(size_t)ss[j]], v = at[(size_t)ss[(j + 1) % ss.size()]];
            if (u >= 0 && v == (u + 1) % n) ++join[(size_t)u];
        }
    }
    auto joined = [&](long long i) {
        return cov[(size_t)i] == cmax && cov[(size_t)((i + 1) % n)] == cmax && join[(size_t)i] == cmax;
    };
    // run length (bp) of every max-coverage step, 0 elsewhere
    long long s0 = -1;  // a run start: max coverage, not joined to the previous step
    for (long long i = 0; i < n && s0 < 0; ++i)
        if (cov[(size_t)i] == cmax && !joined((i + n - 1) % n)) s0 = i;
    if (s0 < 0) return {cB, 0};  // the whole circle is one run
    std::vector<long long> run((size_t)n, 0);
    for (long long t = 0; t < n;) {
        const long long i = (s0 + t) % n;
        if (cov[(size_t)i] != cmax) {
            ++t;
            continue;
        }
        long long e = t, bp = cg.node_len(bs[(size_t)i]);
        while (e + 1 < n && joined((s0 + e) % n)) {
            ++e;
            bp += cg.node_len(bs[(size_t)((s0 + e) % n)]);
        }
        for (long long u = t; u <= e; ++u) run[(size_t)((s0 + u) % n)] = bp;
        t = e + 1;
    }
    long long best = -1, bd = 0;
    double bc = 0;
    for (long long i = 0; i < n; ++i) {
        if (!run[(size_t)i]) continue;
        const double pen = kSnapPenalty * (double)std::max<long long>(0, kSnapRun - run[(size_t)i]);
        const long long st = cg.starts[(size_t)B][(size_t)i], l = cg.node_len(bs[(size_t)i]);
        long long cand[2] = {st, st + l - 1};
        int nc = 2;
        if (pymod(cB - st, LB) < l) {
            cand[0] = cB;
            nc = 1;
        }
        for (int k = 0; k < nc; ++k) {
            const long long b = cand[k];
            const long long d = std::min(pymod(b - cB, LB), pymod(cB - b, LB));
            const double x = (double)d + pen;
            if (best < 0 || x < bc || (x == bc && d < bd)) {
                best = b;
                bd = d;
                bc = x;
            }
        }
    }
    return best < 0 ? std::make_pair(cB, 0LL) : std::make_pair(best, bd);
}

// Pandia._core_anchor: backbone coordinate of the longest node shared by the most paths (ties:
// the first in backbone order).
long long core_anchor(const CompactGraph& cg, const std::vector<int>& names, int B) {
    const std::vector<int> cov = coverage(cg, names, B);
    const int cmax = *std::max_element(cov.begin(), cov.end());
    if (cmax < (int)names.size())
        log_warn(strf("no node is shared once by all %zu sequences (best: %d)", names.size(), cmax));
    long long best = -1, best_len = 0;
    for (size_t i = 0; i < cov.size(); ++i) {
        const long long l = cg.node_len(cg.paths[(size_t)B][i]);
        if (cov[i] == cmax && l > best_len) {
            best = (long long)i;
            best_len = l;
        }
    }
    return cg.starts[(size_t)B][(size_t)best];
}

// ------------------------------------------------------------------ the pipeline

class Runner {
  public:
    Runner(const Options& o) : o_(o) {
        popts_.align = o.align;
        popts_.band_threshold = o.align.band_threshold;
        popts_.band_pad = o.align.band_pad;
        popts_.max_dp_cells = o.align.max_dp_cells;
    }
    std::vector<SeqResult> run(const std::string& fasta, const std::string& prefix);

  private:
    const Options& o_;
    PoaOpts popts_;                      // graph alignment (scores and clean-up from o_.align)
    std::vector<Record> recs_;
    std::vector<std::string> work_;      // acgtn of every record
    int n_ = 0;
    std::vector<double> D_;              // row-major n x n
    std::vector<KmerProfile> profiles_;
    int kmer_k_ = 0;
    std::vector<int> order_;
    std::vector<SeqResult> res_;
    std::vector<Frame> F_;
    std::vector<int> placed_list_;       // placed sequences in progressive order
    Graph g_;                            // construction graph (freed after compaction)
    CompactGraph cg_;                    // final graph: GFA nodes, paths as node lists
    std::vector<int> path_owner_;        // path id -> sequence index
    std::vector<int> comp_g0_;           // graph component -> first base of its founder's path
    long long snap_bp_ = 0;
    int n_components_ = 1;
    int n_start_flags_ = 0;
    std::map<std::string, std::string> paths_;
    std::string motif_;                  // working sequence of the --start motif

    double D(int i, int j) const { return D_[(size_t)i * n_ + j]; }
    // `c` sorted by (D[i, j], j), as Python's sorted(..., key=lambda j: (D[i, j], j))
    std::vector<int> by_distance(int i, std::vector<int> c) const {
        std::sort(c.begin(), c.end(), [&](int a, int b) {
            double da = D(i, a), db = D(i, b);
            if (da != db) return da < db;
            return a < b;
        });
        return c;
    }

    void read_input(const std::string& fasta);
    void order_step();
    void progressive();
    void place(int q, int done, int n_total);
    void found_component(int q);
    void add_path(int q, int pid);
    void cut();
    void motif_coord(const std::vector<int>& cands, int& bi, long long& cB, char& frame) const;
    struct Tie {
        int fb;
        long long pos;
        char frame;
        int n_est;
        long long spread;
    };
    std::optional<Tie> tie_component(const std::vector<int>& mem, const std::map<int, std::string>& outs_ref,
                                     int n_rel = 3) const;
    void project_members(int B, long long cB, char frame, const std::vector<int>& mem, int comp_no,
                         const std::string& note);
    void check_starts(int n_rel = 4);
    void flag_inversions(const std::vector<std::string>& outseqs, int n_rel = 4);
    void report(double elapsed) const;
};

// ------------------------------------------------------------------ input

void Runner::read_input(const std::string& fasta) {
    recs_ = read_fasta(fasta);
    if (recs_.empty()) throw std::invalid_argument("no sequences in input");
    std::map<std::string, int> cnt;
    for (const auto& r : recs_) cnt[r.name]++;
    std::vector<std::string> dup;
    for (const auto& kv : cnt)
        if (kv.second > 1) dup.push_back(kv.first);  // std::map: sorted, like Python's sorted(set)
    if (!dup.empty()) {
        std::string s = "[";
        for (size_t i = 0; i < dup.size() && i < 5; ++i) s += (i ? ", " : "") + py_repr(dup[i]);
        throw std::invalid_argument("duplicate sequence names: " + s + "]");
    }
    for (const auto& r : recs_)
        if (r.seq.size() < 100)
            throw std::invalid_argument(strf("%s: sequence too short (%zu bp)", r.name.c_str(), r.seq.size()));
    n_ = (int)recs_.size();
    work_.resize(n_);
    for (int i = 0; i < n_; ++i) work_[i] = acgtn(recs_[i].seq);
    res_.resize(n_);
    for (int i = 0; i < n_; ++i) {
        res_[i].name = recs_[i].name;
        res_[i].index = i;
        res_[i].length = (long long)recs_[i].seq.size();
    }
}

// ------------------------------------------------------------------ 1-3. distances, tree, order

void Runner::order_step() {
    std::vector<size_t> lengths(n_);
    size_t maxlen = 0;
    for (int i = 0; i < n_; ++i) {
        lengths[i] = recs_[i].seq.size();
        maxlen = std::max(maxlen, lengths[i]);
    }
    int k = o_.k > 0 ? o_.k : auto_k(lengths);
    int sketch = o_.sketch;
    if (sketch < 0) sketch = maxlen > 500000 ? 20000 : 0;
    log_info(strf("k-mer profiles: k=%d%s", k, sketch ? strf(", sketch=%d", sketch).c_str() : ""));
    profiles_.resize(n_);
    parallel_for(n_, o_.threads, [&](size_t i) { profiles_[i] = KmerProfile(work_[i], k, sketch); });
    D_ = distance_matrix(profiles_, o_.threads);
    kmer_k_ = k;
    {
        std::ofstream fh(paths_.at("distances"));
        if (!fh) throw std::runtime_error("cannot write " + paths_.at("distances"));
        for (int i = 0; i < n_; ++i) fh << "\t" << recs_[i].name;
        fh << "\n";
        for (int i = 0; i < n_; ++i) {
            fh << recs_[i].name;
            for (int j = 0; j < n_; ++j) fh << strf("\t%.6f", D(i, j));
            fh << "\n";
        }
    }
    if (o_.order == "input" || n_ < 3) {
        order_.resize(n_);
        for (int i = 0; i < n_; ++i) order_[i] = i;
    } else {
        std::vector<std::string> labels(n_), names(n_);
        for (int i = 0; i < n_; ++i) {
            labels[i] = std::to_string(i);
            names[i] = recs_[i].name;
        }
        std::unique_ptr<TreeNode> root;
        order_ = ladder_order(D_, labels, o_.ladder, root);
        std::ofstream fh(paths_.at("tree"));
        if (!fh) throw std::runtime_error("cannot write " + paths_.at("tree"));
        fh << newick_named(*root, labels, names) << "\n";
    }
    std::ofstream fh(paths_.at("order"));
    if (!fh) throw std::runtime_error("cannot write " + paths_.at("order"));
    for (int i : order_) fh << recs_[i].name << "\n";
}

// ------------------------------------------------------------------ 4-6. progressive graph

// Records path `pid` of the graph as the placement of sequence q (whose Frame has its strand,
// rotation and sequence set).
void Runner::add_path(int q, int pid) {
    Frame& Fq = F_[q];
    Fq.placed = true;
    Fq.path = pid;
    Fq.comp = g_.path_comp(pid);
    if ((int)path_owner_.size() <= pid) path_owner_.resize((size_t)pid + 1, -1);
    path_owner_[(size_t)pid] = q;
    if ((int)comp_g0_.size() <= Fq.comp) comp_g0_.resize((size_t)Fq.comp + 1, -1);
    if (comp_g0_[(size_t)Fq.comp] < 0) comp_g0_[(size_t)Fq.comp] = g_.path(pid).front();
    placed_list_.push_back(q);
    res_[q].placed = true;
}

void Runner::progressive() {
    F_.assign(n_, Frame());
    const int seed = order_[0];
    // seed: its working sequence rotated to its most conserved window (Python rotates the
    // seed's graph sequence; the backbone path is this rotated sequence)
    long long org = 0;
    if (o_.conserved_origin && !profiles_.empty() && !profiles_[0].sketch) {
        std::vector<const KmerProfile*> others;
        for (int j = 0; j < n_; ++j)
            if (j != seed) others.push_back(&profiles_[j]);
        org = conserved_origin(work_[seed], others, kmer_k_);
        log_debug(strf("seed linearized at its most conserved window (offset %lld)", org));
    }
    Frame& S = F_[seed];
    S.strand = '+';
    S.rot = pymod(org, (long long)work_[seed].size());
    S.seq = rotate(work_[seed], S.rot);
    add_path(seed, g_.add_founder(S.seq));
    res_[seed].identity = 1.0;
    res_[seed].aligned_frac = 1.0;
    res_[seed].passes = 0;
    log_info(strf("seed: %s (%zu bp)", recs_[seed].name.c_str(), recs_[seed].seq.size()));

    const int n_total = n_ - 1;
    for (int pos = 1; pos < n_; ++pos) place(order_[pos], pos, n_total);
}

// One sequence (DESIGN_GRAPH.md, section 3): circular pairwise alignment to its R nearest placed
// relatives (their frames = path sequences) for the strand, the component and the anchors; the
// query is rotated into the frame of the component's graph, aligned to the GRAPH between the
// anchors (poa.cpp) and added to it as a new path (Graph::augment). Without a usable alignment it
// founds a new component (or stays unplaced with --no-components).
void Runner::place(int q, int done, int n_total) {
    SeqResult& r = res_[q];
    const long long Lq = (long long)work_[q].size();
    const std::vector<int> near = by_distance(q, placed_list_);
    const size_t R = (size_t)std::max(1, o_.relatives);
    std::vector<int> rels;          // relatives aligned to, closest first
    std::vector<PairAln> alns;
    auto align_to = [&](size_t from, size_t to) {
        to = std::min(to, near.size());
        if (from >= to) return;
        std::vector<PairAln> got(to - from);
        parallel_for(to - from, o_.threads,
                     [&](size_t t) { got[t] = align_circular(F_[near[from + t]].seq, work_[q], o_.align); });
        for (size_t t = 0; t < got.size(); ++t) {
            rels.push_back(near[from + t]);
            alns.push_back(std::move(got[t]));
        }
    };
    auto usable = [&](const PairAln& a) {
        return a.ok && a.identity >= o_.min_identity && a.aligned_frac >= o_.min_aligned;
    };
    auto any_usable = [&]() { return std::any_of(alns.begin(), alns.end(), usable); };
    align_to(0, R);
    if (!any_usable()) align_to(R, 2 * R);   // retry once with the next R nearest
    r.passes = (int)alns.size();

    // no usable alignment (or a graph alignment covering too little): new component or unplaced
    auto not_placed = [&](const std::string& why) {
        r.identity = kNaN;
        r.aligned_frac = kNaN;
        if (o_.components) {
            r.note = "founded a new component (no usable alignment: " + why + ")";
            log_warn(strf("%s has no usable alignment to the graph (%s); it founds a new component",
                          recs_[q].name.c_str(), why.c_str()));
            found_component(q);
        } else {
            r.note = "unplaced: no usable alignment (" + why + ")";
            log_warn(strf("%s has no usable alignment to the graph (%s); left unplaced", recs_[q].name.c_str(),
                          why.c_str()));
        }
    };

    if (!any_usable()) {
        // the best attempt, for the message (pipeline._better: identity >= min_identity first,
        // then mapped, then more aligned bases; ties: the closer relative)
        int b = -1;
        auto key = [&](const PairAln& a) {
            return std::make_tuple(a.ok && a.identity >= o_.min_identity, a.ok, a.ok ? a.aligned : -1LL);
        };
        for (size_t t = 0; t < alns.size(); ++t)
            if (b < 0 || key(alns[t]) > key(alns[b])) b = (int)t;
        std::string why = (b >= 0 && alns[b].ok)
                              ? strf("identity %.3f, %.1f%% aligned", alns[b].identity, 100 * alns[b].aligned_frac)
                              : "no alignment";
        int kmin = 0;
        for (const auto& a : alns)
            if (a.ok && a.k_used > 0 && (kmin == 0 || a.k_used < kmin)) kmin = a.k_used;
        if (kmin == 0 && !o_.align.ks.empty()) kmin = *std::min_element(o_.align.ks.begin(), o_.align.ks.end());
        r.min_k = kmin;
        not_placed(why);
    } else {
        // component with the most aligned bases among the usable alignments (ties: the
        // component of the closest usable relative); strand of its closest usable relative
        std::map<int, long long> bp;
        for (size_t t = 0; t < alns.size(); ++t)
            if (usable(alns[t])) bp[F_[rels[t]].comp] += alns[t].aligned;
        int comp = -1;
        char strand = '+';
        for (size_t t = 0; t < alns.size(); ++t)
            if (usable(alns[t]) && (comp < 0 || bp[F_[rels[t]].comp] > bp[comp])) comp = F_[rels[t]].comp;
        std::vector<size_t> sel;  // alignments used, closest relative first
        for (size_t t = 0; t < alns.size(); ++t) {
            if (!usable(alns[t]) || F_[rels[t]].comp != comp) continue;
            if (sel.empty()) strand = alns[t].strand;
            if (alns[t].strand == strand) sel.push_back(t);
        }
        const std::string oq = strand == '+' ? work_[q] : revcomp(work_[q]);
        // Anchors (section 3.2): runs of >= anchor_min identical bases in each pairwise
        // alignment, mapped to the relative's path; closer relatives first (Graph::align keeps
        // the first anchor of a query position or a base). Rotation (3.3): with G0 the first base
        // of the component founder's path and d the distance from G0 to an anchor's base along
        // the relative's path, the query frame starts at q0 = p - min(d, gap) from the anchor
        // with the smallest d (gap: see below), using the closest relative with anchors whose
        // path visits G0 (else the closest relative with anchors, d counted from its path
        // position 0). DESIGN_GRAPH.md, section 9.
        const int G0 = comp_g0_[(size_t)comp];
        std::vector<std::vector<GAnchor>> rel_anchors(sel.size());  // per relative, closest first
        std::vector<long long> g0pos(sel.size(), -1);               // G0's position on its path
        for (size_t u = 0; u < sel.size(); ++u) {
            const std::vector<int>& steps = g_.path(F_[rels[sel[u]]].path);
            const auto it = std::find(steps.begin(), steps.end(), G0);
            if (it != steps.end()) g0pos[u] = (long long)(it - steps.begin());
            pair_anchors(steps, alns[sel[u]], o_.anchor_min, rel_anchors[u]);
        }
        size_t ur = sel.size();
        for (size_t u = 0; u < sel.size() && ur == sel.size(); ++u)
            if (!rel_anchors[u].empty() && g0pos[u] >= 0) ur = u;
        for (size_t u = 0; u < sel.size() && ur == sel.size(); ++u)
            if (!rel_anchors[u].empty()) ur = u;
        long long q0 = -1;
        if (ur < sel.size()) {
            const PairAln& a = alns[sel[ur]];
            const std::vector<GAnchor>& an = rel_anchors[ur];
            const long long Lr = (long long)g_.path(F_[rels[sel[ur]]].path).size();
            const long long gp = std::max(0LL, g0pos[ur]);
            long long bestd = -1, pbest = 0;
            for (const GAnchor& x : an) {
                const long long d = pymod(a.qmap[(size_t)x.p] - gp, Lr);
                if (bestd < 0 || d < bestd) {
                    bestd = d;
                    pbest = x.p;
                }
            }
            // Do not extrapolate past the previous anchored query base (circularly): a query
            // lacking the sequence just after G0 (a fragment, a partial genome, a deletion)
            // would otherwise be cut bestd bases inside its own homologous sequence, and those
            // bases would sit at the head of the frame, out of collinear order.
            long long gap = Lq;
            for (const GAnchor& x : an) {
                const long long back = pymod(pbest - x.p, Lq);
                if (back > 0) gap = std::min(gap, back - 1);
            }
            q0 = pymod(pbest - std::min(bestd, gap), Lq);
            log_debug(strf("%s: rotation from %s%s: first anchor after G0 at query %lld, %lld bp after G0, %lld "
                           "unanchored query bases before it; q0 = %lld",
                           recs_[q].name.c_str(), recs_[rels[sel[ur]]].name.c_str(),
                           g0pos[ur] < 0 ? " (does not visit G0)" : "", pbest, bestd, gap, q0));
        }
        if (q0 < 0) q0 = 0;
        std::vector<GAnchor> anchors;
        for (auto& an : rel_anchors)
            for (GAnchor& x : an) {
                x.p = (int)pymod(x.p - q0, Lq);
                anchors.push_back(x);
            }
        std::string frame = rotate(oq, q0);
        GraphAln ga = g_.align(frame, anchors, popts_);
        // Fallback (not in 0.1.0; see DESIGN_GRAPH.md, section 9): with several relatives, the
        // anchors of a query position come from the closest relative that has one there, so a
        // query can get anchors on two branches of a bubble that no path joins (e.g. a relative
        // whose copy of a region was added as new bases next to another relative's copy). The
        // chain then keeps one branch and the other stretch is left to the clean-up as chance,
        // although the query is homologous to it. When >= kLostAnchors anchored query positions
        // end up outside homologous match/mismatch columns, the query is also aligned with the
        // anchors of each relative alone, and the alignment with the most homologous matches is
        // kept (ties: the first, i.e. all anchors, then the closest relative).
        constexpr long long kLostAnchors = 100;
        if (sel.size() > 1) {
            std::vector<char> hom((size_t)Lq, 0);
            for (size_t i = 0; i < ga.cols.size(); ++i)
                if (ga.lab[i] && ga.cols[i].b >= 0 && ga.cols[i].q >= 0) hom[(size_t)ga.cols[i].q] = 1;
            std::vector<char> anc((size_t)Lq, 0);
            for (const GAnchor& x : anchors) anc[(size_t)x.p] = 1;
            long long lost = 0;
            for (long long p = 0; p < Lq; ++p) lost += anc[(size_t)p] && !hom[(size_t)p];
            if (lost >= kLostAnchors) {
                std::vector<GraphAln> alt(sel.size());
                parallel_for(sel.size(), o_.threads,
                             [&](size_t u) { alt[u] = g_.align(frame, rel_anchors[u], popts_); });
                size_t best = sel.size();
                long long bm = ga.matches;
                for (size_t u = 0; u < alt.size(); ++u)
                    if (alt[u].matches > bm) {
                        best = u;
                        bm = alt[u].matches;
                    }
                log_debug(strf("%s: %lld anchored bases not aligned with all anchors (%lld matches); best with the "
                               "anchors of one relative: %s (%lld matches)",
                               recs_[q].name.c_str(), lost, ga.matches,
                               best < sel.size() ? recs_[rels[sel[best]]].name.c_str() : "none", bm));
                if (best < sel.size()) ga = std::move(alt[best]);
            }
        }
        log_debug(strf("%s: graph alignment: %d anchors, %d of %d runs chained, %d pieces (%d banded, %d "
                       "unaligned, %lld bp, %d widened), %lld DP cells",
                       recs_[q].name.c_str(), ga.anchors_in, ga.runs_chained, ga.runs, ga.pieces, ga.pieces_banded,
                       ga.pieces_unaligned, ga.unaligned_bp, ga.pieces_widened, ga.dp_cells));
        r.min_k = alns[sel[0]].k_used;
        const double frac = ga.aligned_frac;
        if (frac < o_.min_aligned) {
            // the pairwise alignments were usable but the graph alignment is not (rare: anchors
            // that do not chain); treat like no usable alignment, as Python's decision rule
            not_placed(strf("graph alignment: identity %.3f, %.1f%% aligned", ga.identity, 100 * frac));
        } else {
            r.identity = ga.identity;
            r.aligned_frac = frac;
            if (frac < 0.9) {
                r.note = strf("partial alignment (%.1f%% aligned)", 100 * frac);
                log_warn(strf("%s: only %.1f%% of the sequence aligned to the graph", recs_[q].name.c_str(),
                              100 * frac));
            }
            Frame& Fq = F_[q];
            Fq.strand = strand;
            Fq.rot = q0;
            Fq.seq = std::move(frame);
            add_path(q, g_.augment(Fq.seq, ga));
        }
    }
    log_info(strf("[%d/%d] %s: identity %.3f, aligned %.1f%%, passes %d", done, n_total, recs_[q].name.c_str(),
                  is_nan(r.identity) ? 0.0 : r.identity, 100 * (is_nan(r.aligned_frac) ? 0.0 : r.aligned_frac),
                  r.passes));
}

// Pandia._found_component with Pandia._kmer_frame: q is oriented and rotated by k-mer voting
// against its nearest placed frame and becomes a new, disconnected component of the graph.
void Runner::found_component(int q) {
    const int nb = by_distance(q, placed_list_)[0];
    auto fo = frame_offset2(F_[nb].seq, work_[q]);
    Frame& Fq = F_[q];
    Fq.strand = fo ? fo->strand : '+';
    Fq.rot = fo ? fo->q0 : 0;
    Fq.seq = rotate(Fq.strand == '+' ? work_[q] : revcomp(work_[q]), Fq.rot);
    add_path(q, g_.add_founder(Fq.seq));
}

// ------------------------------------------------------------------ 7. cut

// Pandia._motif_coord: the motif aligned to the path sequence of every candidate backbone (one
// per component); the best score wins (ties: the first component). Returns (backbone, path
// coordinate of the motif's first base, strand of the motif).
// Python requires vg giraffe to map the motif and raises "motif does not align to the graph"
// otherwise. align_motif alone accepts any positive score, and a semi-global alignment of an
// UNRELATED motif of up to ~100 bp to both strands of a 16 kb circle nearly always scores a few
// points (random motifs of 15-80 bp: median 3-8, at most 14 in 40 trials on a mammal
// mitogenome), so a wrong motif would silently rotate every genome to an arbitrary place. The
// best hit must therefore also be significant:
//     score >= max(chance + kMotifMargin, kMotifMinFrac * match * non-N motif bases),
// where chance = the best score of kMotifShuffles shuffled copies of the motif (same base
// composition, fixed seed, so the result is reproducible) against the same backbone. The
// floor keeps long motifs (whose chance scores are <= 0) from being accepted on a short partial
// match. Calibration on a primate mitogenome (random motifs of 15-80 bp vs homologs of another
// primate mutated at 0.1-0.3 subst./site): with a margin of 4, 4 of 1,080 random motifs were
// accepted; with 6 (kept), 0 of the 480 random 25-40-mers that were scored, while 23 of 40
// homologous 30-mers at 0.2 subst./site and 33 of 40 40-mers are still accepted. A 60-bp homolog
// at 20-30% divergence typically scores 26-34, a random 60-mer at most ~11.
constexpr int kMotifShuffles = 20;
constexpr long long kMotifMargin = 6;
constexpr double kMotifMinFrac = 0.2;

void Runner::motif_coord(const std::vector<int>& cands, int& bi, long long& cB, char& frame) const {
    long long best = 0;
    bool any = false;
    for (int j : cands) {
        long long pos = 0, score = 0;
        char st = '+';
        if (!align_motif(F_[j].seq, motif_, pos, st, score, o_.align)) continue;
        if (!any || score > best) {
            any = true;
            best = score;
            bi = j;
            cB = pos;
            frame = st;
        }
    }
    if (!any) throw std::invalid_argument("motif does not align to any component founder");
    // chance level: shuffled copies of the motif against the winning backbone
    std::vector<std::string> shuf(kMotifShuffles, motif_);
    std::mt19937 g(20240611u);  // mt19937's output is standardized; the Fisher-Yates below is ours
    for (auto& m : shuf)
        for (size_t i = m.size(); i > 1; --i) std::swap(m[i - 1], m[g() % i]);
    std::vector<long long> sc(shuf.size(), 0);
    parallel_for(shuf.size(), o_.threads, [&](size_t t) {
        long long pos = 0, score = 0;
        char st = '+';
        sc[t] = align_motif(F_[bi].seq, shuf[t], pos, st, score, o_.align) ? score : 0;
    });
    const long long chance = *std::max_element(sc.begin(), sc.end());
    const long long nb = (long long)std::count_if(motif_.begin(), motif_.end(), [](char c) { return c != 'N'; });
    const long long need =
        std::max(chance + kMotifMargin, (long long)std::ceil(kMotifMinFrac * o_.align.match * (double)nb));
    if (best < need) {
        log_warn(strf("best motif alignment (score %lld, %s strand of %s) is not above chance: shuffled copies of "
                      "the motif score up to %lld, at least %lld is required",
                      best, frame == '+' ? "forward" : "reverse", recs_[bi].name.c_str(), chance, need));
        throw std::invalid_argument("motif does not align to any component founder");
    }
    log_info(strf("motif aligned to %s (%s strand, score %lld of %lld; shuffled motifs score up to %lld)",
                  recs_[bi].name.c_str(), frame == '+' ? "forward" : "reverse", best, nb * o_.align.match, chance));
}

// Pandia._tie_component: start of a component that is not connected to the reference one.
// Every member is k-mer voted against its closest reference outputs; each estimate is carried
// into the founder's path coordinates through the component's own graph (graph.project), and
// the consensus is the majority strand and the circular median position.
std::optional<Runner::Tie> Runner::tie_component(const std::vector<int>& mem,
                                                 const std::map<int, std::string>& outs_ref, int n_rel) const {
    const int fb = mem[0];
    const int Fp = F_[fb].path;
    const long long LF = cg_.length[(size_t)Fp];
    std::vector<int> refs;
    for (const auto& kv : outs_ref) refs.push_back(kv.first);
    std::vector<std::pair<char, long long>> est;  // (frame of the founder path, position on it)
    for (int m : mem) {
        const long long Lm = (long long)work_[m].size();
        const Frame& Fm = F_[m];
        std::vector<int> cand = by_distance(m, refs);
        for (size_t t = 0; t < cand.size() && (int)t < n_rel; ++t) {
            auto fo = frame_offset2(outs_ref.at(cand[t]), work_[m]);
            if (!fo) continue;
            const char s_m = fo->strand;
            const long long cut_m = s_m == '+' ? fo->q0 : Lm - 1 - fo->q0;
            const long long cm = input_to_path(cut_m, Fm.strand, Fm.rot, Lm);
            const char frame_m = mul(s_m, Fm.strand);  // output orientation vs m's path
            if (m == fb) {
                est.emplace_back(frame_m, cm);
                continue;
            }
            auto pr = project(cg_, Fm.path, cm, Fp);
            if (!pr) continue;
            est.emplace_back(frame_m, pr->pos);  // relative strand of two paths: always '+'
        }
    }
    if (est.empty()) return std::nullopt;
    long long n_plus = 0;
    for (const auto& e : est) n_plus += e.first == '+';
    const char fr = n_plus * 2 >= (long long)est.size() ? '+' : '-';
    std::vector<long long> pos;
    for (const auto& e : est)
        if (e.first == fr) pos.push_back(e.second);
    const long long ref0 = pos[0];
    std::vector<long long> offs;
    for (long long p : pos) offs.push_back(pymod(p - ref0 + LF / 2, LF) - LF / 2);
    std::sort(offs.begin(), offs.end());
    const size_t h = offs.size() / 2;
    const long long med = offs.size() % 2 ? offs[h] : pyfloordiv(offs[h - 1] + offs[h], 2);
    return Tie{fb, pymod(ref0 + med, LF), fr, (int)est.size(), offs.back() - offs.front()};
}

// Pandia._project_members: start and strand of every member from backbone path B, coordinate
// cB; `frame` = output orientation vs the backbone path.
void Runner::project_members(int B, long long cB, char frame, const std::vector<int>& mem, int comp_no,
                             const std::string& note) {
    for (int i : mem) {
        SeqResult& r = res_[i];
        const Frame& Fi = F_[i];
        r.component = comp_no;
        auto pr = project(cg_, B, cB, Fi.path);
        if (!pr) {
            r.placed = false;
            r.component = -1;
            add_note(r, "no node shared with the backbone");
            continue;
        }
        const long long L = (long long)work_[i].size();
        r.strand = mul(frame, Fi.strand);
        r.cut = path_to_input(pr->pos, Fi.strand, Fi.rot, L);
        r.extrapolated_bp = pr->extrap;
        r.shared_bp = pr->shared;
        if (!note.empty()) add_note(r, note);
        if (pr->extrap > 200) add_note(r, strf("start extrapolated over %lld bp (start region not shared)", pr->extrap));
    }
}

void Runner::cut() {
    std::vector<int> placed;
    for (int i : order_)
        if (res_[i].placed) placed.push_back(i);
    if (placed.empty()) throw std::runtime_error("no sequence could be placed");

    // _path_components: graph components (paths sharing nodes), labeled in the order of their
    // first member in progressive order; members in progressive order
    std::vector<int> lab(n_, -1);
    std::map<int, int> label_of;  // graph component -> label
    std::vector<std::vector<int>> members;
    for (int i : placed) {
        auto it = label_of.find(F_[i].comp);
        if (it == label_of.end()) {
            it = label_of.emplace(F_[i].comp, (int)members.size()).first;
            members.emplace_back();
        }
        lab[i] = it->second;
        members[(size_t)it->second].push_back(i);
    }
    auto paths_of = [&](const std::vector<int>& v) {
        std::vector<int> p;
        for (int i : v) p.push_back(F_[i].path);
        return p;
    };

    const std::string& mode = o_.start;
    const int seed = order_[0];
    char frame = '+';
    const int sl = lab[seed];
    auto largest = [&]() {
        int best = -1;
        std::tuple<size_t, bool, int> bk{};
        for (int c = 0; c < (int)members.size(); ++c) {
            const auto& m = members[(size_t)c];
            std::tuple<size_t, bool, int> k(m.size(), c == sl, -*std::min_element(m.begin(), m.end()));
            if (best < 0 || k > bk) {
                best = c;
                bk = k;
            }
        }
        return best;
    };

    // Members whose path shares at least half of the backbone's length with it (all members if
    // none does). Not in 0.1.0 / 1.0.0 (DESIGN_GRAPH.md, section 9): the snap and the core anchor
    // look for nodes shared by the most paths, so a single short fragment (e.g. 150 bp, fully
    // aligned) would restrict them to its own stretch and move the start of every genome there.
    auto not_fragments = [&](const std::vector<int>& mem, int B) {
        std::vector<char> on((size_t)cg_.n_nodes() + 1, 0);
        for (int id : cg_.paths[(size_t)B]) on[(size_t)id] = 1;
        const long long LB = cg_.length[(size_t)B];
        std::vector<int> keep;
        for (int i : mem) {
            long long sh = 0;
            for (int id : cg_.paths[(size_t)F_[i].path])
                if (on[(size_t)id]) sh += cg_.node_len(id);
            if (2 * sh >= LB) keep.push_back(i);
        }
        return keep.empty() ? mem : keep;
    };

    int ref = -1, bi = -1;
    long long cB = 0;
    if (mode == "seed" || mode.rfind("ref:", 0) == 0) {
        if (mode.rfind("ref:", 0) == 0) {
            const std::string want = mode.substr(4);
            int hit = -1;
            for (int i = 0; i < n_; ++i)
                if (recs_[i].name == want) { hit = i; break; }
            if (hit < 0) throw std::invalid_argument("--start ref: sequence '" + want + "' not found");
            bi = hit;
            if (!res_[bi].placed)
                throw std::invalid_argument("--start ref: sequence '" + want + "' was not placed in the graph");
            ref = lab[bi];
        } else {
            ref = largest();
            bi = sl == ref ? seed : members[(size_t)ref][0];
            if (bi != seed)
                log_warn(strf("the seed %s is in a graph component of %zu sequence(s); the start is taken from %s, "
                              "which founded the largest component (%zu sequences)",
                              recs_[seed].name.c_str(), sl >= 0 ? members[(size_t)sl].size() : (size_t)0,
                              recs_[bi].name.c_str(), members[(size_t)ref].size()));
        }
        const Frame& Fb = F_[bi];
        cB = input_to_path(0, Fb.strand, Fb.rot, (long long)work_[bi].size());
        frame = Fb.strand;  // output frame = backbone input orientation
    } else if (mode == "anchor") {
        ref = largest();
        bi = sl == ref ? seed : members[(size_t)ref][0];
        cB = core_anchor(cg_, paths_of(not_fragments(members[(size_t)ref], F_[bi].path)), F_[bi].path);
        frame = '+';
    } else if (mode.rfind("motif:", 0) == 0) {
        std::vector<int> cands;
        for (int c = 0; c < (int)members.size(); ++c) cands.push_back(sl == c ? seed : members[(size_t)c][0]);
        motif_coord(cands, bi, cB, frame);
        ref = lab[bi];
    } else {
        throw std::invalid_argument("unknown --start mode " + mode);
    }
    const int B = F_[bi].path;

    snap_bp_ = 0;
    const std::vector<int>& refm = members[(size_t)ref];
    const std::vector<int> core = not_fragments(refm, B);
    std::vector<int> good;
    for (int i : core)
        if (!(!is_nan(res_[i].aligned_frac) && res_[i].aligned_frac < 0.9)) good.push_back(i);
    if (good.empty()) good = core;
    if (o_.snap && mode != "anchor") {
        const bool limited = mode != "seed";
        auto [ncB, moved] = limited ? snap(cg_, paths_of(good), B, cB) : snap_runs(cg_, paths_of(good), B, cB);
        if (limited && moved > o_.snap_max) {
            log_warn(strf("start not moved: the nearest node shared by the most sequences is %lld bp away "
                          "(> %d); some sequences may lack the start region",
                          moved, o_.snap_max));
        } else {
            cB = ncB;
            snap_bp_ = moved;
            if (moved > 500)
                log_warn(strf("start moved %lld bp to the nearest node shared by the most sequences", moved));
            else if (moved)
                log_info(strf("start moved %lld bp to the nearest node shared by the most sequences", moved));
        }
    }
    // orientation of the backbone's output relative to the backbone's input
    const char bframe = mul(frame, F_[bi].strand);
    const KmerProfile& Bp = profiles_[bi];
    project_members(B, cB, frame, refm, 0, "");

    // other components: start placed by k-mer voting against the reference outputs, then
    // projected inside the component through the graph
    std::map<int, std::string> outs_ref;
    for (int i : refm)
        if (res_[i].placed) outs_ref[i] = output_seq(work_[i], res_[i]);
    int cno = 0, n_comp_ok = 1;
    std::vector<char> own_frame((size_t)n_, 0);  // rotated within an unrelated component
    for (int c = 0; c < (int)members.size(); ++c) {  // labels follow the order of the first member
        if (c == ref) continue;
        ++cno;
        const std::vector<int>& mem = members[(size_t)c];
        auto tie = tie_component(mem, outs_ref);
        if (!tie && mem.size() >= 2) {
            // Not in 0.1.0 / 1.0.0 (DESIGN_GRAPH.md, section 9): a component of several sequences
            // that cannot be related to the reference is still rotated consistently WITHIN
            // itself, projected through its graph from its founder's input start (as --start
            // seed for the reference component, without snap). Its members stay placed=False
            // (their start is unrelated to the reference) but keep their component number.
            const int fb = mem[0];
            const Frame& Ff = F_[fb];
            const long long cF = input_to_path(0, Ff.strand, Ff.rot, (long long)work_[fb].size());
            log_warn(strf("graph component %d (%zu sequences, founded by %s) could not be related to the reference "
                          "component; its sequences are rotated to the start of %s (consistent within the "
                          "component only)",
                          cno, mem.size(), recs_[fb].name.c_str(), recs_[fb].name.c_str()));
            project_members(Ff.path, cF, Ff.strand, mem, cno,
                            strf("graph component %d could not be related to the reference component; rotated "
                                 "to the start of its founder %s (consistent within the component only)",
                                 cno, recs_[fb].name.c_str()));
            for (int i : mem)
                if (res_[i].placed) {  // project_members unplaces a member that shares no node
                    res_[i].placed = false;
                    own_frame[(size_t)i] = 1;
                }
            continue;
        }
        if (!tie) {
            for (int i : mem) {
                res_[i].placed = false;
                res_[i].component = -1;
                add_note(res_[i], "its graph component could not be related to the reference component");
            }
            continue;
        }
        ++n_comp_ok;
        log_warn(strf("graph component %d (%zu sequence(s), founded by %s) is not connected to the reference "
                      "component; its start was placed by k-mer voting (%d estimates, spread %lld bp)",
                      cno, mem.size(), recs_[mem[0]].name.c_str(), tie->n_est, tie->spread));
        project_members(F_[tie->fb].path, tie->pos, tie->frame, mem, cno,
                        strf("graph component %d: start tied to the reference component by k-mer voting "
                             "(lower confidence)",
                             cno));
    }
    n_components_ = n_comp_ok;

    for (int i = 0; i < n_; ++i) {
        SeqResult& r = res_[i];
        auto [st, cis, trans] = relative_strand(Bp, profiles_[i]);
        r.kmer_cis = cis;
        r.kmer_trans = trans;
        if (r.placed) {
            // k-mer strand compares input orientations; the backbone's output is bframe vs its input
            if (std::max(cis, trans) >= 20 && std::max(cis, trans) >= 2 * std::max(std::min(cis, trans), 1))
                r.kmer_agrees = st == mul(r.strand, bframe) ? "yes" : "NO";
        }
    }
    // unplaced sequences: orient and rotate by k-mer voting against the closest placed outputs
    std::map<int, std::string> outs;
    std::vector<int> outs_idx;
    for (int i = 0; i < n_; ++i)
        if (res_[i].placed) {
            outs[i] = output_seq(work_[i], res_[i]);
            outs_idx.push_back(i);
        }
    for (int i = 0; i < n_; ++i) {
        SeqResult& r = res_[i];
        if (r.placed || own_frame[(size_t)i]) continue;
        std::vector<int> cands = by_distance(i, outs_idx);
        std::optional<FrameOffset> fo;
        for (size_t t = 0; t < cands.size() && t < 3; ++t) {
            fo = frame_offset2(outs[cands[t]], work_[i]);
            if (fo) break;
        }
        const long long L = (long long)work_[i].size();
        if (fo) {
            r.strand = fo->strand;
            r.cut = fo->strand == '+' ? fo->q0 : L - 1 - fo->q0;
            add_note(r, "rotated by k-mer voting only (low confidence)");
        } else {
            auto [st, cis, trans] = relative_strand(Bp, profiles_[i]);
            const bool strong =
                std::max(cis, trans) >= 20 && std::max(cis, trans) >= 2 * std::max(std::min(cis, trans), 1);
            r.strand = strong ? mul(st, bframe) : '+';
            r.cut = r.strand == '+' ? 0 : L - 1;
            add_note(r, "not rotated (no k-mer evidence)");
        }
    }
    check_starts();
}

// ------------------------------------------------------------------ 8. checks

// Pandia._check_starts (see its docstring); per-sequence work in parallel, notes and log
// messages applied afterwards in input order.
void Runner::check_starts(int n_rel) {
    std::vector<int> idx;
    std::vector<std::string> outs(n_);
    for (int i = 0; i < n_; ++i)
        if (res_[i].note.find("not rotated") == std::string::npos) {
            idx.push_back(i);
            outs[i] = output_seq(work_[i], res_[i]);
        }
    struct Chk {
        int opp = 0, same = 0;
        std::vector<long long> offs;
    };
    std::vector<Chk> chk(idx.size());
    parallel_for(idx.size(), o_.threads, [&](size_t t) {
        const int i = idx[t];
        const long long L = (long long)outs[i].size();
        Chk& c = chk[t];
        std::vector<int> others;
        for (int j : idx)
            if (j != i) others.push_back(j);
        std::vector<int> rel = by_distance(i, others);
        for (size_t u = 0; u < rel.size() && (int)u < n_rel; ++u) {
            const std::string& oj = outs[rel[u]];
            auto fo = frame_offset2(oj, outs[i]);
            if (!fo) continue;
            if (fo->strand != '+') {
                ++c.opp;
                continue;
            }
            ++c.same;
            auto fl = flank_start_offsets(oj, outs[i], 15);
            if (!sides_agree(fl)) {
                auto f11 = flank_start_offsets(oj, outs[i], 11);
                if (sides_agree(f11) || !fl.first || !fl.second) fl = f11;
            }
            if (sides_agree(fl)) {
                // int(round((a + b) / 2)): Python rounds halves to even, as nearbyint does
                c.offs.push_back((long long)std::nearbyint((double)(*fl.first + *fl.second) / 2.0));
                continue;
            }
            auto lo = local_start_offset(oj, outs[i], 15);
            if (!lo) lo = local_start_offset(oj, outs[i], 11);
            std::vector<long long> local;
            if (fl.first) local.push_back(*fl.first);
            if (fl.second) local.push_back(*fl.second);
            if (lo) local.push_back(lo->first);
            if (!local.empty()) {  // without local evidence the relative does not contribute
                const long long g = fo->q0 <= L / 2 ? fo->q0 : fo->q0 - L;
                local.push_back(g);
                long long best = local[0];
                for (long long x : local)
                    if (std::llabs(x) < std::llabs(best)) best = x;  // first minimum, as min(key=abs)
                c.offs.push_back(best);
            }
        }
    });
    n_start_flags_ = 0;
    for (size_t t = 0; t < idx.size(); ++t) {
        const int i = idx[t];
        Chk& c = chk[t];
        SeqResult& r = res_[i];
        if (c.opp > c.same) {
            ++n_start_flags_;
            add_note(r, "orientation disagrees with k-mer evidence from its closest relatives");
            log_warn(strf("%s: orientation disagrees with k-mer evidence from its closest relatives",
                          recs_[i].name.c_str()));
            continue;
        }
        if (c.offs.empty()) {
            if (c.same) {  // kmer_start_diff stays NA; not a flag
                add_note(r, "start not checked (no local k-mer evidence near the start)");
                log_info(strf("%s: start not checked (no local k-mer evidence near the start)",
                              recs_[i].name.c_str()));
            }
            continue;
        }
        // int(np.median(offs)): mean of the two middle values for an even count, truncated
        std::sort(c.offs.begin(), c.offs.end());
        const size_t h = c.offs.size() / 2;
        const long long d = c.offs.size() % 2 ? c.offs[h] : (long long)((double)(c.offs[h - 1] + c.offs[h]) / 2.0);
        r.kmer_start_diff = std::to_string(d);
        if (std::llabs(d) > o_.start_check_bp) {
            ++n_start_flags_;
            add_note(r, strf("start disagrees with k-mer evidence from its closest relatives (~%+lld bp)", d));
            log_warn(strf("%s: start disagrees with k-mer evidence from its closest relatives by ~%lld bp",
                          recs_[i].name.c_str(), d));
        }
    }
}

// Pandia._flag_inversions: windows that match a majority of the closest relatives (with
// evidence there) on the opposite strand; longest circular run of such windows.
void Runner::flag_inversions(const std::vector<std::string>& outseqs, int n_rel) {
    const int n = (int)outseqs.size();
    if (n < 2) return;
    std::vector<long long> best(n, -1);  // -1: no relative with evidence (left unchanged)
    parallel_for(n, o_.threads, [&](size_t ii) {
        const int i = (int)ii;
        std::vector<int> all;
        for (int j = 0; j < n; ++j)
            if (j != i) all.push_back(j);
        std::vector<int> nbs = by_distance(i, all);
        if ((int)nbs.size() > n_rel) nbs.resize(n_rel);
        std::vector<std::vector<int8_t>> fl;
        for (int j : nbs) {
            auto f = strand_window_flags(outseqs[i], outseqs[j]);
            if (f) fl.push_back(std::move(*f));
        }
        if (fl.empty()) return;
        const size_t W = fl[0].size();
        const int need = std::max(1, ((int)fl.size() + 1) / 2);
        std::vector<bool> flags(W, false);
        for (size_t w = 0; w < W; ++w) {
            int opp = 0, same = 0;
            for (const auto& f : fl) {
                if (w >= f.size()) continue;
                opp += f[w] == 1;
                same += f[w] == -1;
            }
            flags[w] = opp > same && opp >= need;
        }
        best[i] = longest_flag_run(flags, (long long)outseqs[i].size());
    });
    for (int i = 0; i < n; ++i) {
        if (best[i] < 0) continue;
        res_[i].inversion_bp = best[i];
        if ((double)best[i] >= std::max(500.0, 0.03 * (double)outseqs[i].size()))
            add_note(res_[i], strf("possible partial inversion (~%lld bp on the opposite strand of its closest "
                                   "relatives)",
                                   best[i]));
    }
}

// ------------------------------------------------------------------ 9. report

std::string fmt_float(double v) { return is_nan(v) ? "NA" : strf("%.4f", v); }

void Runner::report(double elapsed) const {
    {
        std::ofstream fh(paths_.at("report"));
        if (!fh) throw std::runtime_error("cannot write " + paths_.at("report"));
        fh << "name\tindex\torder\tlength\tplaced\tstrand\tcut\tidentity\taligned_frac\tpasses\tmin_k\t"
              "extrapolated_bp\tshared_bp\tinversion_bp\tkmer_cis\tkmer_trans\tkmer_agrees\tcomponent\t"
              "kmer_start_diff\tnote\n";
        for (const auto& r : res_) {
            fh << r.name << '\t' << r.index << '\t' << r.order << '\t' << r.length << '\t'
               << (r.placed ? "True" : "False") << '\t' << r.strand << '\t' << r.cut << '\t' << fmt_float(r.identity)
               << '\t' << fmt_float(r.aligned_frac) << '\t' << r.passes << '\t' << r.min_k << '\t'
               << r.extrapolated_bp << '\t' << r.shared_bp << '\t' << r.inversion_bp << '\t' << r.kmer_cis << '\t'
               << r.kmer_trans << '\t' << r.kmer_agrees << '\t' << r.component << '\t' << r.kmer_start_diff << '\t'
               << r.note << '\n';
        }
    }
    long long n_placed = 0, n_flipped = 0;
    for (const auto& r : res_) {
        n_placed += r.placed;
        n_flipped += r.strand == '-';
    }
    const AlignOpts& a = o_.align;
    // integer list, one element per line like json.dump(indent=1)
    auto int_list = [](const std::vector<int>& v) {
        if (v.empty()) return std::string("[]");
        std::string s = "[";
        for (size_t i = 0; i < v.size(); ++i) s += (i ? ",\n    " : "\n    ") + std::to_string(v[i]);
        return s + "\n   ]";
    };
    std::ostringstream js;
    js << "{\n"
       << " \"pandia_version\": " << json_str(kVersion) << ",\n"
       << " \"implementation\": \"graph\",\n"
       << " \"options\": {\n"
       << "  \"threads\": " << o_.threads << ",\n"
       << "  \"k\": " << (o_.k > 0 ? std::to_string(o_.k) : "null") << ",\n"
       << "  \"sketch\": " << (o_.sketch >= 0 ? std::to_string(o_.sketch) : "null") << ",\n"
       << "  \"ladder\": " << json_str(o_.ladder) << ",\n"
       << "  \"order\": " << json_str(o_.order) << ",\n"
       << "  \"start\": " << json_str(o_.start) << ",\n"
       << "  \"snap\": " << (o_.snap ? "true" : "false") << ",\n"
       << "  \"snap_max\": " << o_.snap_max << ",\n"
       << "  \"relatives\": " << o_.relatives << ",\n"
       << "  \"min_identity\": " << json_float(o_.min_identity) << ",\n"
       << "  \"min_aligned\": " << json_float(o_.min_aligned) << ",\n"
       << "  \"components\": " << (o_.components ? "true" : "false") << ",\n"
       << "  \"conserved_origin\": " << (o_.conserved_origin ? "true" : "false") << ",\n"
       << "  \"start_check_bp\": " << o_.start_check_bp << ",\n"
       << "  \"output_order\": " << json_str(o_.output_order) << ",\n"
       << "  \"align\": {\n"
       << "   \"ks\": " << int_list(a.ks) << ",\n"
       << "   \"bin_bp\": " << a.bin_bp << ",\n"
       << "   \"min_votes\": " << a.min_votes << ",\n"
       << "   \"lookback\": " << a.lookback << ",\n"
       << "   \"max_gap\": " << a.max_gap << ",\n"
       << "   \"match\": " << a.match << ",\n"
       << "   \"mismatch\": " << a.mismatch << ",\n"
       << "   \"gap_open\": " << a.gap_open << ",\n"
       << "   \"gap_ext\": " << a.gap_ext << ",\n"
       << "   \"band_threshold\": " << a.band_threshold << ",\n"
       << "   \"band_pad\": " << a.band_pad << ",\n"
       << "   \"max_dp_cells\": " << a.max_dp_cells << ",\n"
       << "   \"chain_ks\": " << int_list(a.chain_ks) << ",\n"
       << "   \"chain_gap_scale\": " << json_float(a.chain_gap_scale) << ",\n"
       << "   \"chain_gap_cap\": " << json_float(a.chain_gap_cap) << ",\n"
       << "   \"gap_ks\": " << int_list(a.gap_ks) << ",\n"
       << "   \"gap_depth\": " << a.gap_depth << ",\n"
       << "   \"clean_switch\": " << json_float(a.clean_switch) << ",\n"
       << "   \"clean_floor_sub\": " << json_float(a.clean_floor_sub) << ",\n"
       << "   \"clean_adapt\": " << json_float(a.clean_adapt) << ",\n"
       << "   \"clean_adapt_floor\": " << json_float(a.clean_adapt_floor) << ",\n"
       << "   \"clean_adapt_max_run\": " << a.clean_adapt_max_run << "\n"
       << "  },\n"
       << "  \"graph_align\": {\n"
       << "   \"anchor_min\": " << o_.anchor_min << ",\n"
       << "   \"anchor_trim\": " << popts_.anchor_trim << ",\n"
       << "   \"end_pad\": " << popts_.end_pad << ",\n"
       << "   \"node_max_bp\": 32\n"
       << "  }\n"
       << " },\n"
       << " \"elapsed_s\": " << json_float(std::round(elapsed * 100.0) / 100.0) << ",\n"
       << " \"n_sequences\": " << res_.size() << ",\n"
       << " \"n_placed\": " << n_placed << ",\n"
       << " \"n_flipped\": " << n_flipped << ",\n"
       << " \"start_snap_bp\": " << snap_bp_ << ",\n"
       << " \"n_components\": " << n_components_ << ",\n"
       << " \"n_start_flags\": " << n_start_flags_ << ",\n"
       << " \"graph\": {\n"
       << "  \"nodes\": " << cg_.n_nodes() << ",\n"
       << "  \"edges\": " << cg_.edges.size() << ",\n"
       << "  \"bp\": " << cg_.total_bp() << ",\n"
       << "  \"paths\": " << cg_.paths.size() << "\n"
       << " }\n"
       << "}";
    std::ofstream fh(paths_.at("run"));
    if (!fh) throw std::runtime_error("cannot write " + paths_.at("run"));
    fh << js.str();
}

// ------------------------------------------------------------------ run

std::map<std::string, std::string> output_paths(const std::string& prefix) {
    return {{"fasta", prefix + ".fasta"},           {"report", prefix + ".report.tsv"},
            {"tree", prefix + ".tree.nwk"},         {"order", prefix + ".order.txt"},
            {"distances", prefix + ".distances.tsv"}, {"gfa", prefix + ".gfa"},
            {"run", prefix + ".run.json"}};
}

std::vector<SeqResult> Runner::run(const std::string& fasta, const std::string& prefix) {
    const auto t0 = std::chrono::steady_clock::now();
    check_prefix(prefix, {fasta});
    paths_ = output_paths(prefix);
    const std::string outdir = std::filesystem::path(prefix).parent_path().string();
    if (!outdir.empty()) std::filesystem::create_directories(outdir);
    // the start mode is validated before any work (Python fails only when it reaches _cut)
    const std::string& mode = o_.start;
    if (!(mode == "seed" || mode == "anchor" || mode.rfind("ref:", 0) == 0 || mode.rfind("motif:", 0) == 0))
        throw std::invalid_argument("unknown --start mode " + mode);
    read_input(fasta);
    if (mode.rfind("ref:", 0) == 0) {
        const std::string want = mode.substr(4);
        if (std::none_of(recs_.begin(), recs_.end(), [&](const Record& r) { return r.name == want; }))
            throw std::invalid_argument("--start ref: sequence '" + want + "' not found");
    }
    if (mode.rfind("motif:", 0) == 0) {
        auto m = read_fasta(mode.substr(6));
        if (m.empty()) throw std::invalid_argument("motif FASTA is empty");
        motif_ = acgtn(m[0].seq);
    }

    // 1-3. orientation/rotation-invariant k-mer distances, NJ, ladder order
    order_step();
    for (int pos = 0; pos < n_; ++pos) res_[order_[pos]].order = pos;
    // 4-6. progressive graph
    progressive();
    cg_ = g_.compact(32);
    g_ = Graph();  // the construction graph is no longer needed
    {
        std::vector<std::string> names(path_owner_.size());
        for (size_t p = 0; p < names.size(); ++p) names[p] = recs_[(size_t)path_owner_[p]].name;
        write_gfa(cg_, names, paths_.at("gfa"));
    }
    log_info(strf("graph: %d nodes, %zu edges, %lld bp, %zu paths", cg_.n_nodes(), cg_.edges.size(),
                  cg_.total_bp(), cg_.paths.size()));
    // 7. cut and orient
    cut();

    std::vector<std::string> outw(n_);
    for (int i = 0; i < n_; ++i) outw[i] = output_seq(work_[i], res_[i]);
    flag_inversions(outw);
    std::vector<Record> out;
    if (o_.output_order == "tree") {
        for (int i : order_) out.push_back({recs_[i].name, recs_[i].description, output_seq(recs_[i].seq, res_[i])});
    } else {
        for (int i = 0; i < n_; ++i)
            out.push_back({recs_[i].name, recs_[i].description, output_seq(recs_[i].seq, res_[i])});
    }
    write_fasta(paths_.at("fasta"), out);
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    report(elapsed);
    return res_;
}

// realpath() of an existing path; empty if it cannot be resolved (e.g. it does not exist).
std::string real_path(const std::string& p) {
    char buf[PATH_MAX];
    if (::realpath(p.c_str(), buf)) return buf;
    return "";
}
bool is_dir(const std::string& p) {
    struct stat st;
    return ::stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

}  // namespace

// ------------------------------------------------------------------ public API

void check_prefix(const std::string& prefix, const std::vector<std::string>& inputs) {
    if (prefix.empty() || prefix.back() == '/' || is_dir(prefix))
        throw std::invalid_argument("-o is a prefix, e.g. out/mito (writes out/mito.fasta, out/mito.report.tsv, ...); "
                                    "got a directory: " +
                                    py_repr(prefix));
    std::set<std::string> in_real;
    for (const auto& f : inputs)
        if (!f.empty()) {
            std::string r = real_path(f);
            if (!r.empty()) in_real.insert(r);
        }
    for (const auto& kv : output_paths(prefix)) {
        const std::string& path = kv.second;
        if (is_dir(path)) throw std::invalid_argument("output " + path + " is an existing directory; choose a different -o");
        // a path that does not exist cannot be an (existing) input file
        std::string r = real_path(path);
        if (!r.empty() && in_real.count(r))
            throw std::invalid_argument("output " + path + " would overwrite the input file; choose a different -o");
    }
}

std::vector<SeqResult> run_pandia(const std::string& fasta, const std::string& prefix, const Options& opts) {
    Runner r(opts);
    return r.run(fasta, prefix);
}

}  // namespace pandia
