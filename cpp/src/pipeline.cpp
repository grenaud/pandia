// Placement, cut, checks and report: port of src/pandia/pipeline.py (Pandia.run) with the vg
// variation graph replaced by progressive coordinate maps (see DESIGN.md, "Replacing the graph"
// and "Start and projection"). Function and variable names follow the Python code where a
// function is a port (_order, _cut, _tie_component, _project_members, _check_starts,
// _flag_inversions, _report), so the two can be read side by side.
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

#include "kmers.hpp"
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

// ------------------------------------------------------------------ coordinate maps

// The placement state of one sequence (the analog of its path in the vg graph).
struct Frame {
    bool placed = false;
    int comp = -1;           // component (index into Runner::founders)
    char strand = '+';       // frame orientation vs the input ('-': reverse complement)
    long long rot = 0;       // frame[p] = X[(p + rot) % L], X = oriented working sequence
    std::string seq;         // working sequence in the frame (backbone orientation)
    std::vector<int> coord;  // founder coordinate of every frame position, or -1
    std::vector<int> rels;   // relatives whose alignments built the map, closest first
};

struct Proj {
    long long pos;      // frame position of the target homologous to the backbone coordinate
    long long extrap;   // |signed distance| between that coordinate and the anchor base used
    long long shared;   // number of mapped positions of the target
};

// graph.project(B, cB, S) for a member S that carries founder coordinates: among S's frame
// positions with a coordinate, the one whose coordinate is the last at or before cB on the
// backbone circle or the next after it (whichever is nearer; ties backward); the projection is
// extrapolated from it by the signed backbone distance. None if S has no mapped position.
std::optional<Proj> project_to_member(const std::vector<int>& coord, long long LB, long long cB) {
    const long long Lq = (long long)coord.size();
    std::vector<int> inv(LB, -1);
    long long shared = 0;
    for (long long p = 0; p < Lq; ++p)
        if (coord[p] >= 0) {
            inv[coord[p]] = (int)p;
            ++shared;
        }
    if (!shared || LB <= 0) return std::nullopt;
    cB = pymod(cB, LB);
    long long c = cB;
    if (inv[cB] < 0) {
        long long prev = -1, bwd = 0, next = -1, fwd = 0;
        for (long long d = 1; d < LB; ++d) {
            long long x = pymod(cB - d, LB);
            if (inv[x] >= 0) { prev = x; bwd = d; break; }
        }
        for (long long d = 1; d < LB; ++d) {
            long long x = pymod(cB + d, LB);
            if (inv[x] >= 0) { next = x; fwd = d; break; }
        }
        c = (bwd <= fwd) ? prev : next;
    }
    long long e = pymod(cB - c + LB / 2, LB) - LB / 2;  // signed backbone distance anchor -> cB
    return Proj{pymod(inv[c] + e, Lq), std::llabs(e), shared};
}

// graph.project(Pm, p, F) in the other direction: frame position p of member m -> founder
// coordinate, through m's own coordinate map (nearest mapped position of m, ties backward,
// extrapolated by the signed distance on m's circle). None if m has no mapped position.
std::optional<long long> member_to_founder(const std::vector<int>& coord, long long LF, long long p) {
    const long long Lm = (long long)coord.size();
    if (Lm == 0 || LF <= 0) return std::nullopt;
    p = pymod(p, Lm);
    long long a = -1;
    if (coord[p] >= 0) {
        a = p;
    } else {
        long long prev = -1, bwd = 0, next = -1, fwd = 0;
        for (long long d = 1; d < Lm; ++d) {
            long long x = pymod(p - d, Lm);
            if (coord[x] >= 0) { prev = x; bwd = d; break; }
        }
        for (long long d = 1; d < Lm; ++d) {
            long long x = pymod(p + d, Lm);
            if (coord[x] >= 0) { next = x; fwd = d; break; }
        }
        if (prev < 0) return std::nullopt;
        a = (bwd <= fwd) ? prev : next;
    }
    long long e = pymod(p - a + Lm / 2, Lm) - Lm / 2;
    return pymod(coord[a] + e, LF);
}

// ------------------------------------------------------------------ the pipeline

class Runner {
  public:
    Runner(const Options& o) : o_(o) {}
    std::vector<SeqResult> run(const std::string& fasta, const std::string& prefix);

  private:
    const Options& o_;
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
    std::vector<int> founders_;          // founder of each component (component 0: the seed)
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
    void cut();
    std::vector<int> coverage(const std::vector<int>& mem, int comp) const;
    std::pair<long long, long long> snap(const std::vector<int>& mem, int comp, long long cB, bool prefer_runs) const;
    long long core_anchor(const std::vector<int>& mem, int comp) const;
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
    void project_members(int comp, long long cB, char frame, const std::vector<int>& mem, int comp_no,
                         const std::string& note, int self_i = -1, long long self_pos = -1);
    void check_starts(int n_rel = 4);
    void flag_inversions(const std::vector<std::string>& outseqs, int n_rel = 4);
    void report(double elapsed) const;
    void dump_maps(const std::string& path) const;
};

// Debugging aid (environment variable PANDIA_DUMP_MAPS): one line per placed sequence with its
// frame (component, strand, rotation, relatives used, sequence) and its coordinate map.
void Runner::dump_maps(const std::string& path) const {
    std::ofstream fh(path);
    for (int i : placed_list_) {
        const Frame& f = F_[i];
        fh << recs_[i].name << "\t" << f.comp << "\t" << f.strand << "\t" << f.rot << "\t";
        for (size_t t = 0; t < f.rels.size(); ++t) fh << (t ? "," : "") << recs_[f.rels[t]].name;
        fh << "\t" << f.seq << "\t";
        for (size_t p = 0; p < f.coord.size(); ++p) fh << (p ? "," : "") << f.coord[p];
        fh << "\n";
    }
}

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

// ------------------------------------------------------------------ 4-6. progressive placement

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
    S.placed = true;
    S.comp = 0;
    S.strand = '+';
    S.rot = pymod(org, (long long)work_[seed].size());
    S.seq = rotate(work_[seed], S.rot);
    S.coord.resize(S.seq.size());
    for (size_t p = 0; p < S.coord.size(); ++p) S.coord[p] = (int)p;
    founders_ = {seed};
    placed_list_ = {seed};
    res_[seed].placed = true;
    res_[seed].identity = 1.0;
    res_[seed].aligned_frac = 1.0;
    res_[seed].passes = 0;
    log_info(strf("seed: %s (%zu bp)", recs_[seed].name.c_str(), recs_[seed].seq.size()));

    const int n_total = n_ - 1;
    for (int pos = 1; pos < n_; ++pos) place(order_[pos], pos, n_total);
}

// Longest circular-increasing subsequence of a coordinate map (coord[p] in [0, LB) or -1, p in
// path order, no duplicate coordinates); every other position is set to -1. Being circular
// collinear is invariant under rotating both circles, so the map is read from an anchor
// position a, with positions in the order a, a+1, ..., a-1 and coordinates measured from
// coord[a]: the longest strictly increasing subsequence of that sequence is the largest
// collinear subset containing a (a has value 0, the unique minimum, so it is always part of
// it). The anchor is the middle of the longest stretch of consecutive positions mapped to
// consecutive coordinates, which is surely in the optimal subset. One O(L log L) pass
// (patience sorting with predecessor links).
void keep_collinear(std::vector<int>& coord, long long LB) {
    const long long L = (long long)coord.size();
    // anchor: middle of the longest run with coord[p + 1] == coord[p] + 1 (mod LB)
    long long anchor = -1, best_run = 0;
    for (long long p = 0; p < L;) {
        if (coord[p] < 0) {
            ++p;
            continue;
        }
        long long e = p;
        while (e + 1 < L && coord[e + 1] >= 0 && coord[e + 1] == pymod(coord[e] + 1, LB)) ++e;
        if (e - p + 1 > best_run) {
            best_run = e - p + 1;
            anchor = p + (e - p) / 2;
        }
        p = e + 1;
    }
    if (anchor < 0) return;
    std::vector<long long> pos, val;  // mapped positions from the anchor on, circularly
    for (long long t = 0; t < L; ++t) {
        const long long p = (anchor + t) % L;
        if (coord[p] >= 0) {
            pos.push_back(p);
            val.push_back(pymod(coord[p] - coord[anchor], LB));
        }
    }
    std::vector<long long> tail;  // smallest last value of an increasing subsequence of each length
    std::vector<int> tail_i, prev(pos.size(), -1);
    for (size_t i = 0; i < pos.size(); ++i) {
        const size_t k = (size_t)(std::lower_bound(tail.begin(), tail.end(), val[i]) - tail.begin());
        if (k == tail.size()) {
            tail.push_back(val[i]);
            tail_i.push_back((int)i);
        } else {
            tail[k] = val[i];
            tail_i[k] = (int)i;
        }
        prev[i] = k > 0 ? tail_i[k - 1] : -1;
    }
    if (tail.size() == pos.size()) return;  // already collinear
    std::vector<char> keep(pos.size(), 0);
    for (int i = tail_i.back(); i >= 0; i = prev[(size_t)i]) keep[(size_t)i] = 1;
    for (size_t i = 0; i < pos.size(); ++i)
        if (!keep[i]) coord[pos[i]] = -1;
}

// One sequence: align it to its R nearest placed relatives, build its coordinate map from the
// usable alignments (closest relative first), or found a new component.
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
        r.identity = kNaN;
        r.aligned_frac = kNaN;
        if (o_.components) {
            r.note = "founded a new component (no usable alignment: " + why + ")";
            log_warn(strf("%s has no usable alignment to a placed relative (%s); it founds a new component",
                          recs_[q].name.c_str(), why.c_str()));
            found_component(q);
        } else {
            r.note = "unplaced: no usable alignment (" + why + ")";
            log_warn(strf("%s has no usable alignment to a placed relative (%s); left unplaced", recs_[q].name.c_str(),
                          why.c_str()));
        }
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
        const long long LB = (long long)F_[founders_[comp]].seq.size();
        const std::string oq = strand == '+' ? work_[q] : revcomp(work_[q]);
        std::vector<int> coord(Lq, -1);
        std::vector<int> sup(Lq, -1);  // index into sel of the relative that supplied p
        std::vector<long long> n_sup(sel.size(), 0), M(sel.size(), 0), X(sel.size(), 0);
        // Weighted vote per position: every relative that maps p proposes the founder coordinate
        // of its aligned base (-1 if that base has none), with weight 1 / (D(q, r) + 0.01);
        // the proposal with the largest total weight wins (ties: the one of the closest
        // relative). A single pairwise alignment of divergent sequences misplaces indels now
        // and then (a stretch of tens to hundreds of bases shifted); independent alignments to
        // other relatives rarely make the same error, so they outvote it, while a much closer
        // relative still outweighs several distant ones.
        std::vector<double> w(sel.size());
        for (size_t s = 0; s < sel.size(); ++s) w[s] = 1.0 / (D(q, rels[sel[s]]) + 0.01);
        std::vector<int> prop(sel.size());
        for (long long p = 0; p < Lq; ++p) {
            for (size_t s = 0; s < sel.size(); ++s) {
                const PairAln& a = alns[sel[s]];
                const Frame& Fr = F_[rels[sel[s]]];
                const int m = (long long)a.qmap.size() == Lq ? a.qmap[p] : -1;
                prop[s] = (m < 0 || m >= (int)Fr.seq.size()) ? -2 : Fr.coord[m];  // -2: not mapped
            }
            int best = -1;
            double bw = 0;
            for (size_t s = 0; s < sel.size(); ++s) {
                if (prop[s] == -2) continue;
                bool seen = false;  // proposal already scored for a closer relative
                for (size_t t = 0; t < s && !seen; ++t) seen = prop[t] == prop[s];
                if (seen) continue;
                double tw = 0;
                for (size_t t = s; t < sel.size(); ++t)
                    if (prop[t] == prop[s]) tw += w[t];
                if (best < 0 || tw > bw) {
                    best = (int)s;
                    bw = tw;
                }
            }
            if (best < 0) continue;
            sup[p] = best;
            coord[p] = prop[(size_t)best];
        }
        const std::vector<int> voted = coord;  // before the duplicate and collinearity passes
        // drop duplicate coordinates: keep the position from the closer relative, then the first
        std::vector<int> owner(LB, -1);
        for (long long p = 0; p < Lq; ++p) {
            int c = coord[p];
            if (c < 0) continue;
            if (c >= LB) {  // cannot happen with consistent maps; keep the map valid anyway
                coord[p] = -1;
                continue;
            }
            int o = owner[c];
            if (o < 0) {
                owner[c] = (int)p;
            } else if (sup[p] < sup[o]) {
                coord[o] = -1;
                owner[c] = (int)p;
            } else {
                coord[p] = -1;
            }
        }
        // Collinearity: the vote picks every position's coordinate independently, so neighbors
        // supplied by relatives whose indels are placed differently can cross (p < p' mapped to
        // c > c'), which a path through a graph cannot do; most such positions are wrong (42-58%
        // correct on simulated data vs 91-94% of all mapped positions). Keep the longest
        // circular-increasing subsequence of the map and unmap the rest.
        keep_collinear(coord, LB);
        // composite identity: matches / columns, with each relative's gap columns (inserted +
        // deleted bases) counted in proportion to the positions it supplied. A position counts
        // as aligned if the vote gave it a relative's base, even one without a founder
        // coordinate (aligned to the graph off the backbone, as in vg), unless the duplicate or
        // collinearity pass removed it.
        for (long long p = 0; p < Lq; ++p) {
            if (sup[p] < 0 || (voted[p] >= 0 && coord[p] < 0)) continue;
            const size_t s = (size_t)sup[p];
            const int m = alns[sel[s]].qmap[p];
            const Frame& Fr = F_[rels[sel[s]]];
            ++n_sup[s];
            if (oq[p] == Fr.seq[m] && oq[p] != 'N') ++M[s];
            else ++X[s];
        }
        double num = 0, den = 0;
        long long mapped = 0;
        for (size_t s = 0; s < sel.size(); ++s) {
            const PairAln& a = alns[sel[s]];
            num += (double)M[s];
            den += (double)(M[s] + X[s]);
            if (a.aligned > 0) den += (double)(a.ins + a.del) * (double)n_sup[s] / (double)a.aligned;
            mapped += n_sup[s];
        }
        const double frac = (double)mapped / (double)std::max<long long>(Lq, 1);
        r.identity = den > 0 ? num / den : 0.0;
        r.aligned_frac = frac;
        r.min_k = alns[sel[0]].k_used;
        if (frac < o_.min_aligned) {
            // cannot happen (every usable alignment has aligned_frac >= min_aligned), kept from
            // the Python decision rule: treat as a new component
            r.identity = kNaN;
            r.aligned_frac = kNaN;
            std::string why = strf("identity %.3f, %.1f%% aligned", num / std::max(den, 1.0), 100 * frac);
            if (o_.components) {
                r.note = "founded a new component (no usable alignment: " + why + ")";
                log_warn(strf("%s has no usable alignment to a placed relative (%s); it founds a new component",
                              recs_[q].name.c_str(), why.c_str()));
                found_component(q);
            } else {
                r.note = "unplaced: no usable alignment (" + why + ")";
                log_warn(strf("%s has no usable alignment to a placed relative (%s); left unplaced", recs_[q].name.c_str(),
                              why.c_str()));
            }
        } else {
            if (frac < 0.9) {
                r.note = strf("partial alignment (%.1f%% aligned)", 100 * frac);
                log_warn(strf("%s: only %.1f%% of the sequence aligned to its placed relatives", recs_[q].name.c_str(),
                              100 * frac));
            }
            Frame& Fq = F_[q];
            Fq.placed = true;
            Fq.comp = comp;
            Fq.strand = strand;
            Fq.rot = 0;
            Fq.seq = oq;
            Fq.coord = std::move(coord);
            for (size_t t : sel) Fq.rels.push_back(rels[t]);
            placed_list_.push_back(q);
            r.placed = true;
        }
    }
    log_info(strf("[%d/%d] %s: identity %.3f, aligned %.1f%%, passes %d", done, n_total, recs_[q].name.c_str(),
                  is_nan(r.identity) ? 0.0 : r.identity, 100 * (is_nan(r.aligned_frac) ? 0.0 : r.aligned_frac),
                  r.passes));
}

// Pandia._found_component with Pandia._kmer_frame: q is oriented and rotated by k-mer voting
// against its nearest placed frame and becomes a new component with its own coordinates.
void Runner::found_component(int q) {
    const int nb = by_distance(q, placed_list_)[0];
    auto fo = frame_offset2(F_[nb].seq, work_[q]);
    Frame& Fq = F_[q];
    Fq.strand = fo ? fo->strand : '+';
    Fq.rot = fo ? fo->q0 : 0;
    Fq.seq = rotate(Fq.strand == '+' ? work_[q] : revcomp(work_[q]), Fq.rot);
    Fq.coord.resize(Fq.seq.size());
    for (size_t p = 0; p < Fq.coord.size(); ++p) Fq.coord[p] = (int)p;
    Fq.placed = true;
    Fq.comp = (int)founders_.size();
    founders_.push_back(q);
    placed_list_.push_back(q);
    res_[q].placed = true;
}

// ------------------------------------------------------------------ 7. cut

// Pandia._coverage, per backbone base. In the vg graph a path shares a backbone node only where
// it spells the same sequence (variation splits nodes), so a member covers founder coordinate c
// when it maps a position to c AND its base there equals the founder's base (coverage of
// aligned but substituted bases would make almost every column "shared by all" and the snap
// would never move, unlike Python's).
std::vector<int> Runner::coverage(const std::vector<int>& mem, int comp) const {
    const std::string& B = F_[founders_[comp]].seq;
    std::vector<int> cov(B.size(), 0);
    for (int i : mem) {
        const Frame& Fi = F_[i];
        for (size_t p = 0; p < Fi.coord.size(); ++p) {
            int c = Fi.coord[p];
            if (c >= 0 && Fi.seq[p] == B[c] && B[c] != 'N') cov[c]++;
        }
    }
    return cov;
}

// Pandia._snap: move cB to a nearby coordinate that the most members share. Returns (new
// coordinate, distance moved).
// Python snaps to the nearest base of any node with maximum coverage, including 1-bp nodes. A
// 1-bp column "shared by all" is fragile here: in a divergent region a member whose map is
// locally shifted (an indel placed elsewhere by its pairwise alignment, often an equally good
// placement) still matches the founder's base by chance with probability ~1/4, and its start
// is then projected that shift off. In vg such a member's path usually leaves the backbone
// nodes around the indel, so Python rarely meets the problem. Here every max-coverage
// coordinate belongs to a RUN: consecutive max-coverage coordinates that every member maps
// collinearly with identical bases (no member leaves or rejoins the founder's sequence inside
// it: the analog of a vg node, or of adjacent nodes, shared by all). The target minimizes
//     circular distance from cB + kSnapPenalty * max(0, kSnapRun - run length),
// i.e. a run of >= kSnapRun bases is preferred to a shorter one up to kSnapPenalty bp per
// missing base (at most 60 bp). Ties: the nearer, then the first coordinate. Chosen on the 80
// simulated benchmark cases (--start seed): sequences > 10 columns off 5 -> 0 (Python: 0), mean
// start error 0.160 -> 0.025 columns (Python 0.095); see tests/integration_results.md.
// The run preference applies only when prefer_runs is set (--start seed, whose start is the
// seed's arbitrary input start). With --start ref:/motif: the user chose the start, so Python's
// rule is kept exactly: cB stays if it has maximum coverage, otherwise it moves to the nearest
// max-coverage coordinate, however short its run (ties: the first coordinate).
constexpr int kSnapRun = 4;
constexpr double kSnapPenalty = 20.0;

std::pair<long long, long long> Runner::snap(const std::vector<int>& mem, int comp, long long cB,
                                             bool prefer_runs) const {
    const std::string& B = F_[founders_[comp]].seq;
    const long long LB = (long long)B.size();
    if (!LB) return {cB, 0};
    const std::vector<int> cov = coverage(mem, comp);
    const int cmax = *std::max_element(cov.begin(), cov.end());
    if (!prefer_runs) {  // Python's _snap, per base
        if (cov[pymod(cB, LB)] == cmax) return {cB, 0};
        long long best = -1, bd = 0;
        for (long long c = 0; c < LB; ++c) {
            if (cov[c] != cmax) continue;
            const long long d = std::min(pymod(c - cB, LB), pymod(cB - c, LB));
            if (best < 0 || d < bd) {
                best = c;
                bd = d;
            }
        }
        return {best, bd};  // cmax is attained, so best >= 0
    }
    // brk[c]: some member leaves or rejoins the founder's sequence between c and c + 1 (circular)
    std::vector<char> brk(LB, 0);
    std::vector<int> at(LB);
    for (int i : mem) {
        const Frame& Fi = F_[i];
        const long long Li = (long long)Fi.seq.size();
        std::fill(at.begin(), at.end(), -1);
        for (long long p = 0; p < Li; ++p) {
            const int c = Fi.coord[p];
            if (c >= 0 && Fi.seq[p] == B[c] && B[c] != 'N') at[c] = (int)p;
        }
        for (long long c = 0; c < LB; ++c) {
            const long long c1 = (c + 1) % LB;
            const bool on0 = at[c] >= 0, on1 = at[c1] >= 0;
            if (on0 != on1 || (on0 && at[c1] != (at[c] + 1) % Li)) brk[c] = 1;
        }
    }
    // length of the run of max-coverage coordinates containing each coordinate (0 elsewhere)
    std::vector<long long> run(LB, 0);
    long long s0 = -1;  // a run start: max coverage at s0, and s0 - 1 not joined to it
    for (long long c = 0; c < LB && s0 < 0; ++c) {
        const long long cp = (c + LB - 1) % LB;
        if (cov[c] == cmax && !(cov[cp] == cmax && !brk[cp])) s0 = c;
    }
    if (s0 < 0) {  // the whole circle is one run
        return {cB, 0};
    }
    for (long long t = 0; t < LB;) {
        const long long c = (s0 + t) % LB;
        if (cov[c] != cmax) {
            ++t;
            continue;
        }
        long long e = t;  // run [t, e] in offsets from s0
        while (e + 1 < LB && !brk[(s0 + e) % LB] && cov[(s0 + e + 1) % LB] == cmax) ++e;
        for (long long u = t; u <= e; ++u) run[(s0 + u) % LB] = e - t + 1;
        t = e + 1;
    }
    // cost of a candidate: distance + kSnapPenalty per base its run is shorter than kSnapRun
    auto cost = [&](long long c, long long d) {
        return (double)d + kSnapPenalty * (double)std::max<long long>(0, kSnapRun - run[c]);
    };
    long long best = -1, bd = 0;
    double bc = 0;
    for (long long c = 0; c < LB; ++c) {
        if (run[c] == 0) continue;
        const long long d = std::min(pymod(c - cB, LB), pymod(cB - c, LB));
        const double x = cost(c, d);
        if (best < 0 || x < bc || (x == bc && d < bd)) {
            best = c;
            bd = d;
            bc = x;
        }
    }
    return best < 0 ? std::make_pair(cB, 0LL) : std::make_pair(best, bd);
}

// Pandia._core_anchor: backbone coordinate of the longest node shared by the most members
// (ties: the first node in backbone order). The founder's nodes are rebuilt from the maps:
// vg construct cuts the founder into nodes of at most 32 bp from its first base (and
// vg mod -X 32 keeps that bound), and every member splits a node where it leaves or rejoins
// the founder's sequence (a substitution, an insertion or a deletion relative to it). The
// backbone path starts at coordinate 0, so no node spans the end of the circle.
long long Runner::core_anchor(const std::vector<int>& mem, int comp) const {
    const std::string& B = F_[founders_[comp]].seq;
    const long long LB = (long long)B.size();
    std::vector<int> cov = coverage(mem, comp);
    std::vector<char> brk(LB, 0);  // brk[c]: node boundary between c and c + 1
    for (long long c = 0; c < LB; ++c)
        if ((c + 1) % 32 == 0 || c == LB - 1) brk[c] = 1;
    std::vector<int> at(LB);
    for (int i : mem) {
        const Frame& Fi = F_[i];
        std::fill(at.begin(), at.end(), -1);
        for (size_t p = 0; p < Fi.coord.size(); ++p)
            if (Fi.coord[p] >= 0 && Fi.seq[p] == B[Fi.coord[p]]) at[Fi.coord[p]] = (int)p;
        for (long long c = 0; c + 1 < LB; ++c) {
            const bool on0 = at[c] >= 0, on1 = at[c + 1] >= 0;
            if (on0 != on1 || (on0 && on1 && at[c + 1] != at[c] + 1)) brk[c] = 1;
        }
    }
    const int cmax = *std::max_element(cov.begin(), cov.end());
    if (cmax < (int)mem.size())
        log_warn(strf("no block is shared once by all %zu sequences (best: %d)", mem.size(), cmax));
    long long best = -1, best_len = 0;
    for (long long s = 0; s < LB;) {
        long long e = s;
        while (!brk[e]) ++e;  // node [s, e]; coverage is constant inside a node
        if (cov[s] == cmax && e - s + 1 > best_len) {
            best = s;
            best_len = e - s + 1;
        }
        s = e + 1;
    }
    return best < 0 ? 0 : best;
}

// Pandia._motif_coord: the motif aligned to every component founder's frame; the best score
// wins (ties: the first component). Returns (founder, coordinate of the motif's first base,
// strand of the motif).
// Python requires vg giraffe to map the motif and raises "motif does not align to any component founder"
// otherwise. align_motif alone accepts any positive score, and a semi-global alignment of an
// UNRELATED motif of up to ~100 bp to both strands of a 16 kb circle nearly always scores a few
// points (random motifs of 15-80 bp: median 3-8, at most 14 in 40 trials on a mammal
// mitogenome), so a wrong motif would silently rotate every genome to an arbitrary place. The
// best hit must therefore also be significant:
//     score >= max(chance + kMotifMargin, kMotifMinFrac * match * non-N motif bases),
// where chance = the best score of kMotifShuffles shuffled copies of the motif (same base
// composition, fixed seed, so the result is reproducible) against the same founder frame. The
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
    // chance level: shuffled copies of the motif against the winning founder's frame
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

// Pandia._tie_component: start of a component that is not connected to the reference one, by
// k-mer voting of every member against its closest reference outputs, carried into the
// founder's coordinates through the member's own map; majority strand, circular median.
std::optional<Runner::Tie> Runner::tie_component(const std::vector<int>& mem,
                                                 const std::map<int, std::string>& outs_ref, int n_rel) const {
    const int fb = mem[0];
    const long long LF = (long long)F_[fb].seq.size();
    std::vector<int> refs;
    for (const auto& kv : outs_ref) refs.push_back(kv.first);
    std::vector<std::pair<char, long long>> est;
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
            const char frame_m = mul(s_m, Fm.strand);  // output orientation vs m's frame
            if (m == fb) {
                est.emplace_back(frame_m, cm);
                continue;
            }
            auto pr = member_to_founder(Fm.coord, LF, cm);
            if (!pr) continue;
            est.emplace_back(frame_m, *pr);  // frames share the founder's orientation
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

// Pandia._project_members: start and strand of every member from the backbone coordinate cB
// (founder coordinates of component `comp`); `frame` = output orientation vs the founder frame.
// self_i/self_pos: a member whose start is known in its own frame (--start ref:NAME).
void Runner::project_members(int comp, long long cB, char frame, const std::vector<int>& mem, int comp_no,
                             const std::string& note, int self_i, long long self_pos) {
    const long long LB = (long long)F_[founders_[comp]].seq.size();
    for (int i : mem) {
        SeqResult& r = res_[i];
        const Frame& Fi = F_[i];
        r.component = comp_no;
        std::optional<Proj> pr;
        if (i == self_i) {
            long long shared = 0;
            for (int c : Fi.coord) shared += c >= 0;
            pr = Proj{self_pos, 0, shared};
        } else {
            pr = project_to_member(Fi.coord, LB, cB);
        }
        if (!pr) {
            r.placed = false;
            r.component = -1;
            add_note(r, "no position shared with the backbone");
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

    // components, members in progressive order (component ids are in founding order, i.e. in
    // the order of their first member, like _path_components' labels)
    std::map<int, std::vector<int>> members;
    for (int i : placed) members[F_[i].comp].push_back(i);

    const std::string& mode = o_.start;
    const int seed = order_[0];
    char frame = '+';
    auto largest = [&]() {
        const int sl = F_[seed].placed ? F_[seed].comp : -1;
        int best = -1;
        std::tuple<size_t, bool, int> bk{};
        for (const auto& kv : members) {
            std::tuple<size_t, bool, int> k(kv.second.size(), kv.first == sl,
                                            -*std::min_element(kv.second.begin(), kv.second.end()));
            if (best < 0 || k > bk) {
                best = kv.first;
                bk = k;
            }
        }
        return best;
    };
    auto comp_of = [&](int i) { return F_[i].placed ? F_[i].comp : -1; };

    int ref = -1, bi = -1;
    long long cB = 0;
    int self_i = -1;     // ref:NAME: the reference member, projected in its own frame
    long long self_p0 = 0;
    if (mode == "seed" || mode.rfind("ref:", 0) == 0) {
        if (mode.rfind("ref:", 0) == 0) {
            const std::string want = mode.substr(4);
            int hit = -1;
            for (int i = 0; i < n_; ++i)
                if (recs_[i].name == want) { hit = i; break; }
            if (hit < 0) throw std::invalid_argument("--start ref: sequence '" + want + "' not found");
            bi = hit;
            if (!res_[bi].placed)
                throw std::invalid_argument("--start ref: sequence '" + want + "' was not placed");
            ref = F_[bi].comp;
        } else {
            ref = largest();
            bi = comp_of(seed) == ref ? seed : members[ref][0];
            if (bi != seed)
                log_warn(strf("the seed %s is in a component of %zu sequence(s); the start is taken from %s, "
                              "which founded the largest component (%zu sequences)",
                              recs_[seed].name.c_str(),
                              members.count(comp_of(seed)) ? members[comp_of(seed)].size() : (size_t)0,
                              recs_[bi].name.c_str(), members[ref].size()));
        }
        const Frame& Fb = F_[bi];
        const long long L = (long long)work_[bi].size();
        const long long p0 = input_to_path(0, Fb.strand, Fb.rot, L);  // frame position of input 0
        if (bi == founders_[ref]) {
            cB = p0;  // founder: coordinates = frame positions
        } else {
            auto c = member_to_founder(Fb.coord, (long long)F_[founders_[ref]].seq.size(), p0);
            if (!c) throw std::runtime_error("--start ref: sequence '" + recs_[bi].name +
                                             "' shares no position with its component's backbone");
            cB = *c;
            self_i = bi;
            self_p0 = p0;
        }
        frame = Fb.strand;  // output frame = backbone input orientation
    } else if (mode == "anchor") {
        ref = largest();
        bi = comp_of(seed) == ref ? seed : members[ref][0];
        cB = core_anchor(members[ref], ref);
        frame = '+';
    } else if (mode.rfind("motif:", 0) == 0) {
        std::vector<int> cands;
        for (const auto& kv : members) cands.push_back(comp_of(seed) == kv.first ? seed : kv.second[0]);
        motif_coord(cands, bi, cB, frame);
        ref = F_[bi].comp;
    } else {
        throw std::invalid_argument("unknown --start mode " + mode);
    }

    snap_bp_ = 0;
    const std::vector<int>& refm = members[ref];
    std::vector<int> good;
    for (int i : refm)
        if (!(!is_nan(res_[i].aligned_frac) && res_[i].aligned_frac < 0.9)) good.push_back(i);
    if (good.empty()) good = refm;
    if (o_.snap && mode != "anchor") {
        const bool limited = mode != "seed";
        auto [ncB, moved] = snap(good, ref, cB, /*prefer_runs=*/!limited);
        if (limited && moved > o_.snap_max) {
            log_warn(strf("start not moved: the nearest position shared by the most sequences is %lld bp away "
                          "(> %d); some sequences may lack the start region",
                          moved, o_.snap_max));
        } else {
            cB = ncB;
            snap_bp_ = moved;
            if (moved > 500)
                log_warn(strf("start moved %lld bp to the nearest position shared by the most sequences", moved));
            else if (moved)
                log_info(strf("start moved %lld bp to the nearest position shared by the most sequences", moved));
        }
    }
    if (snap_bp_ != 0) self_i = -1;  // the start moved: project the reference member like the others
    // orientation of the backbone's output relative to the backbone's input
    const char bframe = mul(frame, F_[bi].strand);
    const KmerProfile& Bp = profiles_[bi];
    project_members(ref, cB, frame, refm, 0, "", self_i, self_p0);

    // other components: start placed by k-mer voting against the reference outputs
    std::map<int, std::string> outs_ref;
    for (int i : refm)
        if (res_[i].placed) outs_ref[i] = output_seq(work_[i], res_[i]);
    int cno = 0, n_comp_ok = 1;
    for (const auto& kv : members) {  // component ids follow the order of their first member
        if (kv.first == ref) continue;
        ++cno;
        const std::vector<int>& mem = kv.second;
        auto tie = tie_component(mem, outs_ref);
        if (!tie) {
            for (int i : mem) {
                res_[i].placed = false;
                res_[i].component = -1;
                add_note(res_[i], "its component could not be related to the reference component");
            }
            continue;
        }
        ++n_comp_ok;
        log_warn(strf("component %d (%zu sequence(s), founded by %s) is not connected to the reference "
                      "component; its start was placed by k-mer voting (%d estimates, spread %lld bp)",
                      cno, mem.size(), recs_[mem[0]].name.c_str(), tie->n_est, tie->spread));
        project_members(kv.first, tie->pos, tie->frame, mem, cno,
                        strf("component %d: start tied to the reference component by k-mer voting "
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
        if (r.placed) continue;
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
       << " \"implementation\": \"pandia-cpp\",\n"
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
       << "  }\n"
       << " },\n"
       << " \"elapsed_s\": " << json_float(std::round(elapsed * 100.0) / 100.0) << ",\n"
       << " \"n_sequences\": " << res_.size() << ",\n"
       << " \"n_placed\": " << n_placed << ",\n"
       << " \"n_flipped\": " << n_flipped << ",\n"
       << " \"start_snap_bp\": " << snap_bp_ << ",\n"
       << " \"n_components\": " << n_components_ << ",\n"
       << " \"n_start_flags\": " << n_start_flags_ << "\n"
       << "}";
    std::ofstream fh(paths_.at("run"));
    if (!fh) throw std::runtime_error("cannot write " + paths_.at("run"));
    fh << js.str();
}

// ------------------------------------------------------------------ run

std::map<std::string, std::string> output_paths(const std::string& prefix) {
    return {{"fasta", prefix + ".fasta"},           {"report", prefix + ".report.tsv"},
            {"tree", prefix + ".tree.nwk"},         {"order", prefix + ".order.txt"},
            {"distances", prefix + ".distances.tsv"}, {"run", prefix + ".run.json"}};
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
    // 4-6. progressive placement (coordinate maps instead of the vg graph)
    progressive();
    if (std::getenv("PANDIA_DUMP_MAPS")) dump_maps(prefix + ".maps.tsv");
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
