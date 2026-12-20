// Anchor-chained, gap-filling partial-order aligner (poa.hpp).
#include "poa.hpp"

#include <algorithm>
#include <climits>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace pandia {
namespace {
constexpr int NEG = std::numeric_limits<int>::min() / 4;
constexpr int SRC = LocalDag::SRC;
inline int code_of(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; }
}  // namespace

// =============================================================================================
// PoaDP: partial-order Gotoh on a LocalDag.
//
// H[v][j] = best score of q[0..j) against a path from the source ending at node v (v used:
// aligned to q[j-1] or deleted), F[v][j] = same with v deleted (vertical gap state), E =
// insertion state (horizontal, within row v). A gap of length L scores gap_open + L*gap_ext.
// The source row is implicit: Hs(0) = 0, Hs(j) = gap_open + j*gap_ext (leading insertion).
// Rows are computed in node order; a row's H and F live in a pooled buffer that is released
// as soon as its last successor is computed (so memory is the number of live rows, i.e. the
// width of the DAG, times the row length). The traceback keeps one byte per cell (bit 1: H comes
// from F; else bit 0: H comes from E; else from the diagonal; bit 2: E extended; bit 3: F
// extended) plus, for nodes with several predecessors, the index of the predecessor of the
// diagonal and F moves. The recurrence along a row is branch-free, with a per-letter score
// profile of the query.

long long PoaDP::cells(const LocalDag& g, int m) {
    const int n = g.size();
    if (g.lo.empty()) return (long long)n * (m + 1);
    long long c = 0;
    for (int v = 0; v < n; ++v) {
        const int w = std::min(m, g.hi[(size_t)v]) - std::max(0, g.lo[(size_t)v]) + 1;
        if (w > 0) c += w;
    }
    return c;
}

bool PoaDP::align(const LocalDag& g, const char* q, int m, int match, int mismatch, int gap_open, int gap_ext,
                  int& score, std::vector<PoaOp>& ops) {
    ops.clear();
    const int n = g.size();
    const int goe = gap_open + gap_ext, ge = gap_ext;
    const int fs = g.free_start ? 1 : 0;
    const bool band = !g.lo.empty();
    lo_.resize((size_t)n);
    hi_.resize((size_t)n);
    tbo_.resize((size_t)n + 1);
    sideo_.resize((size_t)n + 1);
    last_.assign((size_t)n, -1);
    slot_.assign((size_t)n, -1);
    size_t tot = 0, side = 0;
    for (int v = 0; v < n; ++v) {
        int lo = band ? std::max(0, g.lo[(size_t)v]) : 0, hi = band ? std::min(m, g.hi[(size_t)v]) : m;
        if (lo > hi) lo = 0, hi = -1;
        lo_[(size_t)v] = lo;
        hi_[(size_t)v] = hi;
        tbo_[(size_t)v] = tot;
        sideo_[(size_t)v] = side;
        tot += (size_t)(hi - lo + 1);
        const int np = g.pstart[(size_t)v + 1] - g.pstart[(size_t)v] + fs;
        if (np > 0xffff) throw std::runtime_error("poa: too many predecessors");
        if (np > 1) side += (size_t)(hi - lo + 1);
        for (int k = g.pstart[(size_t)v]; k < g.pstart[(size_t)v + 1]; ++k)
            if (g.plist[(size_t)k] >= 0) last_[(size_t)g.plist[(size_t)k]] = v;
    }
    tb_.resize(tot);
    sideD_.resize(side);
    sideF_.resize(side);
    isend_.assign((size_t)n, 0);
    bool src_end = g.free_end;
    if (!g.free_end)
        for (int u : g.end_preds) {
            if (u == SRC) src_end = true;
            else isend_[(size_t)u] = 1;
        }
    auto Hs = [&](int j) { return j == 0 ? 0 : gap_open + gap_ext * j; };
    int best = NEG, bestv = -2;
    if (src_end) {
        best = Hs(m);
        bestv = SRC;
    }
    // score profile: prof_[c * (m+1) + j] = score of graph letter c (A C G T other) against
    // q[j-1]; offset 0 has no diagonal move (its D is -inf anyway)
    prof_.resize((size_t)5 * (size_t)(m + 1));
    for (int c = 0; c < 5; ++c) {
        int* P = &prof_[(size_t)c * (size_t)(m + 1)];
        P[0] = mismatch;
        for (int j = 1; j <= m; ++j) P[j] = (c < 4 && code_of(q[j - 1]) == c) ? match : mismatch;
    }
    free_rows_.clear();
    for (int i = (int)rows_.size() - 1; i >= 0; --i) free_rows_.push_back(i);
    auto release = [&](int v) {
        if (slot_[(size_t)v] >= 0) free_rows_.push_back(slot_[(size_t)v]);
        slot_[(size_t)v] = -1;
    };

    for (int v = 0; v < n; ++v) {
        const int lo = lo_[(size_t)v], hi = hi_[(size_t)v], W = hi - lo + 1;
        int slot;
        if (!free_rows_.empty()) {
            slot = free_rows_.back();
            free_rows_.pop_back();
        } else {
            slot = (int)rows_.size();
            rows_.emplace_back();
        }
        slot_[(size_t)v] = slot;
        Row& R = rows_[(size_t)slot];
        const int p0 = g.pstart[(size_t)v], np = g.pstart[(size_t)v + 1] - p0 + fs;
        if (W <= 0) {
            R.H.clear();
            R.F.clear();
        } else {
            R.H.resize((size_t)W);
            R.F.resize((size_t)W);
            D_.resize((size_t)W);
            Fx_.resize((size_t)W);
            int* __restrict__ D = D_.data();
            int* __restrict__ F = R.F.data();
            uint8_t* __restrict__ fx = Fx_.data();
            // ---- gather: D[k] = best H[u][j-1], F[k] = best deletion of v (j = lo + k)
            const int u0 = (fs || np == 0) ? SRC : g.plist[(size_t)p0];
            if (np == 1 && u0 >= 0) {  // one predecessor (most nodes): plain copies
                const Row& U = rows_[(size_t)slot_[(size_t)u0]];
                const int* __restrict__ UH = U.H.data();
                const int* __restrict__ UF = U.F.data();
                const int lu = lo_[(size_t)u0], hu = hi_[(size_t)u0];
                const int ja = std::max(lo, lu + 1), jb = std::min(hi, hu + 1);
                for (int k = 0; k < W; ++k) D[k] = NEG;
                for (int j = ja; j <= jb; ++j) D[j - lo] = UH[j - 1 - lu];
                const int fa = std::max(lo, lu), fb = std::min(hi, hu);
                for (int k = 0; k < W; ++k) F[k] = NEG, fx[k] = 0;
                for (int j = fa; j <= fb; ++j) {
                    const int fo = UH[j - lu] + goe, fe = UF[j - lu] + ge;
                    fx[j - lo] = (uint8_t)((fe > fo) << 3);
                    F[j - lo] = fe > fo ? fe : fo;
                }
            } else if (np == 1) {  // only the source (deletion opened right after it)
                for (int k = 0; k < W; ++k) {
                    const int j = lo + k;
                    D[k] = j >= 1 ? Hs(j - 1) : NEG;
                    F[k] = Hs(j) + goe;
                    fx[k] = 0;
                }
            } else {  // several predecessors (or a free start): maxima with the argmax
                Dp_.resize((size_t)W);
                Fp_.resize((size_t)W);
                for (int k = 0; k < W; ++k) D[k] = F[k] = NEG, Dp_[(size_t)k] = Fp_[(size_t)k] = 0, fx[k] = 0;
                for (int kp = 0; kp < np; ++kp) {
                    const int u = (fs && kp == 0) ? SRC : g.plist[(size_t)(p0 + kp - fs)];
                    if (u == SRC) {
                        for (int j = std::max(lo, 1); j <= hi; ++j) {
                            const int val = Hs(j - 1);
                            if (val > D[j - lo]) D[j - lo] = val, Dp_[(size_t)(j - lo)] = (uint16_t)kp;
                        }
                        if (!fs)  // not with a free start: starting later is free
                            for (int j = lo; j <= hi; ++j) {
                                const int val = Hs(j) + goe;
                                if (val > F[j - lo]) F[j - lo] = val, Fp_[(size_t)(j - lo)] = (uint16_t)kp, fx[j - lo] = 0;
                            }
                        continue;
                    }
                    const Row& U = rows_[(size_t)slot_[(size_t)u]];
                    const int lu = lo_[(size_t)u], hu = hi_[(size_t)u];
                    const int* UH = U.H.data();
                    const int* UF = U.F.data();
                    const int ja = std::max(lo, lu + 1), jb = std::min(hi, hu + 1);
                    for (int j = ja; j <= jb; ++j) {
                        const int val = UH[j - 1 - lu];
                        if (val > D[j - lo]) D[j - lo] = val, Dp_[(size_t)(j - lo)] = (uint16_t)kp;
                    }
                    const int fa = std::max(lo, lu), fb = std::min(hi, hu);
                    for (int j = fa; j <= fb; ++j) {
                        const int fo = UH[j - lu] + goe, fe = UF[j - lu] + ge;
                        const int val = fe > fo ? fe : fo;
                        if (val > F[j - lo])
                            F[j - lo] = val, Fp_[(size_t)(j - lo)] = (uint16_t)kp, fx[j - lo] = (uint8_t)((fe > fo) << 3);
                    }
                }
                if (np > 1) {  // (np == 0: a node without predecessor, unreachable)
                    uint16_t* sd = &sideD_[sideo_[(size_t)v]];
                    uint16_t* sf = &sideF_[sideo_[(size_t)v]];
                    for (int k = 0; k < W; ++k) sd[k] = Dp_[(size_t)k], sf[k] = Fp_[(size_t)k];
                }
            }
            // ---- recurrence along the row, branch-free (the maxima are unpredictable)
            const int* __restrict__ P = prof_.data() + (size_t)code_of(g.base[(size_t)v]) * (size_t)(m + 1) + lo;
            int* __restrict__ H = R.H.data();
            uint8_t* __restrict__ t = &tb_[tbo_[(size_t)v]];
            int e = NEG, hleft = NEG;
            for (int k = 0; k < W; ++k) {
                const int eo = hleft + goe, ee = e + ge;
                const int eext = ee > eo;
                e = eext ? ee : eo;
                const int hd = D[k] + P[k];
                const int s1 = e > hd;
                const int m1 = s1 ? e : hd;
                const int f = F[k];
                const int s2 = f > m1;
                const int h = s2 ? f : m1;
                H[k] = h;
                hleft = h;
                t[k] = (uint8_t)(s1 | (s2 << 1) | (eext << 2) | fx[k]);
            }
        }
        if (W > 0 && (g.free_end || isend_[(size_t)v]) && hi == m && R.H[(size_t)(m - lo)] > best) {
            best = R.H[(size_t)(m - lo)];
            bestv = v;
        }
        for (int k = g.pstart[(size_t)v]; k < g.pstart[(size_t)v + 1]; ++k) {
            const int u = g.plist[(size_t)k];
            if (u >= 0 && last_[(size_t)u] == v) release(u);
        }
        if (last_[(size_t)v] < 0) release(v);
    }
    if (best <= NEG / 2) return false;
    score = best;

    // traceback
    auto pred = [&](int v, int k) { return (fs && k == 0) ? SRC : g.plist[(size_t)(g.pstart[(size_t)v] + k - fs)]; };
    auto multi = [&](int v) { return g.pstart[(size_t)v + 1] - g.pstart[(size_t)v] + fs > 1; };
    rev_.clear();
    int v = bestv, j = m, state = 0;
    while (true) {
        if (v == SRC) {
            while (j > 0) rev_.push_back({-1, --j});
            break;
        }
        if (j < lo_[(size_t)v] || j > hi_[(size_t)v]) return false;  // cannot happen
        const int k = j - lo_[(size_t)v];
        const uint8_t t = tb_[tbo_[(size_t)v] + (size_t)k];
        if (state == 0) {
            const int src = (t & 2) ? 2 : (t & 1);
            if (src == 0) {
                if (j == 0) return false;  // cannot happen
                rev_.push_back({v, j - 1});
                const int kk = multi(v) ? sideD_[sideo_[(size_t)v] + (size_t)k] : 0;
                v = pred(v, kk);
                --j;
                continue;
            }
            state = src;
        }
        if (state == 1) {
            rev_.push_back({-1, j - 1});
            state = (t & 4) ? 1 : 0;
            --j;
        } else {
            rev_.push_back({v, -1});
            const int kk = multi(v) ? sideF_[sideo_[(size_t)v] + (size_t)k] : 0;
            state = (t & 8) ? 2 : 0;
            v = pred(v, kk);
        }
    }
    ops.assign(rev_.rbegin(), rev_.rend());
    return true;
}

// =============================================================================================

void pair_anchors(const std::vector<int>& steps, const PairAln& pa, int min_run, std::vector<GAnchor>& out) {
    if (!pa.ok) return;
    const int Lq = (int)pa.qmap.size();
    const int Lr = (int)steps.size();
    for (int p = 0; p < Lq;) {
        if (pa.qmatch[(size_t)p] != 1 || pa.qmap[(size_t)p] < 0 || pa.qmap[(size_t)p] >= Lr) {
            ++p;
            continue;
        }
        const int s = p;
        while (p + 1 < Lq && pa.qmatch[(size_t)p + 1] == 1 && pa.qmap[(size_t)p + 1] == pa.qmap[(size_t)p] + 1 &&
               pa.qmap[(size_t)p + 1] < Lr)
            ++p;
        if (p - s + 1 >= min_run)
            for (int t = s; t <= p; ++t) out.push_back({steps[(size_t)pa.qmap[(size_t)t]], t});
        ++p;
    }
}

// =============================================================================================
// GraphAligner

void GraphAligner::stamp_resize(int n) {
    if ((int)fmark_.size() >= n) return;
    fmark_.resize((size_t)n, 0);
    bmark_.resize((size_t)n, 0);
    dmin_.resize((size_t)n, 0);
    dmax_.resize((size_t)n, 0);
    emin_.resize((size_t)n, 0);
    emax_.resize((size_t)n, 0);
    local_.resize((size_t)n, -1);
}

// Forward pass over the rank window (rank b1, rank b2): marks (fmark_ = epoch_) the bases
// reachable from b1 by non-closing edges, in rank order in nodes_, with their shortest and
// longest distance from b1 (dist: bases from b1 exclusive to v inclusive). Stops as soon as no
// marked base has a successor further on. Returns true if b2 is reachable from b1.
bool GraphAligner::forward(const Graph& g, int b1, int b2, bool dist) {
    const int E = ++epoch_;
    nodes_.clear();
    const int r1 = g.rank(b1), r2 = g.rank(b2);
    if (r2 <= r1) return false;
    fmark_[(size_t)b1] = E;
    dmin_[(size_t)b1] = dmax_[(size_t)b1] = 0;
    int maxr = r1;
    g.for_succ(b1, [&](int s, bool closing) {
        if (!closing) maxr = std::max(maxr, g.rank(s));
    });
    const std::vector<int>& ord = g.order();
    for (int r = r1 + 1; r <= std::min(r2, maxr); ++r) {
        const int v = ord[(size_t)r];
        bool any = false;
        int mn = INT_MAX, mx = -1;
        g.for_pred(v, [&](int u, bool closing) {
            if (closing || fmark_[(size_t)u] != E) return;
            any = true;
            if (dist) {
                mn = std::min(mn, dmin_[(size_t)u] + 1);
                mx = std::max(mx, dmax_[(size_t)u] + 1);
            }
        });
        if (!any) continue;
        if (v == b2) return true;
        fmark_[(size_t)v] = E;
        dmin_[(size_t)v] = mn;
        dmax_[(size_t)v] = mx;
        nodes_.push_back(v);
        g.for_succ(v, [&](int s, bool closing) {
            if (!closing) maxr = std::max(maxr, g.rank(s));
        });
    }
    return false;
}

void GraphAligner::unaligned(int p0, int m, GraphAln& out) {
    if (m <= 0) return;
    ++out.pieces_unaligned;
    out.unaligned_bp += m;
    for (int j = 0; j < m; ++j) {
        out.cols.push_back({-1, p0 + j});
        out.cls.push_back(-1);
    }
}

// True if the alignment ops of a banded DP on d pass through a cell on the edge of the band
// (offset lo[v] > 0 or hi[v] < m of its row), i.e. the band may have cut off a better path.
// Insertions are in the row of the last node consumed (none before the first node).
static bool touches_band_edge(const LocalDag& d, const std::vector<PoaOp>& ops, int m) {
    int c = 0, last = -1;
    for (const PoaOp& op : ops) {
        if (op.j >= 0) c = op.j + 1;
        if (op.v >= 0) last = op.v;
        if (last < 0) continue;
        const int lo = d.lo[(size_t)last], hi = d.hi[(size_t)last];
        if ((c == lo && lo > 0) || (c == hi && hi < m)) return true;
    }
    return false;
}

// Band widening (DESIGN_GRAPH.md, section 8): a banded piece is redone with the hull band when
// no path fits in its band, when the banded optimum touches a band edge, or when it scores
// below kWidenPoor * match per query base (the reviewers' case, a query indel inside a bubble
// with branches of different lengths, scored 0.46 per base banded and 0.77 with the hull); the
// hull alignment replaces the banded one only if it scores at least kWidenGain more, so that
// equal-score alignments (different tie-breaks) do not change the graph.
constexpr double kWidenPoor = 0.5;
constexpr int kWidenGain = 20;

// DP on dag_ (graph bases nodes_ per local index, see lbase below) and emission of the columns.
// widen: dag_ is banded and hlo_/hhi_ hold a wider band (see kWidenPoor).
void GraphAligner::run_dp(const PoaOpts& o, int p0, int m, GraphAln& out, bool widen) {
    const long long cells = PoaDP::cells(dag_, m);
    if (cells > o.max_dp_cells) {
        unaligned(p0, m, out);
        return;
    }
    int score = 0;
    const AlignOpts& s = o.align;
    out.dp_cells += cells;
    bool ok = dp_.align(dag_, frame_->data() + p0, m, s.match, s.mismatch, s.gap_open, s.gap_ext, score, ops_);
    if (widen && (!ok || score < kWidenPoor * s.match * m || touches_band_edge(dag_, ops_, m))) {
        dag_.lo.swap(hlo_);
        dag_.hi.swap(hhi_);
        const long long c2 = PoaDP::cells(dag_, m);
        if (c2 > cells && c2 <= o.max_dp_cells) {
            out.dp_cells += c2;
            int score2 = 0;
            if (dp_.align(dag_, frame_->data() + p0, m, s.match, s.mismatch, s.gap_open, s.gap_ext, score2, wops_) &&
                (!ok || score2 - score >= kWidenGain)) {
                ++out.pieces_widened;
                ok = true;
                score = score2;
                ops_.swap(wops_);
            }
        }
    }
    if (!ok) {
        unaligned(p0, m, out);
        return;
    }
    for (const PoaOp& op : ops_) {
        out.cols.push_back({op.v >= 0 ? nodes_[(size_t)op.v] : -1, op.j >= 0 ? p0 + op.j : -1});
        out.cls.push_back(0);
    }
}

// Band of local node v: query offsets consistent with the distances, +- pad, clipped to [0, m].
// The hull of the two ranges (+- pad) goes to hlo/hhi if given.
static inline void set_band(LocalDag& d, int v, int a0, int a1, int b0, int b1, int pad, int m,
                            std::vector<int>* hlo = nullptr, std::vector<int>* hhi = nullptr) {
    int lo = std::max(a0, b0), hi = std::min(a1, b1);
    const int ulo = std::min(a0, b0), uhi = std::max(a1, b1);
    if (lo > hi) {  // inconsistent (the query has an indel relative to every path): the hull
        lo = ulo;
        hi = uhi;
    }
    d.lo[(size_t)v] = std::max(0, lo - pad);
    d.hi[(size_t)v] = std::min(m, hi + pad);
    if (hlo) {
        (*hlo)[(size_t)v] = std::max(0, ulo - pad);
        (*hhi)[(size_t)v] = std::min(m, uhi + pad);
    }
}

// Query [p0, p0+m) between anchor bases b1 and b2 (global in both).
void GraphAligner::piece_between(const Graph& g, int b1, int b2, int p0, int m, const PoaOpts& o, GraphAln& out) {
    if (m == 0 && g.has_edge(b1, b2)) return;  // adjacent anchors
    ++out.pieces;
    if (!forward(g, b1, b2, true)) {  // cannot happen after the chain fix-up
        unaligned(p0, m, out);
        return;
    }
    const int E = epoch_;
    // backward: bases (forward-reachable) that reach b2; emin/emax = bases from v inclusive to
    // b2 exclusive
    for (size_t t = nodes_.size(); t-- > 0;) {
        const int v = nodes_[t];
        bool any = false;
        int mn = INT_MAX, mx = -1;
        g.for_succ(v, [&](int s, bool closing) {
            if (closing) return;
            if (s == b2) {
                any = true;
                mn = std::min(mn, 1);
                mx = std::max(mx, 1);
            } else if (fmark_[(size_t)s] == E && bmark_[(size_t)s] == E) {
                any = true;
                mn = std::min(mn, emin_[(size_t)s] + 1);
                mx = std::max(mx, emax_[(size_t)s] + 1);
            }
        });
        if (!any) continue;
        bmark_[(size_t)v] = E;
        emin_[(size_t)v] = mn;
        emax_[(size_t)v] = mx;
    }
    // keep the bases on paths b1 -> b2, in rank order
    size_t w = 0;
    for (size_t t = 0; t < nodes_.size(); ++t)
        if (bmark_[(size_t)nodes_[t]] == E) nodes_[w++] = nodes_[t];
    nodes_.resize(w);
    dag_.clear();
    for (size_t t = 0; t < nodes_.size(); ++t) {
        const int v = nodes_[t];
        local_[(size_t)v] = (int)t;
        dag_.add_node(g.base(v));
        g.for_pred(v, [&](int u, bool closing) {
            if (closing) return;
            if (u == b1) dag_.add_pred(SRC);
            else if (fmark_[(size_t)u] == E && bmark_[(size_t)u] == E) dag_.add_pred(local_[(size_t)u]);
        });
    }
    g.for_pred(b2, [&](int u, bool closing) {
        if (closing) return;
        if (u == b1) dag_.end_preds.push_back(SRC);
        else if (fmark_[(size_t)u] == E && bmark_[(size_t)u] == E) dag_.end_preds.push_back(local_[(size_t)u]);
    });
    const int n = dag_.size();
    const bool banded = (long long)n * (m + 1) > o.band_threshold;
    if (banded) {
        ++out.pieces_banded;
        dag_.lo.resize((size_t)n);
        dag_.hi.resize((size_t)n);
        hlo_.resize((size_t)n);
        hhi_.resize((size_t)n);
        for (int t = 0; t < n; ++t) {
            const int v = nodes_[(size_t)t];
            set_band(dag_, t, dmin_[(size_t)v], dmax_[(size_t)v], m - emax_[(size_t)v] + 1, m - emin_[(size_t)v] + 1,
                     o.band_pad, m, &hlo_, &hhi_);
        }
    }
    run_dp(o, p0, m, out, banded);
}

// Query [0, m) before anchor base b1: free start in the graph (bases reaching b1 within
// m + end_pad bases).
void GraphAligner::piece_head(const Graph& g, int b1, int m, const PoaOpts& o, GraphAln& out) {
    if (m <= 0) return;
    ++out.pieces;
    const int E = ++epoch_;
    const int budget = m + o.end_pad;
    bmark_[(size_t)b1] = E;
    emin_[(size_t)b1] = emax_[(size_t)b1] = 0;
    int minr = g.rank(b1);
    g.for_pred(b1, [&](int u, bool closing) {
        if (!closing) minr = std::min(minr, g.rank(u));
    });
    nodes_.clear();
    const std::vector<int>& ord = g.order();
    for (int r = g.rank(b1) - 1; r >= minr; --r) {
        const int v = ord[(size_t)r];
        bool any = false;
        int mn = INT_MAX, mx = -1;
        g.for_succ(v, [&](int s, bool closing) {
            if (closing || bmark_[(size_t)s] != E) return;
            any = true;
            mn = std::min(mn, emin_[(size_t)s] + 1);
            mx = std::max(mx, emax_[(size_t)s] + 1);
        });
        if (!any || mn > budget) continue;
        bmark_[(size_t)v] = E;
        emin_[(size_t)v] = mn;
        emax_[(size_t)v] = mx;
        nodes_.push_back(v);
        g.for_pred(v, [&](int u, bool closing) {
            if (!closing) minr = std::min(minr, g.rank(u));
        });
    }
    std::reverse(nodes_.begin(), nodes_.end());
    dag_.clear();
    dag_.free_start = true;
    for (size_t t = 0; t < nodes_.size(); ++t) {
        const int v = nodes_[t];
        local_[(size_t)v] = (int)t;
        dag_.add_node(g.base(v));
        g.for_pred(v, [&](int u, bool closing) {
            if (!closing && bmark_[(size_t)u] == E) dag_.add_pred(local_[(size_t)u]);
        });
    }
    dag_.end_preds.push_back(SRC);
    g.for_pred(b1, [&](int u, bool closing) {
        if (!closing && bmark_[(size_t)u] == E) dag_.end_preds.push_back(local_[(size_t)u]);
    });
    const int n = dag_.size();
    if ((long long)n * (m + 1) > o.band_threshold) {
        ++out.pieces_banded;
        dag_.lo.resize((size_t)n);
        dag_.hi.resize((size_t)n);
        for (int t = 0; t < n; ++t) {
            const int v = nodes_[(size_t)t];
            const int b0 = m - emax_[(size_t)v] + 1, b1x = m - emin_[(size_t)v] + 1;
            set_band(dag_, t, b0, b1x, b0, b1x, o.band_pad, m);
        }
    }
    run_dp(o, 0, m, out);
}

// Query [p0, p0+m) after anchor base b0: free end in the graph (bases reachable from b0 within
// m + end_pad bases).
void GraphAligner::piece_tail(const Graph& g, int b0, int p0, int m, const PoaOpts& o, GraphAln& out) {
    if (m <= 0) return;
    ++out.pieces;
    const int E = ++epoch_;
    const int budget = m + o.end_pad;
    fmark_[(size_t)b0] = E;
    dmin_[(size_t)b0] = dmax_[(size_t)b0] = 0;
    int maxr = g.rank(b0);
    g.for_succ(b0, [&](int s, bool closing) {
        if (!closing) maxr = std::max(maxr, g.rank(s));
    });
    nodes_.clear();
    const std::vector<int>& ord = g.order();
    for (int r = g.rank(b0) + 1; r <= maxr; ++r) {
        const int v = ord[(size_t)r];
        bool any = false;
        int mn = INT_MAX, mx = -1;
        g.for_pred(v, [&](int u, bool closing) {
            if (closing || fmark_[(size_t)u] != E) return;
            any = true;
            mn = std::min(mn, dmin_[(size_t)u] + 1);
            mx = std::max(mx, dmax_[(size_t)u] + 1);
        });
        if (!any || mn > budget) continue;
        fmark_[(size_t)v] = E;
        dmin_[(size_t)v] = mn;
        dmax_[(size_t)v] = mx;
        nodes_.push_back(v);
        g.for_succ(v, [&](int s, bool closing) {
            if (!closing) maxr = std::max(maxr, g.rank(s));
        });
    }
    dag_.clear();
    dag_.free_end = true;
    for (size_t t = 0; t < nodes_.size(); ++t) {
        const int v = nodes_[t];
        local_[(size_t)v] = (int)t;
        dag_.add_node(g.base(v));
        g.for_pred(v, [&](int u, bool closing) {
            if (closing) return;
            if (u == b0) dag_.add_pred(SRC);
            else if (fmark_[(size_t)u] == E) dag_.add_pred(local_[(size_t)u]);
        });
    }
    const int n = dag_.size();
    if ((long long)n * (m + 1) > o.band_threshold) {
        ++out.pieces_banded;
        dag_.lo.resize((size_t)n);
        dag_.hi.resize((size_t)n);
        for (int t = 0; t < n; ++t) {
            const int v = nodes_[(size_t)t];
            set_band(dag_, t, dmin_[(size_t)v], dmax_[(size_t)v], dmin_[(size_t)v], dmax_[(size_t)v], o.band_pad, m);
        }
    }
    run_dp(o, p0, m, out);
}

GraphAln GraphAligner::align(const Graph& g, const std::string& frame, const std::vector<GAnchor>& anchors,
                             const PoaOpts& o) {
    GraphAln out;
    frame_ = &frame;
    const int Lq = (int)frame.size();
    const int nb = g.n_bases();
    if (Lq == 0) return out;
    stamp_resize(nb);
    out.cols.reserve((size_t)Lq + Lq / 8);
    out.cls.reserve((size_t)Lq + Lq / 8);

    // ---- valid anchors, first one per frame position and per base, by frame position
    {
        const int E = ++epoch_;
        std::vector<char> pseen((size_t)Lq, 0);
        a_.clear();
        for (const GAnchor& x : anchors) {
            if (x.b < 0 || x.b >= nb || x.p < 0 || x.p >= Lq) continue;
            if (pseen[(size_t)x.p] || fmark_[(size_t)x.b] == E) continue;
            pseen[(size_t)x.p] = 1;
            fmark_[(size_t)x.b] = E;
            a_.push_back(x);
        }
        std::sort(a_.begin(), a_.end(), [](const GAnchor& x, const GAnchor& y) { return x.p < y.p; });
    }
    out.anchors_in = (int)a_.size();

    // ---- runs: consecutive frame positions on bases joined by a non-closing edge
    runs_.clear();
    for (int i = 0; i < (int)a_.size(); ++i) {
        if (i > 0 && a_[(size_t)i].p == a_[(size_t)i - 1].p + 1 && g.has_edge(a_[(size_t)i - 1].b, a_[(size_t)i].b))
            runs_.back().i1 = i;
        else runs_.push_back({i, i});
    }
    out.runs = (int)runs_.size();
    const int R = (int)runs_.size();
    auto rs = [&](int r) { return g.rank(a_[(size_t)runs_[(size_t)r].i0].b); };
    auto re = [&](int r) { return g.rank(a_[(size_t)runs_[(size_t)r].i1].b); };
    auto len = [&](int r) { return runs_[(size_t)r].i1 - runs_[(size_t)r].i0 + 1; };

    // ---- heaviest chain increasing in frame position (runs are disjoint and sorted) and in
    // rank: f(i) = len(i) + max f(j) over j < i with re(j) < rs(i); Fenwick prefix maximum over
    // the compressed end ranks; key = f << 32 | j (ties: the later run).
    std::vector<int> chain;
    if (R > 0) {
        std::vector<int> vals((size_t)R);
        for (int r = 0; r < R; ++r) vals[(size_t)r] = re(r);
        std::sort(vals.begin(), vals.end());
        vals.erase(std::unique(vals.begin(), vals.end()), vals.end());
        const int V = (int)vals.size();
        std::vector<long long> fen((size_t)V + 1, -1);
        std::vector<long long> f((size_t)R);
        std::vector<int> prev((size_t)R, -1);
        int besti = -1;
        for (int i = 0; i < R; ++i) {
            const int pos = (int)(std::lower_bound(vals.begin(), vals.end(), rs(i)) - vals.begin());  // vals < rs
            long long b = -1;
            for (int x = pos; x > 0; x -= x & -x) b = std::max(b, fen[(size_t)x]);
            f[(size_t)i] = len(i) + (b >= 0 ? (b >> 32) : 0);
            prev[(size_t)i] = b >= 0 ? (int)(b & 0xffffffffLL) : -1;
            const long long key = (f[(size_t)i] << 32) | (long long)i;
            const int at = (int)(std::lower_bound(vals.begin(), vals.end(), re(i)) - vals.begin()) + 1;
            for (int x = at; x <= V; x += x & -x) fen[(size_t)x] = std::max(fen[(size_t)x], key);
            if (besti < 0 || f[(size_t)i] > f[(size_t)besti]) besti = i;
        }
        for (int i = besti; i >= 0; i = prev[(size_t)i]) chain.push_back(i);
        std::reverse(chain.begin(), chain.end());
    }
    // ---- consecutive runs must be connected (rank order does not imply a path): otherwise
    // drop the shorter run of the two and try again
    std::vector<int> acc;
    for (int r : chain) {
        bool keep = true;
        while (!acc.empty()) {
            const int pr = acc.back();
            if (forward(g, a_[(size_t)runs_[(size_t)pr].i1].b, a_[(size_t)runs_[(size_t)r].i0].b, false)) break;
            if (len(pr) < len(r)) acc.pop_back();
            else {
                keep = false;
                break;
            }
        }
        if (keep) acc.push_back(r);
    }
    out.runs_chained = (int)acc.size();
    // trim the ends of the runs (the DP then chooses among the branches next to a variant
    // instead of following the relative's route up to it); at least the middle base is kept
    if (o.anchor_trim > 0)
        for (int r : acc) {
            Run& ru = runs_[(size_t)r];
            const int l = ru.i1 - ru.i0 + 1;
            if (l > 2 * o.anchor_trim) {
                ru.i0 += o.anchor_trim;
                ru.i1 -= o.anchor_trim;
            } else {
                ru.i0 = ru.i1 = ru.i0 + (l - 1) / 2;
            }
        }

    // ---- columns
    if (acc.empty()) {
        unaligned(0, Lq, out);
    } else {
        const GAnchor first = a_[(size_t)runs_[(size_t)acc.front()].i0];
        piece_head(g, first.b, first.p, o, out);
        for (size_t t = 0; t < acc.size(); ++t) {
            const Run& ru = runs_[(size_t)acc[t]];
            out.anchors_chained += ru.i1 - ru.i0 + 1;
            for (int i = ru.i0; i <= ru.i1; ++i) {
                out.cols.push_back({a_[(size_t)i].b, a_[(size_t)i].p});
                out.cls.push_back(0);
            }
            const GAnchor last = a_[(size_t)ru.i1];
            if (t + 1 < acc.size()) {
                const GAnchor nx = a_[(size_t)runs_[(size_t)acc[t + 1]].i0];
                piece_between(g, last.b, nx.b, last.p + 1, nx.p - last.p - 1, o, out);
            } else {
                piece_tail(g, last.b, last.p + 1, Lq - 1 - last.p, o, out);
            }
        }
    }

    // ---- classes, clean-up, statistics
    const size_t nc = out.cols.size();
    for (size_t i = 0; i < nc; ++i) {
        if (out.cls[i] < 0) continue;
        const GCol& c = out.cols[i];
        if (c.b >= 0 && c.q >= 0) {
            const char x = g.base(c.b);
            out.cls[i] = (x == frame[(size_t)c.q] && x != 'N') ? 0 : 1;
        } else {
            const GCol& pc = out.cols[(i + nc - 1) % nc];
            const bool ext = (c.b == -1 && pc.b == -1) || (c.q == -1 && pc.q == -1);
            out.cls[i] = ext ? 3 : 2;
        }
    }
    if (o.clean) {
        clean_circular(out.cls, o.align, out.lab);
    } else {
        out.lab.assign(nc, 0);
        for (size_t i = 0; i < nc; ++i) out.lab[i] = out.cls[i] >= 0;
    }
    for (size_t i = 0; i < nc; ++i) {
        if (!out.lab[i]) continue;
        const GCol& c = out.cols[i];
        if (c.b >= 0 && c.q >= 0) {
            if (out.cls[i] == 0) ++out.matches;
            else ++out.mismatches;
            ++out.aligned;
        } else if (c.b >= 0) ++out.del;
        else ++out.ins;
    }
    const long long tot = out.matches + out.mismatches + out.ins + out.del;
    out.identity = tot > 0 ? (double)out.matches / (double)tot : 0.0;
    out.aligned_frac = (double)out.aligned / (double)Lq;
    return out;
}

GraphAln Graph::align(const std::string& frame, const std::vector<GAnchor>& anchors, const PoaOpts& opts) const {
    static thread_local GraphAligner ws;
    return ws.align(*this, frame, anchors, opts);
}

}  // namespace pandia
