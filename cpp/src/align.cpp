// Circular pairwise aligner (replaces vg giraffe). See DESIGN.md, "Circular pairwise aligner",
// and align.hpp for the parameters.
//
// align_circular(ref, query):
//   1. seeds    k-mers unique in ref and unique in the query strand -> anchors (r, q). Diagonal
//               voting exactly as kmers.frame_offset gives the strand and the rough rotation q0
//               (first k in opts.ks whose winning bin has >= min_votes votes).
//   2. rotate   the oriented query is rotated by q0 so that it is roughly collinear with ref
//               from position 0. Anchors of the smaller seed sizes in opts.chain_ks are added.
//   3. chain    anchors on one diagonal that overlap are merged into exact-match segments; the
//               best collinear chain of segments is found by DP (minimap2-like gap cost, with
//               the linear part capped so that long indels are affordable).
//   4. fill     every gap between consecutive chain segments, and the circular junction gap
//               (last segment -> end of both sequences -> start -> first segment), is aligned
//               globally with an affine-gap (Gotoh) DP. Large gaps are first re-seeded with
//               k-mers unique within the gap (gap_ks), chained from corner to corner and filled
//               recursively; what remains large is aligned with a banded DP.
//   5. clean-up two-state segmentation (homologous / chance alignment) of the columns of the
//               circular alignment; chance-alignment stretches are unmapped (see below).
//   6. output   qmap / qmatch in ORIENTED, UNROTATED query coordinates and statistics.
//
// Clean-up (replaces DESIGN.md step 5, windows of 64 columns at identity 0.5, which cannot
// work: a global alignment of two UNRELATED sequences has an identity over all columns of
// ~0.5 and its aligned pairs are ~56-60% identical, as for homologs at ~0.35-0.4
// substitutions per site; what distinguishes it is the much higher frequency of short gaps).
// Each column is classified as match / mismatch / gap opening / gap extension. A "chance"
// model R gives the class frequencies observed when aligning random sequences with the same
// scores; a "homolog" model H those observed when aligning a random sequence with a
// descendant at clean_floor_sub (0.3) substitutions per site (plus indels). Both are
// calibrated by simulation once per scoring scheme and cached. A Viterbi pass over the two
// states, with per-column log-odds log(H/R) and a switch penalty (clean_switch, nats), labels
// every column; columns labelled chance are unmapped. For a close pair the pass is repeated
// with a stricter H (substitution rate clean_adapt x the one observed, so a homologous
// stretch evolving twice as fast as the genome average is still kept), so that short chance
// stretches (e.g. a 200 bp inverted segment) are recognized too. This removes a partially
// inverted segment (forced into the alignment by the gap fill) or an unrelated control
// region, and keeps divergent but homologous regions. Statistics (identity, ins, del) count
// the homologous columns only.
#include "align.hpp"
#include "rng.hpp"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <mutex>
#include <random>
#include <tuple>
#include <utility>

namespace pandia {
namespace {

constexpr uint64_t BAD = 0xFFFFFFFFFFFFFFFFULL;
constexpr int NEG_INF = std::numeric_limits<int>::min() / 4;

// ---------------------------------------------------------------------------------------------
// Sequence helpers (inputs are working sequences: ACGT and N only).

struct BaseLut {
    uint8_t v[256];
    BaseLut() {
        for (int i = 0; i < 256; ++i) v[i] = 4;
        v['A'] = 0;
        v['C'] = 1;
        v['G'] = 2;
        v['T'] = 3;
    }
};
const BaseLut kLut;
inline int base_code(char c) { return kLut.v[(unsigned char)c]; }

std::string revcomp_acgtn(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        const char c = s[s.size() - 1 - i];
        r[i] = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
    }
    return r;
}

std::string rotate_str(const std::string& s, long long start) {
    if (s.empty()) return s;
    const long long L = (long long)s.size();
    const long long st = ((start % L) + L) % L;
    return s.substr(st) + s.substr(0, st);
}

// 2-bit codes of the k-mer starting at every position of the sequence, forward and reverse
// complement (as kmers.kmer_codes_positions when circular); BAD where the k-mer contains N
// or, for a linear sequence, runs past the end.
void kmer_codes(const std::string& s, int k, bool circular, std::vector<uint64_t>& fwd,
                std::vector<uint64_t>* rev = nullptr) {
    const int L = (int)s.size();
    fwd.assign(L, BAD);
    if (rev) rev->assign(L, BAD);
    if (L < k) return;
    const uint64_t mask = (1ULL << (2 * k)) - 1;  // k <= 31
    const int shift = 2 * (k - 1);
    uint64_t code = 0, rc = 0;
    int valid = 0;  // consecutive valid bases ending at the current one
    const int end = circular ? L + k - 1 : L;
    for (int i = 0, idx = 0; i < end; ++i, ++idx) {
        if (idx == L) idx = 0;  // circular: the first k-1 bases again
        const int b = base_code(s[idx]);
        if (b > 3) {
            valid = 0;
            code = rc = 0;
            continue;
        }
        code = ((code << 2) | (uint64_t)b) & mask;
        rc = (rc >> 2) | ((uint64_t)(3 - b) << shift);
        const int start = i - k + 1;
        if (++valid >= k && start >= 0) {
            fwd[start] = code;
            if (rev) (*rev)[start] = rc;
        }
    }
}

inline uint64_t mix64(uint64_t x) {
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

// k-mer code -> position of its only occurrence (-1 if it occurs more than once); open
// addressing with linear probing.
class UniqueIndex {
public:
    explicit UniqueIndex(const std::vector<uint64_t>& codes) {
        size_t cap = 16;
        while (cap < 2 * codes.size()) cap <<= 1;
        mask_ = cap - 1;
        slots_.assign(cap, Slot{BAD, -1});
        for (int i = 0; i < (int)codes.size(); ++i) {
            const uint64_t c = codes[i];
            if (c == BAD) continue;
            size_t h = mix64(c) & mask_;
            while (slots_[h].key != BAD && slots_[h].key != c) h = (h + 1) & mask_;
            if (slots_[h].key == BAD) slots_[h] = Slot{c, i};
            else slots_[h].pos = -1;  // repeated
        }
    }
    // position of the only occurrence; -1 if repeated, -2 if absent
    int find(uint64_t code) const {
        size_t h = mix64(code) & mask_;
        while (slots_[h].key != BAD) {
            if (slots_[h].key == code) return slots_[h].pos;
            h = (h + 1) & mask_;
        }
        return -2;
    }

private:
    struct Slot {
        uint64_t key;
        int pos;
    };
    size_t mask_ = 0;
    std::vector<Slot> slots_;
};

struct Anchor {
    int r, q, len;  // exact k-mer match ref [r, r+len) ~ query [q, q+len)
};

// Anchors = k-mers unique in ref and unique in the query strand, in query order: `plus` for
// q, and (if minus != nullptr) `minus` for revcomp(q), whose k-mer at position p' is the
// reverse complement of the k-mer of q at p = (Lq - p' - k) mod Lq.
void find_anchors(const UniqueIndex& ridx, const std::string& q, int k, bool circular, std::vector<Anchor>& plus,
                  std::vector<Anchor>* minus = nullptr) {
    std::vector<uint64_t> fwd, rev;
    kmer_codes(q, k, circular, fwd, minus ? &rev : nullptr);
    const UniqueIndex qidx(fwd);
    const int Lq = (int)q.size();
    std::vector<char> uq(Lq, 0);  // k-mer at p unique in q
    plus.clear();
    for (int p = 0; p < Lq; ++p) {
        if (fwd[p] == BAD || qidx.find(fwd[p]) != p) continue;
        uq[p] = 1;
        const int r = ridx.find(fwd[p]);
        if (r >= 0) plus.push_back({r, p, k});
    }
    if (!minus) return;
    minus->clear();
    for (int pp = 0; pp < Lq; ++pp) {
        const int p = ((Lq - pp - k) % Lq + Lq) % Lq;
        if (!uq[p]) continue;
        const int r = ridx.find(rev[p]);
        if (r >= 0) minus->push_back({r, pp, k});
    }
}

struct Vote {
    int votes = 0;
    long long q0 = 0;
};

// Diagonal voting as kmers.frame_offset (anchors in query order): each anchor is projected
// onto the nearer copy of the ref origin, binned (bin_bp), +-1 bin smoothing, first maximum
// wins; q0 = projected origin of the anchor of the winning bins closest to ref 0.
Vote vote_diagonal(const std::vector<Anchor>& anchors, int Lr, int Lq, int bin_bp) {
    Vote v;
    if (anchors.empty()) return v;
    const long long nb = std::max(1, Lq / bin_bp);
    std::vector<long long> diag(anchors.size()), dist0(anchors.size()), bin(anchors.size());
    std::vector<int> hist(nb, 0);
    for (size_t i = 0; i < anchors.size(); ++i) {
        const long long r = anchors[i].r, q = anchors[i].q;
        const bool back = r <= Lr / 2;
        long long d = back ? (q - r) : (q + (Lr - r));
        d = ((d % Lq) + Lq) % Lq;
        diag[i] = d;
        dist0[i] = back ? r : Lr - r;
        bin[i] = d * nb / Lq;
        ++hist[bin[i]];
    }
    std::vector<int> sm(hist);
    if (nb >= 3)
        for (long long b = 0; b < nb; ++b) sm[b] = hist[b] + hist[(b + nb - 1) % nb] + hist[(b + 1) % nb];
    long long best = 0;
    for (long long b = 1; b < nb; ++b)
        if (sm[b] > sm[best]) best = b;
    v.votes = sm[best];
    long long bestd = -1;
    for (size_t i = 0; i < anchors.size(); ++i) {
        const long long b = bin[i];
        const bool sel = (b == best) || (b == (best + nb - 1) % nb) || (b == (best + 1) % nb);
        if (sel && (bestd < 0 || dist0[i] < bestd)) {
            bestd = dist0[i];
            v.q0 = diag[i];
        }
    }
    return v;
}

// ---------------------------------------------------------------------------------------------
// Chaining.

struct Seg {
    int r, q, len;  // exact-match run: ref [r, r+len) ~ rotated query [q, q+len)
};

// Merge anchors (rotated coordinates) lying on one diagonal that overlap or touch into
// segments, clipped to the linear rectangle [0, Lr) x [0, Lq); sorted by (r, q).
std::vector<Seg> merge_anchors(std::vector<Anchor>& a, int Lr, int Lq) {
    // sort by (diagonal, r) through one 64-bit key (diagonal + 2^31 in the high half)
    std::vector<std::pair<uint64_t, int>> key(a.size());
    for (size_t i = 0; i < a.size(); ++i)
        key[i] = {((uint64_t)(uint32_t)(a[i].q - a[i].r + 0x40000000) << 32) | (uint32_t)a[i].r, (int)i};
    std::sort(key.begin(), key.end());
    {
        std::vector<Anchor> sorted(a.size());
        for (size_t i = 0; i < a.size(); ++i) sorted[i] = a[key[i].second];
        a.swap(sorted);
    }
    std::vector<Seg> segs;
    for (size_t i = 0; i < a.size();) {
        const int d = a[i].q - a[i].r;
        const int r0 = a[i].r;
        int r1 = a[i].r + a[i].len;
        size_t j = i + 1;
        while (j < a.size() && a[j].q - a[j].r == d && a[j].r <= r1) {
            r1 = std::max(r1, a[j].r + a[j].len);
            ++j;
        }
        const int q0 = r0 + d;
        const int len = std::min(std::min(r1, Lr) - r0, Lq - q0);
        if (len > 0) segs.push_back({r0, q0, len});
        i = j;
    }
    std::sort(segs.begin(), segs.end(),
              [](const Seg& x, const Seg& y) { return x.r != y.r ? x.r < y.r : x.q < y.q; });
    return segs;
}

// Chaining cost of a change of diagonal by g bases (an indel of g bases): minimap2's
// chain_gap_scale*k*g + 0.5*log2(g), with the linear part capped at chain_gap_cap so that a
// long indel (e.g. a duplicated control region) costs about as much as a medium one.
inline double gap_cost(int g, int k, const AlignOpts& o) {
    if (g <= 0) return 0.0;
    return std::min(o.chain_gap_scale * k * g, o.chain_gap_cap) + 0.5 * std::log2((double)g);
}

// Best collinear chain (minimap2-style DP over segments sorted by ref start). Score of a link
// j -> i: bases of i not overlapping j minus gap_cost(difference of diagonals). With
// `corners`, the chain must start at (0, 0) and end at (n, m) (gap fill): the first and last
// links are charged too, and an empty chain is returned if no chain beats the direct link.
// Returns the chain in order, overlaps trimmed.
std::vector<Seg> best_chain(const std::vector<Seg>& s, int k, const AlignOpts& o, bool corners = false, int n = 0,
                            int m = 0) {
    const int ns = (int)s.size();
    std::vector<double> f(ns);
    std::vector<int> prev(ns, -1);
    int besti = -1;
    double best = 0;
    for (int i = 0; i < ns; ++i) {
        f[i] = s[i].len - (corners ? gap_cost(std::abs(s[i].q - s[i].r), k, o) : 0.0);
        const int ri1 = s[i].r + s[i].len, qi1 = s[i].q + s[i].len;
        for (int j = i - 1; j >= 0 && j >= i - o.lookback; --j) {
            const int rj1 = s[j].r + s[j].len, qj1 = s[j].q + s[j].len;
            if (!(s[j].r < s[i].r && s[j].q < s[i].q && rj1 < ri1 && qj1 < qi1)) continue;
            const int dr = s[i].r - rj1, dq = s[i].q - qj1;
            if (dr > o.max_gap || dq > o.max_gap) continue;
            const int ov = std::max(0, -std::min(dr, dq));
            const int g = std::abs((s[i].q - s[i].r) - (s[j].q - s[j].r));
            const double sc = f[j] + (s[i].len - ov) - gap_cost(g, k, o);
            if (sc > f[i]) {
                f[i] = sc;
                prev[i] = j;
            }
        }
        const double tot = f[i] - (corners ? gap_cost(std::abs((m - n) - (s[i].q - s[i].r)), k, o) : 0.0);
        if (besti < 0 || tot > best) {
            besti = i;
            best = tot;
        }
    }
    std::vector<Seg> chain;
    if (besti < 0 || (corners && best <= -gap_cost(std::abs(m - n), k, o))) return chain;
    for (int i = besti; i >= 0; i = prev[i]) chain.push_back(s[i]);
    std::reverse(chain.begin(), chain.end());
    // trim overlaps (the chaining constraints guarantee a positive remaining length)
    for (size_t i = 1; i < chain.size(); ++i) {
        const Seg& p = chain[i - 1];
        Seg& c = chain[i];
        const int ov = std::max({0, p.r + p.len - c.r, p.q + p.len - c.q});
        c.r += ov;
        c.q += ov;
        c.len -= ov;
    }
    return chain;
}

// ---------------------------------------------------------------------------------------------
// Global affine-gap alignment (Gotoh), banded on the diagonals d = j - i in [dlo, dhi]
// (dlo = -n, dhi = m: full rectangle). a = ref piece (rows i), b = query piece (columns j).
// ops: 'M' (ref and query base), 'I' (query base only), 'D' (ref base only), in order.
// A gap of length L scores gap_open + L * gap_ext; N mismatches everything.
//
// The H and F rows are kept in band coordinates kk = j - i - dlo: the diagonal predecessor of
// (i, kk) is (i-1, kk), the vertical one (i-1, kk+1), the horizontal one (i, kk-1); each row
// carries one sentinel cell on each side (array index kk + 1). The traceback matrix stores
// only the cells inside both the band and the rectangle, row by row (one byte per cell:
// bits 0-1 = source of H (0 diagonal, 1 E, 2 F), bit 2 = E extended, bit 3 = F extended).
// The inner loop is branch-free (conditional moves). ~10 ns/cell on the test machine.
class Gotoh {
public:
    bool align(const char* a, int n, const char* b, int m, long long dlo, long long dhi, const AlignOpts& o,
               std::string& ops) {
        ops.clear();
        if (n == 0 || m == 0) {
            ops.assign(n == 0 ? m : n, n == 0 ? 'I' : 'D');
            return true;
        }
        dlo = std::max<long long>(dlo, -n);
        dhi = std::min<long long>(dhi, m);
        if (dlo > 0 || dhi < 0 || dlo > m - n || dhi < m - n) return false;  // band must hold (0,0), (n,m)
        const int W = (int)(dhi - dlo + 1);
        // traceback storage: only the cells inside the band and the rectangle, row by row
        row_start_.resize(n + 2);
        row_start_[0] = 0;
        for (int i = 0; i <= n; ++i) {
            const long long jlo = std::max<long long>(0, i + dlo), jhi = std::min<long long>(m, i + dhi);
            row_start_[i + 1] = row_start_[i] + (size_t)(jhi - jlo + 1);
        }
        tb_.resize(row_start_[n + 1]);
        Hp_.assign(W + 2, NEG_INF);
        Fp_.assign(W + 2, NEG_INF);
        Hc_.assign(W + 2, NEG_INF);
        Fc_.assign(W + 2, NEG_INF);
        const int ge = o.gap_ext, goe = o.gap_open + o.gap_ext, ma = o.match, mi = o.mismatch;
        {  // row 0: leading insertion
            const int jhi = (int)std::min<long long>(m, dhi);
            for (int j = 0; j <= jhi; ++j) {
                const int kk = (int)(j - dlo);
                Hp_[kk + 1] = j == 0 ? 0 : o.gap_open + ge * j;
                tb_[j] = j == 0 ? 0 : (uint8_t)(1 | (j > 1 ? 4 : 0));
            }
        }
        for (int i = 1; i <= n; ++i) {
            const int jlo = (int)std::max<long long>(0, i + dlo), jhi = (int)std::min<long long>(m, i + dhi);
            const int off = (int)(i + dlo);  // kk = j - off
            uint8_t* t = &tb_[row_start_[i]];  // t[j - jlo]: cell (i, j)
            int* hc = &Hc_[1];
            int* fc = &Fc_[1];
            const int* hp = &Hp_[1];
            const int* fp = &Fp_[1];
            const char ai = a[i - 1];
            const bool ai_ok = ai != 'N';
            int e = NEG_INF, hleft = NEG_INF;
            // Branch-free inner loop (conditional moves): the maxima are unpredictable.
            for (int j = jlo; j <= jhi; ++j) {
                const int kk = j - off;
                const int fo = hp[kk + 1] + goe, fe = fp[kk + 1] + ge;  // vertical: ref base vs gap
                const int fext = fe > fo;
                const int f = fext ? fe : fo;
                const int eo = hleft + goe, ee = e + ge;  // horizontal: query base vs gap
                const int eext = ee > eo;
                e = eext ? ee : eo;
                // diagonal; j = 0 has no diagonal predecessor (b[-1] is not read)
                const bool same = j > 0 && ai_ok && b[j > 0 ? j - 1 : 0] == ai;
                int h = hp[kk] + (same ? ma : mi);
                int src = 0;
                src = e > h ? 1 : src;
                h = e > h ? e : h;
                src = f > h ? 2 : src;
                h = f > h ? f : h;
                hc[kk] = h;
                fc[kk] = f;
                hleft = h;
                t[j - jlo] = (uint8_t)(src | (eext << 2) | (fext << 3));
            }
            // Sentinels read by the next row: its window starts at most one cell to the left
            // (diagonal read at jlo - off - 1) and its vertical reads end at most one cell to
            // the right of this window.
            hc[jlo - off - 1] = NEG_INF;
            hc[jhi - off + 1] = NEG_INF;
            fc[jhi - off + 1] = NEG_INF;
            std::swap(Hp_, Hc_);
            std::swap(Fp_, Fc_);
        }
        // traceback from (n, m) in state H
        std::string rev;
        rev.reserve(n + m);
        int i = n, j = m, state = 0;  // 0 = H, 1 = E, 2 = F
        while (i > 0 || j > 0) {
            if (i == 0) {
                rev.push_back('I');
                --j;
                continue;
            }
            if (j == 0) {
                rev.push_back('D');
                --i;
                continue;
            }
            const uint8_t t = tb_[row_start_[i] + (size_t)(j - std::max<long long>(0, i + dlo))];
            if (state == 0) {
                const int src = t & 3;
                if (src == 0) {
                    rev.push_back('M');
                    --i;
                    --j;
                    continue;
                }
                state = src;
            }
            if (state == 1) {
                rev.push_back('I');
                state = (t & 4) ? 1 : 0;
                --j;
            } else {
                rev.push_back('D');
                state = (t & 8) ? 2 : 0;
                --i;
            }
        }
        ops.assign(rev.rbegin(), rev.rend());
        return true;
    }

private:
    std::vector<uint8_t> tb_;
    std::vector<size_t> row_start_;
    std::vector<int> Hp_, Fp_, Hc_, Fc_;
};

// Column of the circular alignment (rotated query coordinates).
struct Col {
    int r;  // ref position, -1 for an insertion (query base only)
    int q;  // rotated query position, -1 for a deletion (ref base only)
};
constexpr int BREAK = -2;  // Col{BREAK, BREAK}: a region left unaligned

// Align ref piece [r0, r0+n) (circular) with rotated query piece [q0, q0+m) (circular) and
// append the columns. A gap with more than band_threshold cells is first re-seeded: k-mers
// of size gap_ks[depth] unique within the two pieces are chained (from corner to corner) and
// the sub-gaps are filled recursively (depth < gap_depth); without a chain it is aligned
// with a banded DP, or left unaligned (a BREAK column) above max_dp_cells.
void fill_gap(Gotoh& dp, const std::string& ref, const std::string& qrot, int r0, int n, int q0, int m,
              const AlignOpts& o, int depth, std::vector<Col>& cols) {
    const int Lr = (int)ref.size(), Lq = (int)qrot.size();
    if (n == 0 && m == 0) return;
    std::string a(n, 'N'), b(m, 'N');
    for (int i = 0; i < n; ++i) a[i] = ref[(r0 + i) % Lr];
    for (int j = 0; j < m; ++j) b[j] = qrot[(q0 + j) % Lq];
    const bool big = (long long)n * m > o.band_threshold;
    if (big && depth < o.gap_depth && !o.gap_ks.empty()) {
        const int k = o.gap_ks[std::min<size_t>(depth, o.gap_ks.size() - 1)];
        if (k >= 1 && k <= 31 && n >= k && m >= k) {
            std::vector<uint64_t> codes;
            kmer_codes(a, k, false, codes);
            const UniqueIndex aidx(codes);
            std::vector<Anchor> anchors;
            find_anchors(aidx, b, k, false, anchors);
            const std::vector<Seg> chain = best_chain(merge_anchors(anchors, n, m), k, o, true, n, m);
            if (!chain.empty()) {
                int pr = 0, pq = 0;
                for (const Seg& sg : chain) {
                    fill_gap(dp, ref, qrot, (r0 + pr) % Lr, sg.r - pr, (q0 + pq) % Lq, sg.q - pq, o, depth + 1, cols);
                    for (int t = 0; t < sg.len; ++t) cols.push_back({(r0 + sg.r + t) % Lr, (q0 + sg.q + t) % Lq});
                    pr = sg.r + sg.len;
                    pq = sg.q + sg.len;
                }
                fill_gap(dp, ref, qrot, (r0 + pr) % Lr, n - pr, (q0 + pq) % Lq, m - pq, o, depth + 1, cols);
                return;
            }
        }
    }
    long long dlo = -n, dhi = m;
    if (big) {
        dlo = std::min(0, m - n) - o.band_pad;
        dhi = std::max(0, m - n) + o.band_pad;
        if ((long long)(n + 1) * (dhi - dlo + 1) > o.max_dp_cells) {
            cols.push_back({BREAK, BREAK});
            return;
        }
    }
    std::string ops;
    if (!dp.align(a.data(), n, b.data(), m, dlo, dhi, o, ops)) {
        cols.push_back({BREAK, BREAK});
        return;
    }
    int i = 0, j = 0;
    for (char op : ops) {
        if (op == 'M') cols.push_back({(r0 + i++) % Lr, (q0 + j++) % Lq});
        else if (op == 'I') cols.push_back({-1, (q0 + j++) % Lq});
        else cols.push_back({(r0 + i++) % Lr, -1});
    }
}

// ---------------------------------------------------------------------------------------------
// Clean-up. Column classes: 0 match, 1 mismatch, 2 gap opening, 3 gap extension.

using ClassFreq = std::array<double, 4>;

// Class frequencies of global alignments with the given scores of uniform random sequences
// (4 x 1500 bp; 2 x 1000 bp for homologs): unrelated (sub < 0) or homologous (descendant with `sub` substitutions per site
// and indels at 0.1 * sub per site, geometric lengths of mean 3, as in tests/test_align.cpp).
// Computed once per (scores, sub) (deterministic, ~10-50 ms) and cached; thread-safe.
ClassFreq calibrated_model(const AlignOpts& o, double sub) {
    static std::mutex mu;
    static std::map<std::tuple<int, int, int, int, double>, ClassFreq> cache;
    const auto key = std::make_tuple(o.match, o.mismatch, o.gap_open, o.gap_ext, sub);
    {
        std::lock_guard<std::mutex> lock(mu);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
    }
    // computed outside the lock (deterministic: concurrent computations give the same model)
    std::mt19937_64 rng(12345);
    pandia::uniform_int_distribution<int> base(0, 3);
    pandia::uniform_real_distribution<double> U(0, 1);
    pandia::geometric_distribution<int> geo(1.0 / 3.0);
    const char* B = "ACGT";
    ClassFreq cnt{1, 1, 1, 1};
    Gotoh dp;
    std::string ops;
    const int reps = sub < 0 ? 4 : 2, len = sub < 0 ? 1500 : 1000;
    for (int rep = 0; rep < reps; ++rep) {
        std::string x(len, 'A'), y;
        for (char& c : x) c = B[base(rng)];
        if (sub < 0) {
            y.resize(len);
            for (char& c : y) c = B[base(rng)];
        } else {
            for (int i = 0; i < (int)x.size(); ++i) {
                if (U(rng) < 0.1 * sub) {
                    const int ilen = 1 + geo(rng);
                    if (U(rng) < 0.5) {
                        for (int t = 0; t < ilen; ++t) y.push_back(B[base(rng)]);
                    } else {
                        i += ilen - 1;
                        continue;
                    }
                }
                char c = x[i];
                if (U(rng) < sub) {
                    char d;
                    do d = B[base(rng)];
                    while (d == c);
                    c = d;
                }
                y.push_back(c);
            }
        }
        dp.align(x.data(), (int)x.size(), y.data(), (int)y.size(), -(long long)x.size(), (long long)y.size(), o, ops);
        int i = 0, j = 0;
        char prev = 0;
        for (char op : ops) {
            if (op == 'M') {
                cnt[x[i] == y[j] ? 0 : 1] += 1;
                ++i;
                ++j;
            } else {
                cnt[op == prev ? 3 : 2] += 1;
                if (op == 'I') ++j;
                else ++i;
            }
            prev = op;
        }
    }
    const double tot = cnt[0] + cnt[1] + cnt[2] + cnt[3];
    for (double& c : cnt) c /= tot;
    std::lock_guard<std::mutex> lock(mu);
    cache.emplace(key, cnt);
    return cnt;
}

// Log-odds homolog / chance per column class, bounded so that a match is never evidence
// against homology and a mismatch or a gap never evidence for it (without these bounds, an
// estimated model can drift to "homolog = long gaps" when most of the alignment is chance).
ClassFreq log_odds(const ClassFreq& h, const ClassFreq& r) {
    ClassFreq llr;
    for (int c = 0; c < 4; ++c) llr[c] = std::log(h[c] / r[c]);
    llr[0] = std::max(llr[0], 0.0);
    for (int c = 1; c < 4; ++c) llr[c] = std::min(llr[c], 0.0);
    return llr;
}

// Two-state Viterbi segmentation: state 1 (homologous) emits llr[class], state 0 (chance)
// emits 0; a switch costs `sw`; free start and end. BREAK columns (class -1) force state 0.
// Ties prefer staying, then state 0.
void viterbi_labels(const std::vector<signed char>& cls, const ClassFreq& llr, double sw, std::vector<char>& lab) {
    const size_t n = cls.size();
    std::vector<uint8_t> from(n);  // bit s set: the best predecessor of state s is state 1
    const double NEG = -1e300;
    double v0 = 0, v1 = 0;
    for (size_t i = 0; i < n; ++i) {
        const int c = cls[i];
        uint8_t fb = 0;
        double n0 = v0;
        if (v1 - sw > n0) {
            n0 = v1 - sw;
            fb |= 1;
        }
        double n1 = v0 - sw;
        if (v1 >= n1) {
            n1 = v1;
            fb |= 2;
        }
        n1 = c < 0 ? NEG : n1 + llr[c];
        v0 = n0;
        v1 = n1;
        from[i] = fb;
    }
    lab.assign(n, 0);
    int st = v1 > v0 ? 1 : 0;
    for (size_t i = n; i-- > 0;) {
        lab[i] = (char)st;
        st = (from[i] >> st) & 1;
    }
}

// Labels (1 = homologous) of the columns of class `cls` (see the header comment).
void segment_columns(const std::vector<signed char>& cls, const AlignOpts& o, std::vector<char>& lab) {
    const ClassFreq R = calibrated_model(o, -1.0);
    viterbi_labels(cls, log_odds(calibrated_model(o, o.clean_floor_sub), R), o.clean_switch, lab);
    if (o.clean_adapt <= 0) return;
    // Adaptive homolog model: a pair with few substitutions gets a stricter model (substitution
    // rate max(clean_adapt * observed + 0.02, clean_adapt_floor), rounded up to 0.01), so that
    // SHORT chance stretches (a 100-300 bp inversion, the chance alignment around an insertion)
    // are recognized; never more lenient than clean_floor_sub.
    // The strict model is only trusted for short stretches: a run of columns that the lenient
    // pass called homologous and the strict pass calls chance is dropped only if it is shorter
    // than clean_adapt_max_run columns. A longer one is a genuinely fast-evolving homologous
    // region (a control region evolves 5-10x faster than the genome average; at 1% background
    // divergence the strict model, 0.04 without the floor, dropped 75% of a 1-kb region at 0.25
    // subst./site and 96% at 0.30), and chance stretches that long are already recognized by the
    // lenient pass (simulated inversions of 400 bp to 2 kb: <= 0.5% of their bases mapped).
    long long mm = 0, mt = 0;
    for (size_t i = 0; i < cls.size(); ++i)
        if (lab[i] && (cls[i] == 0 || cls[i] == 1)) {
            ++mt;
            mm += cls[i] == 1;
        }
    if (mt < 100) return;
    const double want = std::max(o.clean_adapt * (double)mm / (double)mt + 0.02, o.clean_adapt_floor);
    const double sub = std::ceil(want * 100.0 - 1e-9) / 100.0;
    if (sub >= o.clean_floor_sub - 1e-9) return;
    const std::vector<char> lenient = lab;
    viterbi_labels(cls, log_odds(calibrated_model(o, sub), R), o.clean_switch, lab);
    const size_t n = lab.size();
    for (size_t i = 0; i < n;) {
        if (!(lenient[i] && !lab[i])) {
            ++i;
            continue;
        }
        size_t j = i;
        while (j < n && lenient[j] && !lab[j]) ++j;
        if ((long long)(j - i) >= o.clean_adapt_max_run)
            for (size_t u = i; u < j; ++u) lab[u] = 1;
        i = j;
    }
}

}  // namespace

// =============================================================================================

// Two-state clean-up of a circular alignment given by its column classes. The column list is
// circular; the segmentation starts in the middle of the longest run of matches (surely
// homologous), so the linear start cuts no homologous stretch. lab[i] = 1: homologous.
void clean_circular(const std::vector<signed char>& cls, const AlignOpts& o, std::vector<char>& lab) {
    const size_t nc = cls.size();
    lab.assign(nc, 0);
    if (nc == 0) return;
    size_t start = 0;
    {
        size_t run = 0, best = 0;
        for (size_t i = 0; i < nc; ++i) {
            run = cls[i] == 0 ? run + 1 : 0;
            if (run > best) {
                best = run;
                start = i - run / 2;
            }
        }
    }
    std::vector<signed char> rcls(nc);
    for (size_t i = 0; i < nc; ++i) rcls[i] = cls[(start + i) % nc];
    std::vector<char> rlab;
    segment_columns(rcls, o, rlab);
    for (size_t i = 0; i < nc; ++i) lab[(start + i) % nc] = rlab[i];
}

PairAln align_circular(const std::string& ref, const std::string& query, const AlignOpts& opts) {
    PairAln res;
    const int Lr = (int)ref.size(), Lq = (int)query.size();
    if (Lr == 0 || Lq == 0) return res;
    const std::string qrc = revcomp_acgtn(query);

    // ---- 1. seeds and diagonal votes
    std::vector<Anchor> anchors;
    int k_used = 0;
    char strand = '+';
    long long q0 = 0;
    int votes = 0;
    std::vector<uint64_t> codes;
    for (int k : opts.ks) {
        if (k < 1 || k > 31 || Lr < k || Lq < k) continue;
        kmer_codes(ref, k, true, codes);
        const UniqueIndex ridx(codes);
        std::vector<Anchor> both[2];
        find_anchors(ridx, query, k, true, both[0], &both[1]);
        Vote best;
        bool have = false;
        char bs = '+';
        std::vector<Anchor> ba;
        for (int s = 0; s < 2; ++s) {
            std::vector<Anchor>& a = both[s];
            if (a.empty()) continue;
            const Vote v = vote_diagonal(a, Lr, Lq, opts.bin_bp);
            if (!have || v.votes > best.votes) {  // '+' wins ties, as in frame_offset
                best = v;
                bs = s == 0 ? '+' : '-';
                ba.swap(a);
                have = true;
            }
        }
        if (have && best.votes >= opts.min_votes) {
            k_used = k;
            strand = bs;
            q0 = best.q0;
            votes = best.votes;
            anchors.swap(ba);
            break;
        }
    }
    if (k_used == 0) return res;

    // ---- 2. rotate the oriented query: rotated position q' = (p - q0) mod Lq
    const std::string& qor = strand == '+' ? query : qrc;
    const std::string qrot = rotate_str(qor, q0);
    for (Anchor& a : anchors) a.q = (int)(((long long)a.q - q0 + Lq) % Lq);
    // Smaller seeds (chain_ks) for chaining density in divergent pairs; those whose query span
    // is already covered by anchors are redundant and skipped.
    for (int k2 : opts.chain_ks) {
        if (k2 >= k_used || k2 < 1 || Lr < k2 || Lq < k2) continue;
        std::vector<char> covered(Lq, 0);
        for (const Anchor& x : anchors)
            for (int t = 0; t < x.len; ++t) covered[(x.q + t) % Lq] = 1;
        if (std::count(covered.begin(), covered.end(), 1) >= 0.95 * Lq) continue;  // dense enough
        kmer_codes(ref, k2, true, codes);
        const UniqueIndex ridx(codes);
        std::vector<Anchor> a2;
        find_anchors(ridx, qrot, k2, true, a2);
        for (const Anchor& x : a2)
            if (!covered[x.q] || !covered[(x.q + k2 - 1) % Lq]) anchors.push_back(x);
    }

    // ---- 3. segments and chain (linear, rotated coordinates)
    // The longest link allowed between chained segments is max_gap plus the length difference:
    // a long indel (e.g. a 5-8 kb duplicated control region) must be crossed by ONE link, or the
    // chain hops through chance anchors inside the inserted sequence and turns up to ~2 kb of
    // homologous bases next to it into insertion columns (the long link itself is cheap, the
    // chaining gap cost being capped).
    AlignOpts copts = opts;
    copts.max_gap = (int)std::min<long long>(INT_MAX / 2, (long long)opts.max_gap + std::llabs(Lr - Lq));
    const std::vector<Seg> segs = merge_anchors(anchors, Lr, Lq);
    const std::vector<Seg> chain = best_chain(segs, k_used, copts);
    if (chain.empty()) return res;

    // ---- 4. columns: chain segments and gap fills, from the first chain segment; the junction
    // gap (last segment end -> wrap -> first segment start) closes the circle.
    std::vector<Col> cols;
    cols.reserve((size_t)(Lr + Lq));
    {
        Gotoh dp;
        for (size_t c = 0; c < chain.size(); ++c) {
            const Seg& s = chain[c];
            for (int t = 0; t < s.len; ++t) cols.push_back({s.r + t, s.q + t});
            const int r0 = s.r + s.len, qg = s.q + s.len;
            int n, m;
            if (c + 1 < chain.size()) {
                n = chain[c + 1].r - r0;
                m = chain[c + 1].q - qg;
            } else {  // junction gap (circular)
                n = Lr - r0 + chain[0].r;
                m = Lq - qg + chain[0].q;
            }
            fill_gap(dp, ref, qrot, r0 % Lr, n, qg % Lq, m, opts, 0, cols);
        }
    }
    const size_t nc = cols.size();

    // ---- 5. clean-up (circular, see clean_circular)
    std::vector<signed char> cls(nc);
    for (size_t i = 0; i < nc; ++i) {
        const Col& c = cols[i];
        if (c.r == BREAK) cls[i] = -1;
        else if (c.r >= 0 && c.q >= 0) cls[i] = (ref[c.r] == qrot[c.q] && ref[c.r] != 'N') ? 0 : 1;
        else {
            const size_t pi = (i + nc - 1) % nc;  // previous column (circular)
            const bool ext = (c.r == -1 && cols[pi].r == -1) || (c.q == -1 && cols[pi].q == -1);
            cls[i] = ext ? 3 : 2;
        }
    }
    std::vector<char> lab;
    clean_circular(cls, opts, lab);

    // ---- 6. output in oriented, unrotated query coordinates
    res.ok = true;
    res.strand = strand;
    res.qmap.assign(Lq, -1);
    res.qmatch.assign(Lq, -1);
    for (size_t ii = 0; ii < nc; ++ii) {
        if (!lab[ii]) continue;
        const Col& c = cols[ii];
        if (c.r >= 0 && c.q >= 0) {
            const int p = (int)((c.q + q0) % Lq);
            const bool eq = cls[ii] == 0;
            res.qmap[p] = c.r;
            res.qmatch[p] = eq ? 1 : 0;
            if (eq) ++res.matches;
            else ++res.mismatches;
            ++res.aligned;
        } else if (c.r >= 0) ++res.del;
        else if (c.q >= 0) ++res.ins;
    }
    const long long tot = res.matches + res.mismatches + res.ins + res.del;
    res.identity = tot > 0 ? (double)res.matches / (double)tot : 0.0;
    res.aligned_frac = (double)res.aligned / (double)Lq;
    res.k_used = k_used;
    res.segments = (int)chain.size();
    res.votes = votes;
    return res;
}

// =============================================================================================

namespace {

// Semi-global Gotoh: motif m fully aligned, free start and end in s. Returns the best score
// and the span [st, en) in s of the first best hit (smallest end column). Every cell carries
// the start column of its best path, so no traceback matrix is needed.
long long motif_dp(const std::string& s, const std::string& m, const AlignOpts& o, long long& st, long long& en) {
    const int n = (int)s.size(), M = (int)m.size();
    const long long go = o.gap_open, ge = o.gap_ext;
    const long long NI = std::numeric_limits<long long>::min() / 4;
    std::vector<long long> H(n + 1, 0), F(n + 1, NI), Hn(n + 1), Fn(n + 1);
    std::vector<int> HS(n + 1), FS(n + 1, 0), HSn(n + 1), FSn(n + 1);
    for (int j = 0; j <= n; ++j) HS[j] = j;  // free start anywhere in s
    for (int i = 1; i <= M; ++i) {
        Hn[0] = go + ge * i;  // motif bases 1..i inserted before s[0]
        HSn[0] = 0;
        Fn[0] = Hn[0];
        FSn[0] = 0;
        long long e = NI;
        int es = 0;
        const char mi = m[i - 1];
        for (int j = 1; j <= n; ++j) {
            const long long eo = Hn[j - 1] + go + ge, ee = e + ge;  // E: s[j-1] skipped
            if (ee > eo) e = ee;
            else {
                e = eo;
                es = HSn[j - 1];
            }
            const long long fo = H[j] + go + ge, fe = F[j] + ge;  // F: motif base inserted
            long long f;
            int fs;
            if (fe > fo) {
                f = fe;
                fs = FS[j];
            } else {
                f = fo;
                fs = HS[j];
            }
            // N (motif or reference) scores 0: a motif with internal Ns is scored on its other
            // bases, as the significance floor of Runner::motif_coord counts only non-N bases
            long long h = H[j - 1] + ((mi == 'N' || s[j - 1] == 'N') ? 0 : mi == s[j - 1] ? o.match : o.mismatch);
            int hs = HS[j - 1];
            if (e > h) {
                h = e;
                hs = es;
            }
            if (f > h) {
                h = f;
                hs = fs;
            }
            Hn[j] = h;
            HSn[j] = hs;
            Fn[j] = f;
            FSn[j] = fs;
        }
        std::swap(H, Hn);
        std::swap(HS, HSn);
        std::swap(F, Fn);
        std::swap(FS, FSn);
    }
    long long best = NI;
    for (int j = 1; j <= n; ++j)
        if (H[j] > best) {
            best = H[j];
            st = HS[j];
            en = j;
        }
    return best;
}

}  // namespace

bool align_motif(const std::string& ref, const std::string& motif, long long& pos, char& strand, long long& score,
                 const AlignOpts& opts) {
    const long long Lr = (long long)ref.size();
    if (Lr == 0 || motif.empty()) return false;
    // circular: append enough of the start so that hits across the origin are found
    const long long ext = std::min<long long>(Lr, 2 * (long long)motif.size());
    const std::string s = ref + ref.substr(0, (size_t)ext);
    bool found = false;
    for (int k = 0; k < 2; ++k) {
        const std::string m = k == 0 ? motif : revcomp_acgtn(motif);
        long long st = 0, en = 0;
        const long long sc = motif_dp(s, m, opts, st, en);
        if (sc <= 0) continue;
        if (!found || sc > score) {  // '+' wins ties
            found = true;
            score = sc;
            strand = k == 0 ? '+' : '-';
            // '+': first ref base of the hit; '-': last ref base of the hit (aligned to the
            // motif's first base read on the reverse strand)
            pos = k == 0 ? (st % Lr) : (std::max(en - 1, st) % Lr);
        }
    }
    return found;
}

}  // namespace pandia
