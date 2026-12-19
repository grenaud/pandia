// Port of src/pandia/kmers.py (see kmers.hpp). Every function reproduces the arithmetic,
// thresholds and tie-breaking of its Python counterpart; comments name the Python
// expression being reproduced where the correspondence is not obvious.
//
// Floating-point note: results are compared bit for bit with numpy, so the expressions keep
// Python's evaluation order, and fused multiply-add contraction is disabled for this file.
#pragma GCC optimize("fp-contract=off")

#include "kmers.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "seqio.hpp"
#include "util.hpp"

namespace pandia {

namespace {

// kmers._LUT: ACGT/acgt -> 0..3, everything else -> 4 (invalid).
struct Lut {
    uint8_t v[256];
    Lut() {
        for (int i = 0; i < 256; ++i) v[i] = 4;
        const char* up = "ACGT";
        const char* lo = "acgt";
        for (int i = 0; i < 4; ++i) {
            v[static_cast<unsigned char>(up[i])] = static_cast<uint8_t>(i);
            v[static_cast<unsigned char>(lo[i])] = static_cast<uint8_t>(i);
        }
    }
};
const Lut kLut;

inline uint8_t enc(char c) { return kLut.v[static_cast<unsigned char>(c)]; }

// Python's floor modulo for a positive modulus.
inline long long pymod(long long x, long long m) {
    long long r = x % m;
    return r < 0 ? r + m : r;
}

// kmers._signed: circular coordinate (or difference) taken in (-L/2, L/2].
inline long long signed_circ(long long x, long long L) {
    long long m = pymod(x, L);
    return m <= L / 2 ? m : m - L;
}

// Size of the intersection of two sorted vectors of unique values.
size_t intersect_count(const std::vector<uint64_t>& a, const std::vector<uint64_t>& b) {
    // branch-free merge: the comparisons are unpredictable, so avoid jumps on them
    const uint64_t* pa = a.data();
    const uint64_t* pb = b.data();
    const size_t na = a.size(), nb = b.size();
    size_t i = 0, j = 0, n = 0;
    while (i < na && j < nb) {
        const uint64_t x = pa[i], y = pb[j];
        n += x == y;
        i += x <= y;
        j += y <= x;
    }
    return n;
}

// Stable LSD radix sort (11-bit digits) of keys below 2^bits; `pay`, if given, is permuted
// alongside. Much faster than std::sort for the k-mer sets (2k-bit codes).
template <class P>
void radix_sort(std::vector<uint64_t>& key, std::vector<P>* pay, int bits) {
    const size_t n = key.size();
    if (n < 2) return;
    if (n < 64) {  // tiny inputs: insertion sort (stable)
        for (size_t i = 1; i < n; ++i)
            for (size_t j = i; j > 0 && key[j] < key[j - 1]; --j) {
                std::swap(key[j], key[j - 1]);
                if (pay) std::swap((*pay)[j], (*pay)[j - 1]);
            }
        return;
    }
    constexpr int D = 11;
    constexpr size_t NB = size_t(1) << D;
    std::vector<uint64_t> tk(n);
    std::vector<P> tp(pay ? n : 0);
    std::vector<size_t> cnt(NB);
    for (int shift = 0; shift < bits; shift += D) {
        std::fill(cnt.begin(), cnt.end(), 0);
        for (size_t i = 0; i < n; ++i) ++cnt[(key[i] >> shift) & (NB - 1)];
        if (cnt[(key[0] >> shift) & (NB - 1)] == n) continue;  // all in one bucket: no-op pass
        size_t acc = 0;
        for (size_t b = 0; b < NB; ++b) {
            const size_t c = cnt[b];
            cnt[b] = acc;
            acc += c;
        }
        for (size_t i = 0; i < n; ++i) {
            const size_t dst = cnt[(key[i] >> shift) & (NB - 1)]++;
            tk[dst] = key[i];
            if (pay) tp[dst] = (*pay)[i];
        }
        key.swap(tk);
        if (pay) pay->swap(tp);
    }
}

// Sorted unique values of v (all below 2^bits).
void sort_unique(std::vector<uint64_t>& v, int bits = 64) {
    radix_sort<char>(v, nullptr, bits);
    v.erase(std::unique(v.begin(), v.end()), v.end());
}

// np.unique(_mix(x))[:s]
std::vector<uint64_t> bottom_sketch(const std::vector<uint64_t>& x, int s) {
    std::vector<uint64_t> m(x.size());
    for (size_t i = 0; i < x.size(); ++i) m[i] = mix64(x[i]);
    sort_unique(m);
    if (m.size() > static_cast<size_t>(s)) m.resize(static_cast<size_t>(s));
    return m;
}

// k-mers occurring exactly once among the valid positions of a circular sequence, as
// (code, position) sorted by code (the `unique` helper of _shared_unique_anchors and the
// uniq_codes/uniq_pos arrays of frame_offset).
std::vector<std::pair<uint64_t, long long>> unique_kmers(const std::string& seq, int k) {
    std::vector<uint64_t> f, r, codes;
    kmer_codes_positions(seq, k, f, r);
    std::vector<long long> pos;
    codes.reserve(f.size());
    pos.reserve(f.size());
    for (size_t p = 0; p < f.size(); ++p)
        if (f[p] != BAD_KMER) {
            codes.push_back(f[p]);
            pos.push_back(static_cast<long long>(p));
        }
    radix_sort(codes, &pos, 2 * k);  // stable: equal codes stay in position order
    std::vector<std::pair<uint64_t, long long>> out;
    out.reserve(codes.size());
    for (size_t i = 0; i < codes.size();) {
        size_t j = i + 1;
        while (j < codes.size() && codes[j] == codes[i]) ++j;
        if (j - i == 1) out.emplace_back(codes[i], pos[i]);
        i = j;
    }
    return out;
}

// For every position p of `codes` (BAD_KMER allowed), the index in the sorted unique list
// `set` of codes[p], or -1 if absent. Radix-sorting the codes and merging is several times
// faster than one binary search per position. `get` extracts the code of a set element.
template <class T, class Get>
std::vector<int32_t> lookup_codes(const std::vector<uint64_t>& codes, const std::vector<T>& set, int bits, Get get) {
    std::vector<int32_t> out(codes.size(), -1);
    std::vector<uint64_t> key;
    std::vector<uint32_t> pos;
    key.reserve(codes.size());
    pos.reserve(codes.size());
    for (size_t p = 0; p < codes.size(); ++p)
        if (codes[p] != BAD_KMER) {
            key.push_back(codes[p]);
            pos.push_back(static_cast<uint32_t>(p));
        }
    radix_sort(key, &pos, bits);
    size_t j = 0;
    for (size_t i = 0; i < key.size(); ++i) {
        while (j < set.size() && get(set[j]) < key[i]) ++j;
        if (j == set.size()) break;
        if (get(set[j]) == key[i]) out[pos[i]] = static_cast<int32_t>(j);
    }
    return out;
}

inline uint64_t ident(uint64_t x) { return x; }
inline uint64_t first_of(const std::pair<uint64_t, long long>& e) { return e.first; }

// kmers._shared_unique_anchors: positions (ref, q) of k-mers unique in both, in the order
// of np.intersect1d (ascending k-mer code). False if there is none.
bool shared_unique_anchors(const std::string& ref, const std::string& q, int k, std::vector<long long>& fi,
                           std::vector<long long>& qi) {
    fi.clear();
    qi.clear();
    if (static_cast<long long>(ref.size()) < k || static_cast<long long>(q.size()) < k) return false;
    auto uf = unique_kmers(ref, k);
    auto uq = unique_kmers(q, k);
    size_t i = 0, j = 0;
    while (i < uf.size() && j < uq.size()) {
        if (uf[i].first < uq[j].first)
            ++i;
        else if (uq[j].first < uf[i].first)
            ++j;
        else {
            fi.push_back(uf[i].second);
            qi.push_back(uq[j].second);
            ++i;
            ++j;
        }
    }
    return !fi.empty();
}

// kmers._nearest_disjoint: indices of up to n anchors, closest first (stable sort by dist),
// whose k-mer start positions in ref are at least k apart on the circle of length L.
std::vector<size_t> nearest_disjoint(const std::vector<long long>& fi, const std::vector<long long>& dist,
                                     long long L, int k, int n) {
    std::vector<size_t> order(dist.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return dist[a] < dist[b]; });
    std::vector<size_t> kept;
    for (size_t a : order) {
        const long long p = fi[a];
        bool ok = true;
        for (size_t b : kept) {
            long long d1 = pymod(p - fi[b], L), d2 = pymod(fi[b] - p, L);
            if (std::min(d1, d2) < k) {
                ok = false;
                break;
            }
        }
        if (ok) {
            kept.push_back(a);
            if (static_cast<long long>(kept.size()) == n) break;
        }
    }
    return kept;
}

// kmers._largest_cluster: (int(median), size) of the largest group of values within a
// 2*tol window (first such group in sorted order), or nullopt if smaller than min_n.
std::optional<std::pair<long long, int>> largest_cluster(std::vector<long long> d, int tol, int min_n) {
    if (static_cast<long long>(d.size()) < min_n) return std::nullopt;
    std::sort(d.begin(), d.end());
    long long best_cnt = -1;
    size_t best_a = 0, best_hi = 0;
    for (size_t a = 0; a < d.size(); ++a) {
        // np.searchsorted(d, d + 2*tol, side="right")
        size_t hi = static_cast<size_t>(std::upper_bound(d.begin(), d.end(), d[a] + 2LL * tol) - d.begin());
        long long cnt = static_cast<long long>(hi) - static_cast<long long>(a);
        if (cnt > best_cnt) {
            best_cnt = cnt;
            best_a = a;
            best_hi = hi;
        }
    }
    if (best_cnt < min_n) return std::nullopt;
    // int(np.median(...)): middle value, or the float mean of the two middle values
    // truncated toward zero.
    const size_t m = best_hi - best_a;
    long long med;
    if (m % 2 == 1) {
        med = d[best_a + m / 2];
    } else {
        double x = (static_cast<double>(d[best_a + m / 2 - 1]) + static_cast<double>(d[best_a + m / 2])) / 2.0;
        med = static_cast<long long>(x);
    }
    return std::make_pair(med, static_cast<int>(best_cnt));
}

}  // namespace

// ---------------------------------------------------------------- k-mer codes

int auto_k(const std::vector<size_t>& lengths, double q) {
    double L = 16000.0;
    if (!lengths.empty()) {
        std::vector<size_t> s(lengths);
        std::sort(s.begin(), s.end());
        const size_t n = s.size();
        if (n % 2 == 1)
            L = static_cast<double>(s[n / 2]);
        else
            L = (static_cast<double>(s[n / 2 - 1]) + static_cast<double>(s[n / 2])) / 2.0;
    }
    // math.ceil(math.log(L * (1 - q) / q, 4)); math.log(x, b) = log(x) / log(b)
    double x = L * (1 - q) / q;
    int k = static_cast<int>(std::ceil(std::log(x) / std::log(4.0)));
    return std::min(std::max(k, 9), 31);
}

void kmer_codes(const std::string& seq, int k, bool circular, std::vector<uint64_t>& fwd,
                std::vector<uint64_t>& rev) {
    if (k < 1 || k > 31) throw std::invalid_argument("k must be in 1..31");
    fwd.clear();
    rev.clear();
    const size_t L = seq.size();
    // s = seq + seq[:k-1] if circular and len(seq) >= k else seq
    const size_t total = (circular && L >= static_cast<size_t>(k)) ? L + static_cast<size_t>(k) - 1 : L;
    if (total < static_cast<size_t>(k)) return;
    fwd.reserve(total - k + 1);
    rev.reserve(total - k + 1);
    const uint64_t mask = (1ULL << (2 * k)) - 1;  // k <= 31
    const int shift = 2 * (k - 1);
    uint64_t f = 0, r = 0;
    long long last_bad = -1;  // index of the last invalid base seen
    for (size_t i = 0; i < total; ++i) {
        uint8_t v = enc(seq[i < L ? i : i - L]);
        if (v == 4) {
            last_bad = static_cast<long long>(i);
            v = 0;
        }
        f = ((f << 2) | v) & mask;
        r = (r >> 2) | (static_cast<uint64_t>(3 - v) << shift);
        if (i + 1 >= static_cast<size_t>(k) && static_cast<long long>(i) - last_bad >= k) {
            fwd.push_back(f);
            rev.push_back(r);
        }
    }
}

void kmer_codes_positions(const std::string& seq, int k, std::vector<uint64_t>& fwd,
                          std::vector<uint64_t>& rev) {
    if (k < 1 || k > 31) throw std::invalid_argument("k must be in 1..31");
    const size_t L = seq.size();
    fwd.assign(L, BAD_KMER);
    rev.assign(L, BAD_KMER);
    if (L == 0) return;
    const uint64_t mask = (1ULL << (2 * k)) - 1;
    const int shift = 2 * (k - 1);
    uint64_t f = 0, r = 0;
    long long last_bad = -1;
    // k-mer at position p = seq[p .. p+k-1] read circularly
    const size_t total = L + static_cast<size_t>(k) - 1;
    for (size_t i = 0, j = 0; i < total; ++i, j = (j + 1 == L) ? 0 : j + 1) {  // j = i % L
        uint8_t v = enc(seq[j]);
        if (v == 4) {
            last_bad = static_cast<long long>(i);
            v = 0;
        }
        f = ((f << 2) | v) & mask;
        r = (r >> 2) | (static_cast<uint64_t>(3 - v) << shift);
        if (i + 1 >= static_cast<size_t>(k) && static_cast<long long>(i) - last_bad >= k) {
            const size_t p = i + 1 - static_cast<size_t>(k);
            fwd[p] = f;
            rev[p] = r;
        }
    }
}

uint64_t mix64(uint64_t x) {
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

KmerProfile::KmerProfile(const std::string& seq, int k_, int sketch_) : k(k_), sketch(sketch_) {
    std::vector<uint64_t> f, r;
    kmer_codes(seq, k, true, f, r);
    std::vector<uint64_t> c(f.size());
    for (size_t i = 0; i < f.size(); ++i) c[i] = std::min(f[i], r[i]);
    if (sketch > 0) {
        canon = bottom_sketch(c, sketch);
        fwd = bottom_sketch(f, sketch);
        rev = bottom_sketch(r, sketch);
    } else {
        sort_unique(c, 2 * k);
        sort_unique(f, 2 * k);
        sort_unique(r, 2 * k);
        canon = std::move(c);
        fwd = std::move(f);
        rev = std::move(r);
    }
}

// ---------------------------------------------------------------- distances

double jaccard(const std::vector<uint64_t>& a, const std::vector<uint64_t>& b, int sketch) {
    if (sketch > 0) {
        // _jaccard_sketch: u = union1d(a, b)[:s]; fraction of u present in both.
        size_t i = 0, j = 0, nu = 0, both = 0;
        const size_t s = static_cast<size_t>(sketch);
        while (nu < s && (i < a.size() || j < b.size())) {
            if (j >= b.size() || (i < a.size() && a[i] < b[j])) {
                ++i;
            } else if (i >= a.size() || b[j] < a[i]) {
                ++j;
            } else {
                ++both;
                ++i;
                ++j;
            }
            ++nu;
        }
        if (nu == 0) return 1.0;
        return static_cast<double>(both) / static_cast<double>(nu);
    }
    // _jaccard_exact
    if (a.empty() && b.empty()) return 1.0;
    const size_t inter = intersect_count(a, b);
    const size_t uni = a.size() + b.size() - inter;
    return uni ? static_cast<double>(inter) / static_cast<double>(uni) : 0.0;
}

double mash_distance(double j, int k, double cap) {
    if (j <= 0) return cap;
    double d = -1.0 / k * std::log(2 * j / (1 + j));
    // min(max(d, 0.0), cap) with Python's semantics (keeps -0.0 for J = 1, as Python does)
    if (0.0 > d) d = 0.0;
    if (cap < d) d = cap;
    return d;
}

namespace {

// Number of canonical k-mers shared by every pair of exact profiles (upper triangle of an
// n x n matrix), from an inverted index: all (code, genome) entries are radix-sorted by code
// and each group of genomes sharing a code adds one to each of its pairs. The cost is the
// number of shared pairs per k-mer instead of n^2/2 merges of whole sets, several times
// faster even for closely related genomes. Codes are split among threads at group
// boundaries, each thread with its own counts.
std::vector<uint32_t> shared_counts(const std::vector<KmerProfile>& profiles, int threads) {
    const size_t n = profiles.size();
    size_t total = 0;
    int kmax = 1;
    for (const auto& p : profiles) {
        total += p.canon.size();
        kmax = std::max(kmax, p.k);
    }
    std::vector<uint64_t> code;
    std::vector<uint32_t> gid;
    code.reserve(total);
    gid.reserve(total);
    for (size_t g = 0; g < n; ++g)
        for (uint64_t c : profiles[g].canon) {
            code.push_back(c);
            gid.push_back(static_cast<uint32_t>(g));
        }
    radix_sort(code, &gid, 2 * kmax);  // stable: genomes ascending within a code

    const size_t T = static_cast<size_t>(std::max(1, threads));
    std::vector<size_t> cut{0};  // chunk boundaries, at the start of a code group
    for (size_t t = 1; t < T; ++t) {
        size_t c = std::max(cut.back(), total * t / T);
        while (c > 0 && c < total && code[c] == code[c - 1]) ++c;
        cut.push_back(c);
    }
    cut.push_back(total);
    std::vector<std::vector<uint32_t>> part(T);
    parallel_for(T, static_cast<int>(T), [&](size_t t) {
        std::vector<uint32_t>& cnt = part[t];
        cnt.assign(n * n, 0);
        for (size_t a = cut[t]; a < cut[t + 1];) {
            size_t b = a + 1;
            while (b < cut[t + 1] && code[b] == code[a]) ++b;
            for (size_t x = a; x < b; ++x) {
                uint32_t* row = &cnt[static_cast<size_t>(gid[x]) * n];
                for (size_t y = x + 1; y < b; ++y) ++row[gid[y]];
            }
            a = b;
        }
    });
    for (size_t t = 1; t < T; ++t)
        for (size_t i = 0; i < n * n; ++i) part[0][i] += part[t][i];
    return std::move(part[0]);
}

}  // namespace

std::vector<double> distance_matrix(const std::vector<KmerProfile>& profiles, int threads) {
    const size_t n = profiles.size();
    std::vector<double> D(n * n, 0.0);
    bool exact = true;
    size_t total = 0;
    for (const auto& p : profiles) {
        exact = exact && p.sketch == 0;
        total += p.canon.size();
    }
    const size_t T = static_cast<size_t>(std::max(1, threads));
    // Inverted index when it fits in memory (count matrices <= 512 MB, index <= ~1 GB);
    // gives the same intersection sizes, hence the same J, as the pairwise merge below.
    if (exact && n >= 2 && n * n * 4 * T <= (size_t(512) << 20) && total <= (size_t(80) << 20)) {
        const std::vector<uint32_t> inter = shared_counts(profiles, threads);
        for (size_t i = 0; i < n; ++i) {
            const KmerProfile& pi = profiles[i];
            for (size_t j = i + 1; j < n; ++j) {
                const size_t a = pi.canon.size(), b = profiles[j].canon.size();
                // _jaccard_exact
                double J;
                if (a == 0 && b == 0) {
                    J = 1.0;
                } else {
                    const size_t in = inter[i * n + j], uni = a + b - in;
                    J = uni ? static_cast<double>(in) / static_cast<double>(uni) : 0.0;
                }
                const double d = mash_distance(J, pi.k);
                D[i * n + j] = d;
                D[j * n + i] = d;
            }
        }
        return D;
    }
    parallel_for(n, threads, [&](size_t i) {
        const KmerProfile& pi = profiles[i];
        for (size_t j = i + 1; j < n; ++j) {
            double J = jaccard(pi.canon, profiles[j].canon, pi.sketch);
            double d = mash_distance(J, pi.k);
            D[i * n + j] = d;
            D[j * n + i] = d;
        }
    });
    return D;
}

std::tuple<char, int, int> relative_strand(const KmerProfile& a, const KmerProfile& b) {
    const int cis = static_cast<int>(intersect_count(a.fwd, b.fwd));
    const int trans = static_cast<int>(intersect_count(a.fwd, b.rev));
    return std::make_tuple(cis >= trans ? '+' : '-', cis, trans);
}

// ---------------------------------------------------------------- frames

int conserved_origin(const std::string& seq, const std::vector<const KmerProfile*>& others, int k, int window) {
    std::vector<uint64_t> f, r;
    kmer_codes_positions(seq, k, f, r);
    const size_t L = f.size();
    if (L == 0) return 0;
    std::vector<uint64_t> canon(L);
    for (size_t p = 0; p < L; ++p) canon[p] = std::min(f[p], r[p]);  // BAD stays BAD

    // Distinct valid codes of seq; count, for each, the profiles whose canonical set holds
    // it (one linear merge per profile), then spread the counts back to the positions.
    std::vector<uint64_t> uniq;
    uniq.reserve(L);
    for (uint64_t c : canon)
        if (c != BAD_KMER) uniq.push_back(c);
    sort_unique(uniq, 2 * k);
    std::vector<long long> cnt(uniq.size(), 0);
    for (const KmerProfile* p : others) {
        if (!p || p->sketch || p->k != k) continue;
        const auto& pc = p->canon;
        size_t i = 0, j = 0;
        while (i < uniq.size() && j < pc.size()) {
            if (uniq[i] < pc[j])
                ++i;
            else if (pc[j] < uniq[i])
                ++j;
            else {
                ++cnt[i];
                ++i;
                ++j;
            }
        }
    }
    std::vector<long long> support(L, 0);
    const std::vector<int32_t> at = lookup_codes(canon, uniq, 2 * k, ident);
    for (size_t p = 0; p < L; ++p)
        if (at[p] >= 0) support[p] = cnt[static_cast<size_t>(at[p])];
    // Circular window sums of width w = min(window, L); first maximum wins (np.argmax).
    // The Python sums are float64 sums of small integers, hence exact: integers here.
    const size_t w = std::min(static_cast<size_t>(std::max(window, 0)), L);
    long long cur = 0;
    for (size_t p = 0; p < w; ++p) cur += support[p];
    long long best = cur;
    size_t start = 0;
    for (size_t s = 1; s < L; ++s) {
        cur += support[(s + w - 1) % L] - support[s - 1];  // w = 0: adds 0
        if (cur > best) {
            best = cur;
            start = s;
        }
    }
    return static_cast<int>((start + w / 2) % L);
}

std::optional<FrameOffset> frame_offset(const std::string& frame, const std::string& q, int k, int bin_bp,
                                        int min_votes) {
    const long long Lq = static_cast<long long>(q.size());
    const long long Lf = static_cast<long long>(frame.size());
    if (Lq < k || Lf < k) return std::nullopt;
    const auto uf = unique_kmers(frame, k);  // uniq_codes / uniq_pos
    std::vector<uint64_t> qf, qr, rqf, rqr;
    kmer_codes_positions(q, k, qf, qr);
    kmer_codes_positions(revcomp(q), k, rqf, rqr);

    std::optional<FrameOffset> best;
    const long long nb = std::max<long long>(1, Lq / bin_bp);
    std::vector<long long> diag, dist0, binned, hist(static_cast<size_t>(nb));
    for (int si = 0; si < 2; ++si) {
        const char strand = si == 0 ? '+' : '-';
        const std::vector<uint64_t>& qc = si == 0 ? qf : rqf;
        diag.clear();
        dist0.clear();
        binned.clear();
        const std::vector<int32_t> at = lookup_codes(qc, uf, 2 * k, first_of);
        for (long long qi = 0; qi < Lq; ++qi) {
            const int32_t u = at[static_cast<size_t>(qi)];
            if (u < 0) continue;
            const long long fi = uf[static_cast<size_t>(u)].second;
            const bool back = fi <= Lf / 2;
            // project each anchor onto the nearer copy of the frame origin (circular frame)
            const long long dg = pymod(back ? qi - fi : qi + (Lf - fi), Lq);
            diag.push_back(dg);
            dist0.push_back(back ? fi : Lf - fi);
            binned.push_back(dg * nb / Lq);
        }
        if (diag.empty()) continue;
        std::fill(hist.begin(), hist.end(), 0);
        for (long long b : binned) ++hist[static_cast<size_t>(b)];
        // sm = hist + roll(hist, 1) + roll(hist, -1) if nb >= 3 else hist; first argmax
        long long b = 0, votes = -1;
        for (long long x = 0; x < nb; ++x) {
            long long s = hist[static_cast<size_t>(x)];
            if (nb >= 3) s += hist[static_cast<size_t>((x - 1 + nb) % nb)] + hist[static_cast<size_t>((x + 1) % nb)];
            if (s > votes) {
                votes = s;
                b = x;
            }
        }
        if (!best || votes > best->votes) {
            const long long b0 = (b - 1 + nb) % nb, b2 = (b + 1) % nb;
            long long bestd = -1, q0 = 0;
            for (size_t a = 0; a < binned.size(); ++a) {
                if (binned[a] != b0 && binned[a] != b && binned[a] != b2) continue;
                if (bestd < 0 || dist0[a] < bestd) {  // anchor closest to the frame origin
                    bestd = dist0[a];
                    q0 = diag[a];
                }
            }
            best = FrameOffset{strand, q0, static_cast<int>(votes)};
        }
    }
    if (!best || best->votes < min_votes) return std::nullopt;
    return best;
}

std::optional<std::vector<int8_t>> strand_window_flags(const std::string& seq, const std::string& other, int k,
                                                       int window, int step, int min_hits) {
    std::vector<uint64_t> sf, sr, of, orv;
    kmer_codes_positions(seq, k, sf, sr);
    kmer_codes_positions(other, k, of, orv);
    auto valid_set = [k](std::vector<uint64_t> v) {
        v.erase(std::remove(v.begin(), v.end(), BAD_KMER), v.end());
        sort_unique(v, 2 * k);
        return v;
    };
    const std::vector<uint64_t> ofs = valid_set(std::move(of)), ors = valid_set(std::move(orv));
    const size_t L = sf.size();
    std::vector<long long> pc(L + 1, 0), pt(L + 1, 0);  // prefix sums of cis / trans hits
    const std::vector<int32_t> in_cis = lookup_codes(sf, ofs, 2 * k, ident);
    const std::vector<int32_t> in_trans = lookup_codes(sf, ors, 2 * k, ident);
    for (size_t p = 0; p < L; ++p) {
        pc[p + 1] = pc[p] + (in_cis[p] >= 0);
        pt[p + 1] = pt[p] + (in_trans[p] >= 0);
    }
    if (pc[L] < pt[L]) return std::nullopt;
    std::vector<int8_t> out;
    if (L == 0) return out;
    // sum of x[i % L] for i in [a, a + window): whole turns plus a circular remainder
    auto wsum = [&](const std::vector<long long>& P, size_t a) {
        const size_t w = static_cast<size_t>(window);
        long long s = static_cast<long long>(w / L) * P[L];
        const size_t rem = w % L;
        if (a + rem <= L)
            s += P[a + rem] - P[a];
        else
            s += (P[L] - P[a]) + P[a + rem - L];
        return s;
    };
    for (size_t a = 0; a < L; a += static_cast<size_t>(step)) {
        const long long c = wsum(pc, a), t = wsum(pt, a);
        out.push_back(static_cast<int8_t>((t >= min_hits && t > 2 * c) ? 1 : ((c >= min_hits && c > 2 * t) ? -1 : 0)));
    }
    return out;
}

long long longest_flag_run(const std::vector<bool>& flags, long long L, int window, int step) {
    const size_t m = flags.size();
    size_t first_false = m;
    bool any = false;
    for (size_t i = 0; i < m; ++i) {
        if (flags[i])
            any = true;
        else if (first_false == m)
            first_false = i;
    }
    if (!any) return 0;
    if (first_false == m) return L;  // all True
    long long best = 0, cur = 0;
    for (size_t x = 0; x < m; ++x) {
        if (flags[(first_false + 1 + x) % m]) {
            ++cur;
            best = std::max(best, cur);
        } else {
            cur = 0;
        }
    }
    return std::min(L, (best - 1) * step + window);
}

std::optional<std::pair<long long, int>> local_start_offset(const std::string& ref, const std::string& q, int k,
                                                            int window, int n_near, int tol, int min_anchors) {
    std::vector<long long> fi, qi;
    if (!shared_unique_anchors(ref, q, k, fi, qi)) return std::nullopt;
    const long long Lf = static_cast<long long>(ref.size()), Lq = static_cast<long long>(q.size());
    const size_t n = fi.size();
    std::vector<size_t> loc;
    std::vector<long long> d(n), loc_fi, dist;
    for (size_t i = 0; i < n; ++i) {
        const long long fs = signed_circ(fi[i], Lf), qs = signed_circ(qi[i], Lq);
        const bool near_f = std::llabs(fs) <= window, near_q = std::llabs(qs) <= window;
        // anchor near ref's start: position in q of ref's start; else minus the position in
        // ref of q's start
        d[i] = near_f ? signed_circ(qi[i] - fs, Lq) : -signed_circ(fi[i] - qs, Lf);
        if (near_f || near_q) {
            loc.push_back(i);
            loc_fi.push_back(fi[i]);
            dist.push_back(std::min(near_f ? std::llabs(fs) : window + 1LL, near_q ? std::llabs(qs) : window + 1LL));
        }
    }
    if (static_cast<long long>(loc.size()) < min_anchors) return std::nullopt;
    const std::vector<size_t> kept = nearest_disjoint(loc_fi, dist, Lf, k, n_near);
    std::vector<long long> vals;
    vals.reserve(kept.size());
    for (size_t a : kept) vals.push_back(d[loc[a]]);
    return largest_cluster(std::move(vals), tol, min_anchors);
}

std::pair<std::optional<long long>, std::optional<long long>> flank_start_offsets(
    const std::string& ref, const std::string& q, int k, int window, int n_side, int tol, int min_anchors) {
    std::vector<long long> fi, qi;
    if (!shared_unique_anchors(ref, q, k, fi, qi)) return {std::nullopt, std::nullopt};
    const long long Lf = static_cast<long long>(ref.size()), Lq = static_cast<long long>(q.size());
    const size_t n = fi.size();
    std::vector<long long> fs(n), d(n);
    for (size_t i = 0; i < n; ++i) {
        fs[i] = signed_circ(fi[i], Lf);
        d[i] = signed_circ(qi[i] - fs[i], Lq);
    }
    std::optional<long long> out[2];
    for (int side = 0; side < 2; ++side) {
        // left: ref positions -window..-1; right: 0..window
        std::vector<size_t> idx;
        std::vector<long long> sfi, sdist;
        for (size_t i = 0; i < n; ++i) {
            const bool in = side == 0 ? (fs[i] < 0 && fs[i] >= -window) : (fs[i] >= 0 && fs[i] <= window);
            if (!in) continue;
            idx.push_back(i);
            sfi.push_back(fi[i]);
            sdist.push_back(std::llabs(fs[i]));
        }
        std::vector<long long> vals;
        if (!idx.empty())
            for (size_t a : nearest_disjoint(sfi, sdist, Lf, k, n_side)) vals.push_back(d[idx[a]]);
        auto c = largest_cluster(std::move(vals), tol, min_anchors);
        if (c) out[side] = c->first;
    }
    return {out[0], out[1]};
}

}  // namespace pandia
