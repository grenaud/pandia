// Tests of the circular pairwise aligner (src/align.cpp).
//
// build: g++ -O3 -std=c++17 -Wall -Wextra -pthread -I src tests/test_align.cpp src/align.cpp -o test_align
// usage: test_align [--sim] [--reps N] [--inv-len BP] [--ins-len BP] [--motif]
//                   [--pairs PAIRS.tsv [--bench BENCH_DIR] [-v]] [AlignOpts overrides, see main()]
//        (no argument: --sim --motif)
//
//  --sim    (part a) simulated pairs with a known base-level map: random 16.5 kb ancestor,
//           descendants with substitutions (rates 0.01 .. 0.3), short indels (rate 0.1 of the
//           substitution rate, geometric lengths, mean 3) and one long insertion (--ins-len,
//           300 bp); random rotation, 50% reverse complemented; one series with a partial
//           inversion (--inv-len, 2 kb). Also: circular junction (fixed rotations), edge cases
//           (unrelated, identical, N block, short; 4 threads vs 1 thread); long indels (6-8 kb)
//           away from the junction; close pairs with a hypervariable 1-kb region or a 200-bp
//           inversion (adaptive clean-up).
//  --pairs  (part b) real pairs listed by tests/align_pairs.py (Python Mash distance and
//           kmers.frame_offset): strand vs the benchmark truth table, aligned fraction,
//           identity, run time, and consistency of the map with frame_offset; partial
//           inversions (emp_suina_shift_partial_*): inverted bases must stay unmapped.
//             python -I tests/align_pairs.py BENCH_DIR pairs.tsv 200 1
//             test_align --pairs pairs.tsv --bench BENCH_DIR
//  --motif  align_motif checks.
// Every alignment is also checked for the invariants of PairAln (qmap circular collinear,
// no ref position used twice, statistics consistent). Exit status 1 if a check fails.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "align.hpp"
#include "rng.hpp"

using namespace pandia;

static int g_fail = 0;
static bool g_verbose = false;  // -v: one line per random pair
#define CHECK(cond, ...)                                  \
    do {                                                  \
        if (!(cond)) {                                    \
            ++g_fail;                                     \
            std::fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            std::fprintf(stderr, __VA_ARGS__);            \
            std::fprintf(stderr, "\n");                   \
        }                                                 \
    } while (0)

static std::string rc(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
    return r;
}
static std::string acgtn(const std::string& s) {
    std::string r(s);
    for (char& c : r) {
        c = (char)std::toupper((unsigned char)c);
        if (c == 'U') c = 'T';
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T') c = 'N';
    }
    return r;
}
static long long cdist(long long a, long long b, long long L) {
    long long d = std::llabs(a - b) % L;
    return std::min(d, L - d);
}
static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// Invariants: qmap values in range, each ref position used once, mapped positions form a
// circular increasing sequence (at most one descent around the circle), stats consistent.
static bool check_invariants(const PairAln& a, int Lr, int Lq, const char* what) {
    if (!a.ok) return true;
    bool ok = true;
    if ((int)a.qmap.size() != Lq || (int)a.qmatch.size() != Lq) {
        CHECK(false, "%s: qmap/qmatch size", what);
        return false;
    }
    std::vector<char> used(Lr, 0);
    long long mapped = 0, matches = 0, descents = 0, prev = -1, first = -1;
    for (int p = 0; p < Lq; ++p) {
        int r = a.qmap[p];
        if (r < 0) {
            if (a.qmatch[p] != -1) ok = false;
            continue;
        }
        if (r >= Lr || used[r]) ok = false;
        else used[r] = 1;
        ++mapped;
        matches += a.qmatch[p] == 1;
        if (prev >= 0 && r <= prev) ++descents;
        if (first < 0) first = r;
        prev = r;
    }
    if (mapped > 1 && first <= prev) ++descents;  // closing the circle
    if (mapped > 1 && descents > 1) ok = false;
    if (mapped != a.aligned || matches != a.matches) ok = false;
    CHECK(ok, "%s: invariant violated (mapped %lld/%lld, descents %lld)", what, mapped, a.aligned, descents);
    return ok;
}

// ------------------------------------------------------------------------------------------
// Part a: simulation.

struct SimCase {
    std::string ref, query;  // query as given to the aligner (rotated, maybe reverse complemented)
    char strand;             // expected strand
    std::vector<int> truth;  // per ORIENTED query position: ref position, -1 inserted, -2 inverted
};

static int g_inv_len = 2000;  // --inv-len
static int g_ins_len = 300;   // --ins-len: the long insertion

static SimCase simulate(std::mt19937_64& rng, int L, double sub, bool inversion, int force_off = -1,
                        int force_rc = -1) {
    pandia::uniform_int_distribution<int> base(0, 3);
    pandia::uniform_real_distribution<double> U(0, 1);
    pandia::geometric_distribution<int> geo(1.0 / 3.0);  // number of failures; length = 1 + that
    const char* B = "ACGT";
    SimCase c;
    c.ref.resize(L);
    for (int i = 0; i < L; ++i) c.ref[i] = B[base(rng)];
    const double indel = 0.1 * sub;
    const int ins300 = pandia::uniform_int_distribution<int>(0, L - 1)(rng);
    std::string d;
    std::vector<int> t;
    for (int i = 0; i < L; ++i) {
        if (i == ins300)
            for (int x = 0; x < g_ins_len; ++x) {
                d.push_back(B[base(rng)]);
                t.push_back(-1);
            }
        if (U(rng) < indel) {
            int len = 1 + geo(rng);
            if (U(rng) < 0.5) {  // insertion before ancestral base i
                for (int x = 0; x < len; ++x) {
                    d.push_back(B[base(rng)]);
                    t.push_back(-1);
                }
            } else {  // deletion of ancestral bases i .. i+len-1
                i += len - 1;
                continue;
            }
        }
        char b = c.ref[i];
        if (U(rng) < sub) {
            char nb;
            do nb = B[base(rng)];
            while (nb == b);
            b = nb;
        }
        d.push_back(b);
        t.push_back(i);
    }
    const int Ld = (int)d.size();
    if (inversion) {  // segment of g_inv_len bp (default 2 kb) reverse complemented in place
        const int n = g_inv_len;
        int a = pandia::uniform_int_distribution<int>(0, Ld - n - 1)(rng);
        std::string seg = rc(d.substr(a, n));
        d.replace(a, n, seg);
        for (int x = a; x < a + n; ++x) t[x] = -2;
    }
    int off = pandia::uniform_int_distribution<int>(0, Ld - 1)(rng);
    if (force_off >= 0) off = force_off % Ld;
    std::string R = d.substr(off) + d.substr(0, off);
    c.truth.resize(Ld);
    for (int p = 0; p < Ld; ++p) c.truth[p] = t[(p + off) % Ld];
    // oriented query (= R) is what the map refers to when the strand is found correctly
    const bool do_rc = U(rng) < 0.5;
    if (force_rc >= 0 ? force_rc == 1 : do_rc) {
        c.query = rc(R);
        c.strand = '-';
    } else {
        c.query = R;
        c.strand = '+';
    }
    return c;
}

static void run_sim(const AlignOpts& o, int reps) {
    std::printf("== Part a: simulated pairs (ancestor 16.5 kb vs descendant; %d replicates per row)\n", reps);
    std::printf("%-5s %-4s %7s %8s %8s %8s %8s %8s %8s %8s %8s %6s %6s\n", "sub", "inv", "strand", "mapped", "hom_map",
                "exact", "within10", "inv_map", "ident", "ms_mean", "ms_max", "k", "segs");
    std::mt19937_64 rng(20261219);
    for (int inv = 0; inv < 2; ++inv)
        for (double sub : {0.01, 0.05, 0.1, 0.2, 0.3}) {
            int strand_ok = 0;
            double s_map = 0, s_hom = 0, s_exact = 0, s_w10 = 0, s_inv = 0, s_id = 0, t_sum = 0, t_max = 0;
            int n_ok = 0, ksum = 0, segsum = 0;
            for (int rep = 0; rep < reps; ++rep) {
                SimCase c = simulate(rng, 16500, sub, inv);
                double t0 = now();
                PairAln a = align_circular(c.ref, c.query, o);
                double dt = now() - t0;
                t_sum += dt;
                t_max = std::max(t_max, dt);
                char what[64];
                std::snprintf(what, sizeof what, "sim sub=%.2f inv=%d rep=%d", sub, inv, rep);
                check_invariants(a, (int)c.ref.size(), (int)c.query.size(), what);
                if (!a.ok || a.strand != c.strand) continue;
                ++strand_ok;
                const int Lq = (int)c.query.size(), Lr = (int)c.ref.size();
                long long mapped = 0, hom = 0, hom_mapped = 0, exact = 0, w10 = 0, invn = 0, inv_mapped = 0;
                for (int p = 0; p < Lq; ++p) {
                    int tr = c.truth[p], m = a.qmap[p];
                    if (tr >= 0) ++hom;
                    if (tr == -2) ++invn;
                    if (m < 0) continue;
                    ++mapped;
                    if (tr >= 0) ++hom_mapped;
                    if (tr == -2) ++inv_mapped;
                    if (tr == m) ++exact;
                    if (tr >= 0 && cdist(tr, m, Lr) <= 10) ++w10;
                }
                ++n_ok;
                s_map += (double)mapped / Lq;
                s_hom += (double)hom_mapped / hom;
                s_exact += mapped ? (double)exact / mapped : 0;
                s_w10 += mapped ? (double)w10 / mapped : 0;
                s_inv += invn ? (double)inv_mapped / invn : 0;
                s_id += a.identity;
                ksum += a.k_used;
                segsum += a.segments;
            }
            const double n = std::max(1, n_ok);
            std::printf("%-5.2f %-4s %3d/%-3d %8.4f %8.4f %8.4f %8.4f %8s %8.4f %8.2f %8.2f %6.1f %6.0f\n", sub,
                        inv ? std::to_string(g_inv_len).c_str() : "no", strand_ok, reps, s_map / n, s_hom / n, s_exact / n, s_w10 / n,
                        inv ? std::to_string(s_inv / n).substr(0, 6).c_str() : "-", s_id / n, 1000 * t_sum / reps,
                        1000 * t_max, (double)ksum / n, segsum / n);
            CHECK(strand_ok == reps, "sim sub=%.2f inv=%d: strand found in %d/%d", sub, inv, strand_ok, reps);
        }
}

// Mutated copy of x: substitutions at rate sub(i) (i = ancestral position), short indels
// (1-4 bp) at rate 0.1 * sub(i); truth[p] = ancestral position of output base p (-1 inserted).
template <class Rate>
static std::string mutate(std::mt19937_64& rng, const std::string& x, Rate sub, std::vector<int>& truth) {
    pandia::uniform_real_distribution<double> U(0, 1);
    const char* B = "ACGT";
    std::string y;
    truth.clear();
    for (int i = 0; i < (int)x.size(); ++i) {
        const double s = sub(i);
        if (U(rng) < 0.1 * s) {
            const int len = 1 + (int)(rng() % 4);
            if (U(rng) < 0.5) {
                for (int z = 0; z < len; ++z) {
                    y.push_back(B[rng() % 4]);
                    truth.push_back(-1);
                }
            } else {
                i += len - 1;
                continue;
            }
        }
        char c = x[i];
        if (U(rng) < s) {
            char e;
            do e = B[rng() % 4];
            while (e == c);
            c = e;
        }
        y.push_back(c);
        truth.push_back(i);
    }
    return y;
}

static std::string random_dna(std::mt19937_64& rng, int n) {
    std::string x(n, 'A');
    for (char& c : x) c = "ACGT"[rng() % 4];
    return x;
}

// Long indels away from the circular junction (a duplicated control region, 6-8 kb): the chain
// must cross the indel in one link. With max_gap 5000 it hopped through chance anchors inside
// the inserted sequence and lost up to ~2 kb of homologous bases next to it (13-18% of them).
// Three layouts: a random insertion in the query, in the ref (a deletion in the query), and
// one in each at different places (equal lengths, so the length difference does not widen the
// allowed link). >= 98% of the homologous query bases must be mapped and >= 97% mapped
// correctly (the rest: equivalent placements of the short indels).
static void run_long_indels(const AlignOpts& o) {
    std::printf("\n== long indels (14 kb + random insertion(s); homologous query bases mapped / correct)\n");
    std::mt19937_64 rng(42);
    for (int ins : {6000, 8000})
        for (double sub : {0.03, 0.15})
            for (int pos : {3000, 9500}) {
                const std::string base = random_dna(rng, 14000);
                std::vector<int> t0;
                const std::string y = mutate(rng, base, [&](int) { return sub; }, t0);
                const int posr = (pos + 5000) % 14000;  // the ref's insertion in the third layout
                std::printf("%-5d at %5d sub %.2f:", ins, pos, sub);
                for (int layout = 0; layout < 3; ++layout) {
                    const bool in_q = layout != 1, in_r = layout != 0;
                    const int pr = layout == 1 ? pos : posr;
                    const std::string r = in_r ? base.substr(0, pr) + random_dna(rng, ins) + base.substr(pr) : base;
                    std::string q = y;
                    std::vector<int> t = t0;  // ancestral position of each query base
                    if (in_q) {
                        q = y.substr(0, pos) + random_dna(rng, ins) + y.substr(pos);
                        t.assign(t0.begin(), t0.begin() + pos);
                        t.insert(t.end(), ins, -1);
                        t.insert(t.end(), t0.begin() + pos, t0.end());
                    }
                    char what[96];
                    std::snprintf(what, sizeof what, "long indel layout %d, %d at %d, sub %.2f", layout, ins, pos, sub);
                    PairAln a = align_circular(r, q, o);
                    check_invariants(a, (int)r.size(), (int)q.size(), what);
                    long long hom = 0, hm = 0, hc = 0;
                    for (size_t p = 0; p < q.size() && a.ok; ++p)
                        if (t[p] >= 0) {
                            ++hom;
                            hm += a.qmap[p] >= 0;
                            hc += a.qmap[p] == (in_r && t[p] >= pr ? t[p] + ins : t[p]);
                        }
                    const double fm = hom ? (double)hm / hom : 0, fc = hom ? (double)hc / hom : 0;
                    std::printf("  %s %.4f / %.4f", layout == 0 ? "query" : layout == 1 ? "ref" : "both", fm, fc);
                    CHECK(a.ok && a.strand == '+' && fm >= 0.98 && fc >= 0.97, "%s: %.4f / %.4f", what, fm, fc);
                }
                std::printf("\n");
            }
}

// Close pair (background divergence b) with one fast-evolving 1-kb region (rate h, like a
// control region): the adaptive clean-up must keep it (it dropped 75-96% of the region at
// b 0.01, h 0.25-0.30), while short chance stretches (a 200-bp inversion) must still be
// dropped. Averages over 3 replicates: region mapped >= 0.85; inversion mapped <= 0.05.
static void run_hypervariable(const AlignOpts& o) {
    std::printf("\n== close pairs with a hypervariable 1-kb region / a 200-bp inversion\n");
    std::mt19937_64 rng(1);
    for (double b : {0.01, 0.02})
        for (double h : {0.25, 0.3}) {
            double sm = 0, sc = 0, si = 0;
            const int reps = 3;
            for (int rep = 0; rep < reps; ++rep) {
                const std::string x = random_dna(rng, 16500);
                std::vector<int> t;
                const std::string y = mutate(rng, x, [&](int i) { return i >= 8000 && i < 9000 ? h : b; }, t);
                PairAln a = align_circular(x, y, o);
                check_invariants(a, (int)x.size(), (int)y.size(), "hypervariable region");
                long long hv = 0, hm = 0, hc = 0;
                for (size_t p = 0; p < y.size() && a.ok; ++p)
                    if (t[p] >= 8000 && t[p] < 9000) {
                        ++hv;
                        hm += a.qmap[p] >= 0;
                        hc += a.qmap[p] == t[p];
                    }
                sm += (double)hm / std::max(1LL, hv);
                sc += (double)hc / std::max(1LL, hv);
                // 200-bp inversion in a pair at divergence b (substitutions only)
                std::vector<int> t2;
                std::string z = mutate(rng, x, [&](int) { return 0.0; }, t2);
                pandia::uniform_real_distribution<double> U(0, 1);
                for (char& c : z)
                    if (U(rng) < b) c = c == 'A' ? 'C' : c == 'C' ? 'G' : c == 'G' ? 'T' : 'A';
                z.replace(3000, 200, rc(z.substr(3000, 200)));
                PairAln ai = align_circular(x, z, o);
                check_invariants(ai, (int)x.size(), (int)z.size(), "200-bp inversion");
                long long im = 0;
                for (int p = 3000; p < 3200 && ai.ok; ++p) im += ai.qmap[p] >= 0;
                si += im / 200.0;
            }
            sm /= reps;
            sc /= reps;
            si /= reps;
            std::printf("b %.2f h %.2f: region mapped %.3f (correct %.3f); 200-bp inversion mapped %.3f\n", b, h, sm,
                        sc, si);
            CHECK(sm >= 0.85, "hypervariable region b %.2f h %.2f: only %.3f mapped", b, h, sm);
            CHECK(si <= 0.05, "200-bp inversion at b %.2f: %.3f mapped", b, si);
        }
}

// Circular junction: rotations 0, 1, L/2, L-1 (both strands) of a close descendant; at most 10
// mapped bases more than 10 bp off (an indel can have equivalent placements; rotation 0 '-'
// has 6 such bases near query 4130, far from the junction, since the adaptive clean-up's floor
// clean_adapt_floor keeps a 6-bp stretch shifted by 12 bp), > 99% of the homologous bases must be mapped, and both ends
// of the oriented query must be mapped correctly.
static void run_junction(const AlignOpts& o) {
    std::printf("\n== circular junction (descendant at 0.02 subst./site, fixed rotations)\n");
    std::mt19937_64 rng(99);
    for (int off : {0, 1, 8000, 16999})
        for (int st = 0; st < 2; ++st) {
            std::mt19937_64 r2(rng());
            SimCase c = simulate(r2, 16500, 0.02, false, off, st);
            PairAln a = align_circular(c.ref, c.query, o);
            const int Lq = (int)c.query.size();
            check_invariants(a, (int)c.ref.size(), Lq, "junction");
            long long wrong = 0, far = 0, hom = 0, hom_mapped = 0;
            for (int p = 0; p < Lq && a.ok; ++p) {
                if (c.truth[p] >= 0) {
                    ++hom;
                    hom_mapped += a.qmap[p] >= 0;
                }
                if (a.qmap[p] >= 0 && a.qmap[p] != c.truth[p]) {
                    ++wrong;  // mostly equivalent placements of an indel
                    // (an inserted base aligned to a deleted ref base next to it is not counted)
                    if (c.truth[p] >= 0 && cdist(a.qmap[p], c.truth[p], (long long)c.ref.size()) > 10) {
                        if (++far <= 5)
                            std::printf("  far: query %d -> ref %d, true ref %d (L %d / %zu)\n", p, a.qmap[p], c.truth[p], Lq,
                                        c.ref.size());
                    }
                }
            }
            const bool ends = a.ok && (c.truth[0] < 0 || a.qmap[0] == c.truth[0]) &&
                              (c.truth[Lq - 1] < 0 || a.qmap[Lq - 1] == c.truth[Lq - 1]);
            std::printf("rotation %5d strand %c: ok=%d strand=%c homologous mapped %.4f, wrong %lld (> 10 bp: %lld), "
                        "ends ok %d\n",
                        off, c.strand, a.ok, a.strand, hom ? (double)hom_mapped / hom : 0.0, wrong, far, ends);
            CHECK(a.ok && a.strand == c.strand && ends && (double)hom_mapped / hom > 0.99 && far <= 10,
                  "junction rotation %d strand %c", off, c.strand);
        }
}

// Edge cases: unrelated sequences, identical sequences, a block of Ns, short sequences.
static void run_edges(const AlignOpts& o) {
    std::printf("\n== edge cases\n");
    std::mt19937_64 rng(5);
    pandia::uniform_int_distribution<int> base(0, 3);
    auto rnd = [&](int n) {
        std::string x(n, 'A');
        for (char& c : x) c = "ACGT"[base(rng)];
        return x;
    };
    const std::string x = rnd(16500), y = rnd(16500);
    PairAln a = align_circular(x, y, o);
    std::printf("unrelated: ok=%d aligned=%.4f identity=%.4f votes=%d\n", a.ok, a.aligned_frac, a.identity, a.votes);
    CHECK(!a.ok || a.aligned_frac < 0.05, "unrelated sequences aligned");
    a = align_circular(x, x.substr(7000) + x.substr(0, 7000), o);
    check_invariants(a, 16500, 16500, "identical");
    bool exact = a.ok && a.strand == '+';
    for (int p = 0; p < 16500 && exact; ++p) exact = a.qmap[p] == (p + 7000) % 16500;
    std::printf("identical (rotated): ok=%d aligned=%.4f identity=%.4f exact=%d\n", a.ok, a.aligned_frac, a.identity,
                exact);
    CHECK(exact && a.identity == 1.0, "identical sequences");
    std::string z = x;
    for (int p = 3000; p < 3500; ++p) z[p] = 'N';
    a = align_circular(x, rc(z), o);
    check_invariants(a, 16500, 16500, "N block");
    long long wrong = 0;
    for (int p = 0; p < 16500 && a.ok; ++p)
        if (a.qmap[p] >= 0 && a.qmap[p] != p) ++wrong;  // oriented query = revcomp(rc(z)) = z
    std::printf("500 N (reverse strand): ok=%d strand=%c aligned=%.4f identity=%.4f wrong=%lld\n", a.ok, a.strand,
                a.aligned_frac, a.identity, wrong);
    CHECK(a.ok && a.strand == '-' && wrong == 0 && a.aligned_frac > 0.96, "N block");
    a = align_circular(x.substr(0, 50), x.substr(0, 50), o);
    std::printf("50 bp: ok=%d\n", a.ok);
    // thread safety and determinism: 4 threads aligning the same pairs (first use of a new
    // scoring scheme, so the clean-up models are calibrated concurrently)
    {
        AlignOpts o2 = o;
        o2.mismatch -= 1;  // a scoring scheme not calibrated yet
        std::mt19937_64 r3(11);
        std::vector<SimCase> cases;
        for (int i = 0; i < 4; ++i) cases.push_back(simulate(r3, 16500, 0.05 * (i + 1), i == 2));
        std::vector<PairAln> single;
        std::vector<std::vector<PairAln>> multi(4);
        std::vector<std::thread> th;
        for (int t = 0; t < 4; ++t)
            th.emplace_back([&, t] {
                for (int i = 0; i < 4; ++i) multi[t].push_back(align_circular(cases[(i + t) % 4].ref, cases[(i + t) % 4].query, o2));
            });
        for (auto& thr : th) thr.join();
        for (int i = 0; i < 4; ++i) single.push_back(align_circular(cases[i].ref, cases[i].query, o2));
        bool same = true;
        for (int t = 0; t < 4; ++t)
            for (int i = 0; i < 4; ++i) same = same && multi[t][i].qmap == single[(i + t) % 4].qmap;
        std::printf("4 threads, same results as 1 thread: %d\n", same);
        CHECK(same, "threads");
    }
    a = align_circular("", x, o);
    CHECK(!a.ok, "empty ref");
}

// ------------------------------------------------------------------------------------------
// Part b: real pairs.

struct Truth {
    long long length, offset;
    int rc;
    std::vector<std::pair<long long, long long>> inv;
};

static std::map<std::string, std::string> read_fasta_map(const std::string& path) {
    std::map<std::string, std::string> m;
    std::ifstream in(path);
    std::string line, name;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            std::istringstream ss(line.substr(1));
            ss >> name;
            m[name];
        } else
            m[name] += line;
    }
    for (auto& kv : m) kv.second = acgtn(kv.second);
    return m;
}

static std::map<std::string, Truth> read_truth(const std::string& path) {
    std::map<std::string, Truth> m;
    std::ifstream in(path);
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        std::string name, inv;
        Truth t;
        ss >> name >> t.length >> t.offset >> t.rc >> inv;
        if (inv != ".") {
            std::istringstream is(inv);
            std::string seg;
            while (std::getline(is, seg, ';')) {
                size_t d = seg.find('-');
                t.inv.emplace_back(std::stoll(seg.substr(0, d)), std::stoll(seg.substr(d + 1)));
            }
        }
        m[name] = t;
    }
    return m;
}

// Is position p of the sequence as given (input) inside a partial inversion?
// input = rotate(orig', offset) (rc = 0) or revcomp of it (rc = 1).
static bool input_inverted(const Truth& t, long long p) {
    long long L = t.length;
    long long o = t.rc ? (L - 1 - p + t.offset) % L : (p + t.offset) % L;
    for (auto& s : t.inv)
        if (o >= s.first && o < s.second) return true;
    return false;
}

static void run_pairs(const AlignOpts& o, const std::string& pairs, const std::string& bench) {
    std::printf("\n== Part b: real pairs (%s)\n", pairs.c_str());
    std::printf("%-30s %-12s %-12s %6s %3s %3s %6s %7s %7s %6s %4s %6s %5s %7s %5s %4s %s\n", "case/label", "ref", "query",
                "D", "st", "tru", "fo_st", "aligned", "ident", "ms", "k", "votes", "anch", "fo_diff", "fo_d0", "bd",
                "extra");
    std::ifstream in(pairs);
    std::string line;
    std::getline(in, line);
    std::map<std::string, std::map<std::string, std::string>> seqs;
    std::map<std::string, std::map<std::string, Truth>> truths;
    // random sample summary by D bin
    struct Bin {
        int n = 0, ok = 0, strand_truth = 0, strand_fo = 0, fo_cmp = 0, fo_close = 0, anch_n = 0, anch_ok = 0;
        double af = 0, id = 0, t = 0, tmax = 0;
    };
    std::map<int, Bin> bins;
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        std::string cs, rn, qn, lab, D, fs, fq, fv, fk, fd;
        std::getline(ss, cs, '\t');
        std::getline(ss, rn, '\t');
        std::getline(ss, qn, '\t');
        std::getline(ss, lab, '\t');
        std::getline(ss, D, '\t');
        std::getline(ss, fs, '\t');
        std::getline(ss, fq, '\t');
        std::getline(ss, fv, '\t');
        std::getline(ss, fk, '\t');
        std::getline(ss, fd, '\t');
        if (!seqs.count(cs)) {
            seqs[cs] = read_fasta_map(bench + "/" + cs + "/input.fasta");
            truths[cs] = read_truth(bench + "/" + cs + "/man.truth.tsv");
        }
        const std::string& R = seqs[cs][rn];
        const std::string& Q = seqs[cs][qn];
        const Truth &tr = truths[cs][rn], &tq = truths[cs][qn];
        const int Lr = (int)R.size(), Lq = (int)Q.size();
        double t0 = now();
        PairAln a = align_circular(R, Q, o);
        double dt = now() - t0;
        check_invariants(a, Lr, Lq, (cs + "/" + lab).c_str());
        const char truth_strand = (tr.rc ^ tq.rc) ? '-' : '+';
        // Consistency with kmers.frame_offset, whose q0 is the diagonal of one anchor (the one
        // of the winning bins nearest to ref 0, fo_d0 bp away):
        //  anchor_ok: the map contains that anchor (within 3 bp);
        //  fo_diff  : |q0 implied by the map - fo q0|, the map's q0 being extrapolated from the
        //             mapped ref coordinate nearest to 0 (bd bp away). Meaningful when both
        //             extrapolations are short (fo_d0, bd <= 30).
        long long fo_diff = -1, bd = -1;
        int anchor_ok = -1;
        if (a.ok && fs != "NA" && fs[0] == a.strand) {
            const long long fq0 = std::stoll(fq), d0 = std::stoll(fd);
            const long long qa1 = (fq0 + d0) % Lq, ra1 = d0 % Lr;             // anchor before L/2
            const long long qa2 = ((fq0 - d0) % Lq + Lq) % Lq, ra2 = (Lr - d0) % Lr;  // after
            anchor_ok = (a.qmap[qa1] >= 0 && cdist(a.qmap[qa1], ra1, Lr) <= 3) ||
                        (a.qmap[qa2] >= 0 && cdist(a.qmap[qa2], ra2, Lr) <= 3);
            long long best = -1;
            for (int p = 0; p < Lq; ++p)
                if (a.qmap[p] >= 0) {
                    long long d = cdist(a.qmap[p], 0, Lr);
                    if (best < 0 || d < bd) {
                        best = p;
                        bd = d;
                    }
                }
            if (best >= 0) {
                long long c = a.qmap[best];
                long long e = c <= Lr / 2 ? c : c - Lr;  // signed ref distance from 0
                long long q0 = ((best - e) % Lq + Lq) % Lq;
                fo_diff = cdist(q0, fq0, Lq);
            }
        }
        // inversions: fraction of inverted query bases mapped; fraction of inverted ref bases used
        std::string extra;
        if (a.ok && (!tq.inv.empty() || !tr.inv.empty())) {
            long long qi = 0, qim = 0, qn_ = 0, qnm = 0, ri = 0, rim = 0;
            for (int p = 0; p < Lq; ++p) {
                long long ip = a.strand == '+' ? p : Lq - 1 - p;  // input position
                bool inv = input_inverted(tq, ip);
                bool m = a.qmap[p] >= 0;
                (inv ? qi : qn_) += 1;
                (inv ? qim : qnm) += m;
            }
            std::vector<char> used(Lr, 0);
            for (int p = 0; p < Lq; ++p)
                if (a.qmap[p] >= 0) used[a.qmap[p]] = 1;
            for (int r = 0; r < Lr; ++r)
                if (input_inverted(tr, r)) {
                    ++ri;
                    rim += used[r];
                }
            char buf[200];
            std::snprintf(buf, sizeof buf, "q_inv_mapped=%lld/%lld q_rest_mapped=%.4f r_inv_used=%lld/%lld", qim, qi,
                          qn_ ? (double)qnm / qn_ : 0.0, rim, ri);
            extra = buf;
        }
        if (lab != "random") {
            std::printf("%-30s %-12s %-12s %6.3f %3c %3c %6s %7.4f %7.4f %6.1f %4d %6d %5d %7lld %5s %4lld %s\n",
                        (cs.substr(4, 14) + "/" + lab).c_str(), rn.c_str(), qn.c_str(), std::stod(D),
                        a.ok ? a.strand : '?', truth_strand, fs.c_str(), a.aligned_frac, a.identity, 1000 * dt,
                        a.k_used, a.votes, anchor_ok, fo_diff, fd.c_str(), bd, extra.c_str());
        } else {
            double d = std::stod(D);
            int b = d < 0.2 ? 0 : d < 0.25 ? 1 : d < 0.28 ? 2 : d < 0.3 ? 3 : 4;
            Bin& x = bins[b];
            ++x.n;
            x.t += dt;
            x.tmax = std::max(x.tmax, dt);
            if (!a.ok) continue;
            ++x.ok;
            x.strand_truth += a.strand == truth_strand;
            x.strand_fo += fs != "NA" && fs[0] == a.strand;
            x.af += a.aligned_frac;
            x.id += a.identity;
            if (anchor_ok >= 0) {
                ++x.anch_n;
                x.anch_ok += anchor_ok;
            }
            if (fo_diff >= 0 && bd <= 30 && std::stoll(fd) <= 30) {
                ++x.fo_cmp;
                x.fo_close += fo_diff <= 10;
            }
            if (g_verbose)
                std::printf("  random %-12s %-12s D=%.3f st=%c truth=%c fo=%s aligned=%.4f ident=%.4f ms=%.1f anchor_ok=%d "
                            "fo_diff=%lld fo_d0=%s bd=%lld\n",
                            rn.c_str(), qn.c_str(), d, a.strand, truth_strand, fs.c_str(), a.aligned_frac, a.identity,
                            1000 * dt, anchor_ok, fo_diff, fd.c_str(), bd);
        }
    }
    if (!bins.empty()) {
        std::printf("\nrandom sarcopterygii pairs by Mash distance (k=auto):\n");
        std::printf("%-12s %4s %4s %9s %9s %8s %8s %10s %14s %8s %8s\n", "D", "n", "ok", "st=truth", "st=fo", "aligned",
                    "ident", "anchor_ok", "fo_diff<=10(*)", "ms_mean", "ms_max");
        const char* lab[] = {"<0.20", "0.20-0.25", "0.25-0.28", "0.28-0.30", ">=0.30"};
        for (auto& kv : bins) {
            Bin& x = kv.second;
            double n = std::max(1, x.ok);
            std::printf("%-12s %4d %4d %9d %9d %8.4f %8.4f %6d/%-3d %10d/%-3d %8.2f %8.2f\n", lab[kv.first], x.n, x.ok,
                        x.strand_truth, x.strand_fo, x.af / n, x.id / n, x.anch_ok, x.anch_n, x.fo_close, x.fo_cmp,
                        1000 * x.t / x.n, 1000 * x.tmax);
        }
        std::printf("(*) pairs where both the map and frame_offset extrapolate <= 30 bp from ref 0\n");
    }
}

// ------------------------------------------------------------------------------------------
// align_motif

static void run_motif() {
    std::printf("\n== align_motif\n");
    std::mt19937_64 rng(7);
    pandia::uniform_int_distribution<int> base(0, 3);
    std::string ref(16000, 'A');
    for (char& c : ref) c = "ACGT"[base(rng)];
    const int Lr = (int)ref.size();
    AlignOpts o;
    for (int pos : {5000, 15990, 0}) {
        std::string m;
        for (int i = 0; i < 40; ++i) m.push_back(ref[(pos + i) % Lr]);
        m[10] = m[10] == 'A' ? 'C' : 'A';  // one mismatch
        m.erase(25, 1);                    // one deletion
        long long p = -1, sc = 0;
        char st = '?';
        bool ok = align_motif(ref, m, p, st, sc, o);
        std::printf("motif +  at %5d: ok=%d strand=%c pos=%lld score=%lld\n", pos, ok, st, p, sc);
        CHECK(ok && st == '+' && p == pos, "motif + at %d -> %lld %c", pos, p, st);
        ok = align_motif(ref, rc(m), p, st, sc, o);
        // '-': pos = ref base aligned to the motif's first base read on the reverse strand =
        // the last ref base of the hit = pos + 39 (the motif's last base).
        std::printf("motif -  at %5d: ok=%d strand=%c pos=%lld score=%lld (expect %d)\n", pos, ok, st, p, sc,
                    (pos + 39) % Lr);
        CHECK(ok && st == '-' && p == (pos + 39) % Lr, "motif - at %d -> %lld %c", pos, p, st);
    }
    // internal Ns score 0 (review of 0.2.0-dev: a 60-bp homolog with 20 internal Ns scored 4
    // when N counted as a mismatch, and --start motif rejected it as not above chance)
    {
        std::string m = ref.substr(7000, 60);
        for (int i = 20; i < 40; ++i) m[i] = 'N';
        long long p = -1, sc = 0;
        char st = '?';
        bool ok = align_motif(ref, m, p, st, sc, o);
        std::printf("motif with 20 internal Ns: ok=%d strand=%c pos=%lld score=%lld (expect 7000, 40)\n", ok, st, p,
                    sc);
        CHECK(ok && st == '+' && p == 7000 && sc == 40, "motif with Ns -> %lld %c score %lld", p, st, sc);
    }
}

// ------------------------------------------------------------------------------------------

int main(int argc, char** argv) {
    AlignOpts o;
    bool sim = false, motif = false;
    int reps = 5;
    std::string pairs, bench = std::getenv("PANDIA_BENCH_RUNS") ? std::getenv("PANDIA_BENCH_RUNS") : "../bench_runs/full_v3";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() { return std::string(argv[++i]); };
        if (a == "--sim") sim = true;
        else if (a == "-v") g_verbose = true;
        else if (a == "--motif") motif = true;
        else if (a == "--reps") reps = std::stoi(next());
        else if (a == "--inv-len") g_inv_len = std::stoi(next());
        else if (a == "--ins-len") g_ins_len = std::stoi(next());
        else if (a == "--pairs") pairs = next();
        else if (a == "--bench") bench = next();
        else if (a == "--min-votes") o.min_votes = std::stoi(next());
        else if (a == "--ks") {
            o.ks.clear();
            std::istringstream ss(next());
            std::string x;
            while (std::getline(ss, x, ',')) o.ks.push_back(std::stoi(x));
        } else if (a == "--chain-ks") {
            o.chain_ks.clear();
            std::istringstream ss(next());
            std::string x;
            while (std::getline(ss, x, ',')) o.chain_ks.push_back(std::stoi(x));
        } else if (a == "--gap-ks") {
            o.gap_ks.clear();
            std::istringstream ss(next());
            std::string x;
            while (std::getline(ss, x, ',')) o.gap_ks.push_back(std::stoi(x));
        } else if (a == "--gap-depth") o.gap_depth = std::stoi(next());
        else if (a == "--gap-cap") o.chain_gap_cap = std::stod(next());
        else if (a == "--gap-scale") o.chain_gap_scale = std::stod(next());
        else if (a == "--max-gap") o.max_gap = std::stoi(next());
        else if (a == "--switch") o.clean_switch = std::stod(next());
        else if (a == "--floor") o.clean_floor_sub = std::stod(next());
        else if (a == "--adapt") o.clean_adapt = std::stod(next());
        else if (a == "--adapt-floor") o.clean_adapt_floor = std::stod(next());
        else if (a == "--adapt-run") o.clean_adapt_max_run = std::stoll(next());
        else if (a == "--band-threshold") o.band_threshold = std::stoll(next());
        else if (a == "--band-pad") o.band_pad = std::stoi(next());
        else if (a == "--scores") {  // match,mismatch,open,ext
            std::sscanf(next().c_str(), "%d,%d,%d,%d", &o.match, &o.mismatch, &o.gap_open, &o.gap_ext);
        } else {
            std::fprintf(stderr, "unknown option %s\n", a.c_str());
            return 2;
        }
    }
    if (!sim && !motif && pairs.empty()) sim = motif = true;
    if (sim) run_sim(o, reps);
    if (!pairs.empty()) run_pairs(o, pairs, bench);
    if (sim) run_junction(o);
    if (sim) run_edges(o);
    if (sim) run_long_indels(o);
    if (sim) run_hypervariable(o);
    if (motif) run_motif();
    std::printf("\n%s (%d failure(s))\n", g_fail ? "FAILED" : "OK", g_fail);
    return g_fail ? 1 : 0;
}
