// End-to-end tests of the pipeline (src/pipeline.cpp) on simulated circular genomes with a known
// homology to their ancestor: every output must start at the same ancestral position, in the
// same orientation relative to the ancestor, in every --start mode; plus check_prefix, the
// components / --no-components paths and the output files.
//
// build and run: make test   (no arguments; exit status 1 on failure)
#include <unistd.h>

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "pipeline.hpp"
#include "rng.hpp"
#include "seqio.hpp"
#include "util.hpp"

using namespace pandia;
namespace fs = std::filesystem;

static int g_fail = 0;
#define CHECK(cond, ...)                                    \
    do {                                                    \
        if (!(cond)) {                                      \
            ++g_fail;                                       \
            std::fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            std::fprintf(stderr, __VA_ARGS__);              \
            std::fprintf(stderr, "\n");                     \
        }                                                   \
    } while (0)

struct Sim {
    std::string name, seq;
    std::vector<int> anc;  // ancestral coordinate of every input position (-1: inserted base)
    bool rc = false;       // input is the reverse complement of the (rotated) descendant
};

static std::mt19937_64 rng(12345);
static const char* ACGT = "ACGT";

static std::string random_seq(size_t n) {
    std::string s(n, 'A');
    for (auto& c : s) c = ACGT[rng() % 4];
    return s;
}

// Descendant of `anc` with substitutions (rate sub), short indels (rate sub/10), rotated by a
// random offset and reverse-complemented if rc.
static Sim descend(const std::string& name, const std::string& anc, double sub, bool rc) {
    pandia::uniform_real_distribution<double> U(0, 1);
    std::string s;
    std::vector<int> a;
    for (size_t i = 0; i < anc.size(); ++i) {
        double u = U(rng);
        if (u < sub / 20) continue;  // deletion of one base
        if (u < sub / 10) {          // insertion of 1-3 bases before i
            int l = 1 + (int)(rng() % 3);
            for (int t = 0; t < l; ++t) {
                s += ACGT[rng() % 4];
                a.push_back(-1);
            }
        }
        char c = anc[i];
        if (U(rng) < sub) c = ACGT[(std::string(ACGT).find(c) + 1 + rng() % 3) % 4];
        s += c;
        a.push_back((int)i);
    }
    long long r = (long long)(rng() % s.size());
    s = rotate(s, r);
    std::vector<int> ar(a.size());
    for (size_t i = 0; i < a.size(); ++i) ar[i] = a[(i + r) % a.size()];
    Sim out{name, s, ar, rc};
    if (rc) {
        out.seq = revcomp(s);
        std::reverse(out.anc.begin(), out.anc.end());
    }
    return out;
}

static int circ(long long a, long long b, long long L) {
    long long d = ((a - b) % L + L) % L;
    return (int)std::min(d, L - d);
}

// Descendant of `anc` with substitutions only: rate sub outside the windows [w - 30, w + 30] of
// `quiet`, and exactly the substitutions listed in `forced`; rotated so that its input 0 is
// ancestral position rot, reverse-complemented if rc.
static Sim descend_subst(const std::string& name, const std::string& anc, double sub, const std::vector<int>& quiet,
                         const std::vector<int>& forced, long long rot, bool rc) {
    pandia::uniform_real_distribution<double> U(0, 1);
    const long long L = (long long)anc.size();
    std::string s = anc;
    auto mutate = [&](long long i) { s[i] = ACGT[(std::string(ACGT).find(s[i]) + 1 + rng() % 3) % 4]; };
    for (long long i = 0; i < L; ++i) {
        bool q = false;
        for (int w : quiet) q = q || circ(i, w, L) <= 30;
        if (!q && U(rng) < sub) mutate(i);
    }
    for (int f : forced) mutate(f);
    std::vector<int> a(L);
    for (long long i = 0; i < L; ++i) a[i] = (int)((i + rot) % L);
    Sim out{name, rotate(s, rot), a, rc};
    if (rc) {
        out.seq = revcomp(out.seq);
        std::reverse(out.anc.begin(), out.anc.end());
    }
    return out;
}

static void write_fa(const std::string& path, const std::vector<Sim>& v) {
    std::ofstream fh(path);
    for (const auto& s : v) fh << ">" << s.name << " simulated\n" << s.seq << "\n";
}

// Ancestral coordinate and orientation of every output start; checks that they agree.
static void check_consistent(const std::vector<Sim>& sims, const std::vector<SeqResult>& res, long long LA,
                             const char* what, int tol = 10, long long expect_anc = -1, int expect_orient = 0) {
    std::vector<long long> pos;
    std::vector<int> orient;
    for (size_t i = 0; i < sims.size(); ++i) {
        const auto& r = res[i];
        CHECK(r.placed, "%s: %s not placed (%s)", what, r.name.c_str(), r.note.c_str());
        if (!r.placed) continue;
        // ancestral coordinate of the output's first base (nearest non-inserted base)
        const auto& A = sims[i].anc;
        long long L = (long long)A.size(), c = r.cut, a = -1;
        for (long long d = 0; d < L && a < 0; ++d) a = A[(c + (r.strand == '+' ? d : -d) + L) % L];
        pos.push_back(a);
        // orientation of the output relative to the ancestor
        orient.push_back(((r.strand == '-') != sims[i].rc) ? -1 : 1);
    }
    if (pos.empty()) return;
    for (size_t i = 0; i < pos.size(); ++i) {
        CHECK(orient[i] == orient[0], "%s: %s orientation %d vs %d", what, sims[i].name.c_str(), orient[i], orient[0]);
        CHECK(circ(pos[i], pos[0], LA) <= tol, "%s: %s starts at ancestral %lld vs %lld", what, sims[i].name.c_str(),
              pos[i], pos[0]);
    }
    if (expect_anc >= 0)
        CHECK(circ(pos[0], expect_anc, LA) <= tol, "%s: start at ancestral %lld, expected %lld", what, pos[0],
              expect_anc);
    if (expect_orient) CHECK(orient[0] == expect_orient, "%s: orientation %d, expected %d", what, orient[0], expect_orient);
}

static std::string slurp(const std::string& p) {
    std::ifstream fh(p);
    std::stringstream ss;
    ss << fh.rdbuf();
    return ss.str();
}

int main() {
    g_verbosity = 0;
    const fs::path dir = fs::temp_directory_path() / ("pandia_cpp_test_" + std::to_string(::getpid()));
    fs::create_directories(dir);
    const std::string anc = random_seq(16000);
    const long long LA = (long long)anc.size();
    std::vector<Sim> sims;
    const double subs[] = {0.01, 0.03, 0.05, 0.08, 0.12, 0.02, 0.15};
    for (int i = 0; i < 7; ++i) sims.push_back(descend("sim" + std::to_string(i), anc, subs[i], i % 2 == 1));
    const std::string fa = (dir / "in.fasta").string();
    write_fa(fa, sims);

    Options o;
    o.threads = 2;

    // --start seed (default)
    {
        ::setenv("PANDIA_DUMP_MAPS", "1", 1);
        auto res = run_pandia(fa, (dir / "seed" / "out").string(), o);
        ::unsetenv("PANDIA_DUMP_MAPS");
        // every coordinate map is circular collinear, like a path through a graph: going along
        // the frame, the mapped founder coordinates increase except for one wrap (the composite
        // map of several relatives' alignments must not cross itself)
        {
            std::ifstream mh((dir / "seed" / "out.maps.tsv").string());
            std::string line;
            int n_maps = 0;
            while (std::getline(mh, line)) {
                std::vector<std::string> f;
                std::stringstream ls(line);
                for (std::string x; std::getline(ls, x, '\t');) f.push_back(x);
                if (f.size() < 7) continue;
                ++n_maps;
                std::vector<long long> m;
                std::stringstream cs(f[6]);
                for (std::string x; std::getline(cs, x, ',');)
                    if (std::stoll(x) >= 0) m.push_back(std::stoll(x));
                int descents = 0;
                for (size_t i = 0; i < m.size(); ++i)
                    descents += m[(i + 1) % m.size()] <= m[i];
                CHECK(m.size() < 2 || descents == 1, "map of %s is not collinear (%d descents)", f[0].c_str(),
                      descents);
            }
            CHECK(n_maps == (int)sims.size(), "seed: %d maps dumped", n_maps);
        }
        CHECK(res.size() == sims.size(), "seed: %zu results", res.size());
        check_consistent(sims, res, LA, "seed");
        for (const char* suf : {".fasta", ".report.tsv", ".tree.nwk", ".order.txt", ".distances.tsv", ".run.json"})
            CHECK(fs::exists((dir / "seed" / "out").string() + suf), "seed: missing output %s", suf);
        // output FASTA: same headers, each record a rotation of its input (or of its revcomp)
        auto out = read_fasta((dir / "seed" / "out.fasta").string());
        CHECK(out.size() == sims.size(), "seed: %zu output records", out.size());
        for (size_t i = 0; i < out.size() && i < sims.size(); ++i) {
            CHECK(out[i].description == sims[i].name + " simulated", "seed: header %s", out[i].description.c_str());
            const std::string x = res[i].strand == '+' ? sims[i].seq : revcomp(sims[i].seq);
            CHECK((x + x).find(out[i].seq) != std::string::npos && out[i].seq.size() == x.size(),
                  "seed: %s output is not a rotation of its input", sims[i].name.c_str());
        }
        const std::string rep = slurp((dir / "seed" / "out.report.tsv").string());
        CHECK(rep.rfind("name\tindex\torder\tlength\tplaced\tstrand\tcut\tidentity\taligned_frac\tpasses\tmin_k\t"
                        "extrapolated_bp\tshared_bp\tinversion_bp\tkmer_cis\tkmer_trans\tkmer_agrees\tcomponent\t"
                        "kmer_start_diff\tnote\n",
                        0) == 0,
              "seed: report header");
        // same result with 1 thread
        Options o1 = o;
        o1.threads = 1;
        auto res1 = run_pandia(fa, (dir / "seed1" / "out").string(), o1);
        for (size_t i = 0; i < res.size(); ++i)
            CHECK(res[i].cut == res1[i].cut && res[i].strand == res1[i].strand && res[i].note == res1[i].note,
                  "threads: %s differs with 1 thread", res[i].name.c_str());
        CHECK(slurp((dir / "seed" / "out.fasta").string()) == slurp((dir / "seed1" / "out.fasta").string()),
              "threads: FASTA differs with 1 thread");
    }
    // --start ref:NAME without snap: NAME keeps its input start and strand
    {
        Options r = o;
        r.start = "ref:sim3";
        r.snap = false;
        auto res = run_pandia(fa, (dir / "ref" / "out").string(), r);
        check_consistent(sims, res, LA, "ref");
        CHECK(res[3].cut == 0 && res[3].strand == '+', "ref: sim3 cut %lld strand %c", res[3].cut, res[3].strand);
    }
    // --start anchor, --order input, --output-order tree
    {
        Options r = o;
        r.start = "anchor";
        r.order = "input";
        r.output_order = "tree";
        auto res = run_pandia(fa, (dir / "anchor" / "out").string(), r);
        check_consistent(sims, res, LA, "anchor");
        CHECK(!fs::exists((dir / "anchor" / "out.tree.nwk")), "anchor: tree written with --order input");
    }
    // --start motif:FASTA: 60 bp of the ancestor at 5000, given reverse-complemented
    {
        const std::string mfa = (dir / "motif.fa").string();
        std::ofstream(mfa) << ">m\n" << revcomp(anc.substr(5000, 60)) << "\n";
        Options r = o;
        r.start = "motif:" + mfa;
        auto res = run_pandia(fa, (dir / "motif" / "out").string(), r);
        // the motif's first base (reverse strand) is ancestral base 5059, read on the minus strand
        check_consistent(sims, res, LA, "motif", 10, 5059, -1);
        // unrelated motifs (random 30-, 60- and 100-mers) must be rejected like Python's
        // "motif does not align to any component founder", not placed at a chance hit
        for (int len : {30, 60, 100}) {
            const std::string rfa = (dir / ("motif_rand" + std::to_string(len) + ".fa")).string();
            std::ofstream(rfa) << ">r\n" << random_seq(len) << "\n";
            r.start = "motif:" + rfa;
            bool threw = false;
            try {
                run_pandia(fa, (dir / "motif_rand" / "out").string(), r);
            } catch (const std::invalid_argument& e) {
                threw = std::string(e.what()) == "motif does not align to any component founder";
            }
            CHECK(threw, "random %d-bp motif accepted", len);
        }
    }
    // Snap with a user-chosen start (--start motif: / ref:) follows Python's _snap exactly: the
    // start stays where it has maximum coverage, even in a 1-bp run of it, and otherwise moves to
    // the NEAREST max-coverage coordinate (no preference for longer runs, which is used only with
    // --start seed). Substitution-only descendants, so ancestral coordinates are exact.
    //   X = 3000: shared by all, but sub0 differs at X - 1 and sub1 at X + 1 (a 1-bp run);
    //   Y = 6000: sub2 differs at Y, sub3 at Y - 1 and sub4 at Y + 2, so the nearest coordinate
    //   shared by all is Y + 1 (1 bp, run of 1), the next one Y - 2 (2 bp, a long run).
    {
        const std::string a2 = random_seq(8000);
        const long long L2 = (long long)a2.size();
        const int X = 3000, Y = 6000;
        std::vector<Sim> v;
        const std::vector<std::vector<int>> forced = {{X - 1}, {X + 1}, {Y}, {Y - 1}, {Y + 2}};
        for (int i = 0; i < 5; ++i)
            v.push_back(descend_subst("sub" + std::to_string(i), a2, 0.02 + 0.01 * i, {X, Y}, forced[i],
                                      i == 0 ? Y : (long long)(rng() % L2), i == 3));
        const std::string fa3 = (dir / "in3.fasta").string();
        write_fa(fa3, v);
        const std::string mfa = (dir / "motif3.fa").string();
        std::ofstream(mfa) << ">m\n" << a2.substr(X, 60) << "\n";
        Options r = o;
        r.start = "motif:" + mfa;
        auto res = run_pandia(fa3, (dir / "motif3" / "out").string(), r);
        check_consistent(v, res, L2, "motif snap (stay in a 1-bp run)", 0, X, 1);
        CHECK(slurp((dir / "motif3" / "out.run.json").string()).find("\"start_snap_bp\": 0,") != std::string::npos,
              "motif snap: the start moved");
        r.start = "ref:sub0";  // sub0's input 0 is ancestral Y
        res = run_pandia(fa3, (dir / "ref3" / "out").string(), r);
        check_consistent(v, res, L2, "ref snap (nearest max-coverage base)", 0, Y + 1, 1);
        CHECK(slurp((dir / "ref3" / "out.run.json").string()).find("\"start_snap_bp\": 1,") != std::string::npos,
              "ref snap: the start did not move by 1 bp");
    }
    // unrelated sequence: founds a component that cannot be tied -> unplaced (exit 2 in the CLI);
    // with --no-components it is left unplaced directly
    {
        std::vector<Sim> v = sims;
        Sim u{"unrelated", random_seq(9000), std::vector<int>(9000, -1), false};
        v.push_back(u);
        const std::string fa2 = (dir / "in2.fasta").string();
        write_fa(fa2, v);
        auto res = run_pandia(fa2, (dir / "comp" / "out").string(), o);
        std::vector<SeqResult> first(res.begin(), res.begin() + sims.size());
        check_consistent(sims, first, LA, "components");
        const auto& r = res.back();
        CHECK(!r.placed, "components: unrelated sequence placed");
        CHECK(r.note.find("founded a new component (no usable alignment") == 0, "components: note '%s'",
              r.note.c_str());
        CHECK(r.note.find("not rotated (no k-mer evidence)") != std::string::npos, "components: note '%s'",
              r.note.c_str());
        Options nc = o;
        nc.components = false;
        auto res2 = run_pandia(fa2, (dir / "nocomp" / "out").string(), nc);
        CHECK(!res2.back().placed && res2.back().note.find("unplaced: no usable alignment") == 0,
              "no-components: note '%s'", res2.back().note.c_str());
    }
    // check_prefix
    {
        bool threw = false;
        try {
            check_prefix(dir.string(), {fa});
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        CHECK(threw, "check_prefix accepted a directory");
        threw = false;
        try {
            check_prefix((dir / "in").string(), {(dir / "in.fasta").string()});
        } catch (const std::invalid_argument& e) {
            threw = std::string(e.what()).find("would overwrite the input file") != std::string::npos;
        }
        CHECK(threw, "check_prefix accepted an output that overwrites the input");
        check_prefix((dir / "new" / "x").string(), {fa});  // must not throw
    }
    // input errors
    {
        const std::string bad = (dir / "dup.fasta").string();
        std::ofstream(bad) << ">a\n" << random_seq(200) << "\n>a\n" << random_seq(200) << "\n";
        bool threw = false;
        try {
            run_pandia(bad, (dir / "dup" / "out").string(), o);
        } catch (const std::invalid_argument& e) {
            threw = std::string(e.what()) == "duplicate sequence names: ['a']";
        }
        CHECK(threw, "duplicate names not rejected with Python's message");
        const std::string shortf = (dir / "short.fasta").string();
        std::ofstream(shortf) << ">s\nACGT\n";
        threw = false;
        try {
            run_pandia(shortf, (dir / "short" / "out").string(), o);
        } catch (const std::invalid_argument& e) {
            threw = std::string(e.what()) == "s: sequence too short (4 bp)";
        }
        CHECK(threw, "short sequence not rejected with Python's message");
    }
    fs::remove_all(dir);
    if (g_fail) {
        std::fprintf(stderr, "test_pipeline: %d check(s) failed\n", g_fail);
        return 1;
    }
    std::printf("test_pipeline: all checks passed\n");
    return 0;
}
