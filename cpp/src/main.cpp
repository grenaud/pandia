// pandia command line (port of src/pandia/cli.py; options per DESIGN.md, "CLI").
#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <string>
#include <vector>

#include "pipeline.hpp"
#include "util.hpp"
#include "version.hpp"

namespace {

const char* const kVersionLine = "pandia " PANDIA_VERSION;

const char* const kUsage =
    "usage: pandia -i FASTA -o PREFIX [-t 4] [-k K] [--sketch S] [--ladder branch|height|mean]\n"
    "              [--order tree|input] [--start seed|anchor|ref:NAME|motif:FASTA] [--no-snap]\n"
    "              [--snap-max 100] [--relatives 4] [--min-identity 0.5] [--min-aligned 0.5]\n"
    "              [--no-components] [--no-conserved-origin] [--start-check-bp 250]\n"
    "              [--output-order input|tree] [-v] [--version] [-h]\n";

const char* const kHelp =
    "\n"
    "Rotate and reverse-complement circular genomes (mitogenomes, plasmids, bacteria) so that they\n"
    "share one start and one orientation, ready for multiple sequence alignment. Self-contained C++\n"
    "implementation of Pandia with an in-house variation graph: the sequences are added one by one,\n"
    "in k-mer guide-tree order, to a graph whose nodes carry sequence and in which every placed\n"
    "sequence is a circular path. Each new sequence is oriented by circular pairwise alignment to\n"
    "its closest placed relatives, aligned to the GRAPH (all variation added so far) between anchors\n"
    "taken from those alignments, and its differences are added to the graph. The start is a graph\n"
    "position projected onto every path, moved to a node shared by the most sequences.\n"
    "\n"
    "options:\n"
    "  -h, --help            show this help message and exit\n"
    "  -i, --input FASTA     multi-FASTA of circular sequences (optionally .gz)\n"
    "  -o, --output PREFIX   output prefix, e.g. out/mito: writes out/mito.fasta, out/mito.report.tsv,\n"
    "                        out/mito.tree.nwk, out/mito.order.txt, out/mito.distances.tsv,\n"
    "                        out/mito.gfa (the graph, GFA 1.0, one P line per sequence in\n"
    "                        the graph: all but those left out with --no-components),\n"
    "                        out/mito.run.json (the directory is created if missing)\n"
    "  -t, --threads N       threads (default 4)\n"
    "  -v, --verbose         debug messages\n"
    "  --version             show program's version number and exit\n"
    "\n"
    "guide tree:\n"
    "  -k, --kmer K          k-mer size for distances (default: automatic)\n"
    "  --sketch S            bottom-s sketch size (default: exact for < 500 kb)\n"
    "  --ladder {branch,height,mean}\n"
    "                        child ordering at each tree node (default: shorter branch first)\n"
    "  --order {tree,input}  order in which sequences are placed (default tree)\n"
    "\n"
    "start position:\n"
    "  --start MODE          seed: start of the first (left-most) sequence, or of the first sequence\n"
    "                        of the largest component if the seed cannot be aligned to the others\n"
    "                        [default]; ref:NAME: start/orientation of sequence NAME; anchor: longest\n"
    "                        stretch shared by the most sequences; motif:FASTA: start of a gene/motif\n"
    "                        (e.g. tRNA-Phe, COX1, dnaA)\n"
    "  --no-snap             do not move the start to the nearest graph node shared by the most\n"
    "                        sequences\n"
    "  --snap-max BP         max bp the start may move in ref:/motif: modes (default 100)\n"
    "  --start-check-bp BP   flag starts that disagree with k-mer evidence from the closest\n"
    "                        relatives by more than BP (default 250)\n"
    "\n"
    "placement (pairwise alignment to the closest relatives, then alignment to the graph):\n"
    "  --relatives R         closest placed sequences each sequence is aligned to for its strand,\n"
    "                        its graph component and the anchors of its graph alignment (default 4)\n"
    "  --min-identity X      minimum identity of a usable alignment (default 0.5)\n"
    "  --min-aligned X       minimum aligned fraction of a usable alignment (default 0.5)\n"
    "  --no-components       leave sequences without a usable alignment unplaced instead of\n"
    "                        founding a new graph component\n"
    "  --no-conserved-origin do not linearize the seed at its most conserved window\n"
    "\n"
    "output:\n"
    "  --output-order {input,tree}\n"
    "                        order of the output FASTA (default input)\n"
    "\n"
    "exit status: 0 on success, 2 if some sequence could not be placed, 1 on error.\n";

struct UsageError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

long long parse_int(const std::string& opt, const std::string& v) {
    errno = 0;
    char* end = nullptr;
    long long x = std::strtoll(v.c_str(), &end, 10);
    if (v.empty() || *end != '\0' || errno)
        throw UsageError("argument " + opt + ": invalid int value: '" + v + "'");
    return x;
}

double parse_float(const std::string& opt, const std::string& v) {
    errno = 0;
    char* end = nullptr;
    double x = std::strtod(v.c_str(), &end);
    if (v.empty() || *end != '\0' || errno)
        throw UsageError("argument " + opt + ": invalid float value: '" + v + "'");
    return x;
}

std::string choice(const std::string& opt, const std::string& v, const std::vector<std::string>& ok) {
    for (const auto& c : ok)
        if (v == c) return v;
    std::string s;
    for (const auto& c : ok) s += (s.empty() ? "'" : ", '") + c + "'";
    throw UsageError("argument " + opt + ": invalid choice: '" + v + "' (choose from " + s + ")");
}

bool ends_with_ci(const std::string& s, const std::string& suf) {
    if (s.size() < suf.size()) return false;
    for (size_t i = 0; i < suf.size(); ++i)
        if (std::tolower((unsigned char)s[s.size() - suf.size() + i]) != suf[i]) return false;
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    using namespace pandia;
    Options o;
    std::string input, output;
    int verbose = 0;
    try {
        std::vector<std::string> args(argv + 1, argv + argc);
        for (size_t a = 0; a < args.size(); ++a) {
            std::string opt = args[a], val;
            bool has_val = false;
            // --opt=value
            if (opt.size() > 2 && opt[0] == '-' && opt[1] == '-') {
                size_t eq = opt.find('=');
                if (eq != std::string::npos) {
                    val = opt.substr(eq + 1);
                    opt = opt.substr(0, eq);
                    has_val = true;
                }
            }
            // -vv, -vvv
            if (opt.size() > 2 && opt[0] == '-' && opt[1] == 'v' && opt.find_first_not_of('v', 1) == std::string::npos) {
                verbose += (int)opt.size() - 1;
                continue;
            }
            auto value = [&]() -> std::string {
                if (has_val) return val;
                if (a + 1 >= args.size()) throw UsageError("argument " + opt + ": expected one argument");
                return args[++a];
            };
            auto no_value = [&]() {
                if (has_val) throw UsageError("argument " + opt + ": ignored explicit argument '" + val + "'");
            };
            if (opt == "-h" || opt == "--help") {
                std::fputs(kUsage, stdout);
                std::fputs(kHelp, stdout);
                return 0;
            } else if (opt == "--version") {
                std::puts(kVersionLine);
                return 0;
            } else if (opt == "-i" || opt == "--input") {
                input = value();
            } else if (opt == "-o" || opt == "--output") {
                output = value();
            } else if (opt == "-t" || opt == "--threads") {
                o.threads = (int)parse_int("-t/--threads", value());
                if (o.threads < 1) throw UsageError("argument -t/--threads: must be >= 1");
            } else if (opt == "-k" || opt == "--kmer") {
                o.k = (int)parse_int("-k/--kmer", value());
                if (o.k < 1 || o.k > 31) throw UsageError("argument -k/--kmer: must be in 1..31");
            } else if (opt == "--sketch") {
                o.sketch = (int)parse_int("--sketch", value());
                if (o.sketch < 0) throw UsageError("argument --sketch: must be >= 0");
            } else if (opt == "--ladder") {
                o.ladder = choice("--ladder", value(), {"branch", "height", "mean"});
            } else if (opt == "--order") {
                o.order = choice("--order", value(), {"tree", "input"});
            } else if (opt == "--start") {
                o.start = value();
            } else if (opt == "--no-snap") {
                no_value();
                o.snap = false;
            } else if (opt == "--snap-max") {
                o.snap_max = (int)parse_int("--snap-max", value());
                if (o.snap_max < 0) throw UsageError("argument --snap-max: must be >= 0");
            } else if (opt == "--relatives") {
                o.relatives = (int)parse_int("--relatives", value());
                if (o.relatives < 1) throw UsageError("argument --relatives: must be >= 1");
            } else if (opt == "--min-identity") {
                o.min_identity = parse_float("--min-identity", value());
            } else if (opt == "--min-aligned") {
                o.min_aligned = parse_float("--min-aligned", value());
            } else if (opt == "--no-components") {
                no_value();
                o.components = false;
            } else if (opt == "--no-conserved-origin") {
                no_value();
                o.conserved_origin = false;
            } else if (opt == "--start-check-bp") {
                o.start_check_bp = (int)parse_int("--start-check-bp", value());
            } else if (opt == "--output-order") {
                o.output_order = choice("--output-order", value(), {"input", "tree"});
            } else if (opt == "-v" || opt == "--verbose") {
                no_value();
                ++verbose;
            } else {
                throw UsageError("unrecognized arguments: " + args[a]);
            }
        }
        std::string missing;
        if (input.empty()) missing += "-i/--input";
        if (output.empty()) missing += std::string(missing.empty() ? "" : ", ") + "-o/--output";
        if (!missing.empty()) throw UsageError("the following arguments are required: " + missing);
        const std::string& s = o.start;
        if (!(s == "seed" || s == "anchor" || s.rfind("ref:", 0) == 0 || s.rfind("motif:", 0) == 0))
            throw UsageError("argument --start: expected seed, anchor, ref:NAME or motif:FASTA; got '" + s + "'");
        check_prefix(output, {input});
    } catch (const std::exception& e) {
        std::fputs(kUsage, stderr);
        std::fprintf(stderr, "pandia: error: %s\n", e.what());
        return 1;
    }

    g_verbosity = verbose > 0 ? 2 : 1;  // INFO by default, DEBUG with -v (-vv is accepted too)
    if (ends_with_ci(output, ".fasta") || ends_with_ci(output, ".fa") || ends_with_ci(output, ".fna") ||
        ends_with_ci(output, ".gz"))
        log_warn("-o is a prefix and the extensions are added: writes " + output + ".fasta");

    std::vector<SeqResult> res;
    try {
        res = run_pandia(input, output, o);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "pandia: ERROR: %s\n", e.what());
        return 1;
    }
    size_t n_unplaced = 0, n_flipped = 0;
    std::vector<std::string> flagged;
    const char* flags[] = {"inversion",   "lower confidence", "low confidence",
                           "disagrees",   "not rotated",      "could not be related"};
    for (const auto& r : res) {
        n_unplaced += !r.placed;
        n_flipped += r.strand == '-';
        bool f = r.kmer_agrees == "NO";
        for (const char* x : flags) f = f || r.note.find(x) != std::string::npos;
        if (f) flagged.push_back(r.name);
    }
    std::fprintf(stderr, "pandia: %zu sequences, %zu reverse-complemented, %zu unplaced; output in %s.fasta\n",
                 res.size(), n_flipped, n_unplaced, output.c_str());
    if (!flagged.empty()) {
        std::string lst;
        for (size_t i = 0; i < flagged.size() && i < 10; ++i) lst += (i ? ", " : "") + flagged[i];
        std::fprintf(stderr, "pandia: check %s.report.tsv for %zu flagged sequence(s): %s\n", output.c_str(),
                     flagged.size(), lst.c_str());
    }
    return n_unplaced == 0 ? 0 : 2;
}
