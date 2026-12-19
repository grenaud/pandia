// Test driver for the ported modules (seqio, kmers, tree). Used by tests/compare_kmers.py,
// which runs the same functions in the Python package and compares the outputs.
//
// Commands (one per invocation):
//   auto_k FASTA | auto_k L1 L2 ...         k chosen by auto_k
//   distances FASTA [k] [sketch] [threads]   k (0 = auto), then the matrix with %.17g
//   order FASTA [mode] [k] [sketch]          leaf order (one name per line), then newick
//   frame_offset A.fa B.fa [k] [min_votes]   first record of each file (frame, query)
//   flank A.fa B.fa [k]                      flank_start_offsets
//   local A.fa B.fa [k]                      local_start_offset
//   strand_flags A.fa B.fa [k]               strand_window_flags (string of +, -, 0)
//   relative_strand A.fa B.fa [k] [sketch]   strand, cis, trans
//   conserved_origin FASTA idx [k] [window]  rotation of record idx (k 0 = auto)
//   readfasta FASTA                          name, description, sequence (one line each)
//   writefasta IN OUT [width]                read IN, write OUT with write_fasta
//   batch FILE                               one test per line, tab-separated:
//       frame_offset A B k bin min_votes | flank A B k | local A B k | strand_flags A B k |
//       relative_strand A B k sketch | longest_flag_run FLAGS(0/1 string) L window step |
//       revcomp S | rotate S start | acgtn S
//     (A, B, S are sequences given inline); one output line per input line.
//
// FASTA sequences are passed to the functions as read (case and IUPAC codes kept); the
// Python script passes the same strings to the Python functions.
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "../src/kmers.hpp"
#include "../src/seqio.hpp"
#include "../src/tree.hpp"

using namespace pandia;

namespace {

std::string opt_str(const std::optional<long long>& v) { return v ? std::to_string(*v) : "None"; }

std::string fmt_frame_offset(const std::optional<FrameOffset>& fo) {
    if (!fo) return "None";
    return std::string(1, fo->strand) + " " + std::to_string(fo->q0) + " " + std::to_string(fo->votes);
}

std::string fmt_flags(const std::optional<std::vector<int8_t>>& f) {
    if (!f) return "None";
    std::string s;
    for (int8_t x : *f) s += x > 0 ? '+' : (x < 0 ? '-' : '0');
    return s.empty() ? "EMPTY" : s;
}

std::string fmt_local(const std::optional<std::pair<long long, int>>& r) {
    if (!r) return "None";
    return std::to_string(r->first) + " " + std::to_string(r->second);
}

std::string first_seq(const std::string& path) {
    auto recs = read_fasta(path);
    if (recs.empty()) throw std::runtime_error(path + ": no record");
    return recs[0].seq;
}

int arg_int(int argc, char** argv, int i, int def) { return i < argc ? std::atoi(argv[i]) : def; }

int resolve_k(const std::vector<Record>& recs, int k) {
    if (k > 0) return k;
    std::vector<size_t> L;
    for (const auto& r : recs) L.push_back(r.seq.size());
    return auto_k(L);
}

std::vector<KmerProfile> profiles_of(const std::vector<Record>& recs, int k, int sketch) {
    std::vector<KmerProfile> P;
    P.reserve(recs.size());
    for (const auto& r : recs) P.emplace_back(acgtn(r.seq), k, sketch);
    return P;
}

std::vector<std::string> split_tab(const std::string& line) {
    std::vector<std::string> out;
    size_t a = 0;
    for (;;) {
        size_t b = line.find('\t', a);
        out.push_back(line.substr(a, b == std::string::npos ? std::string::npos : b - a));
        if (b == std::string::npos) break;
        a = b + 1;
    }
    return out;
}

std::string run_batch_line(const std::vector<std::string>& f) {
    const std::string& c = f.at(0);
    auto I = [&](size_t i) { return std::stoi(f.at(i)); };
    if (c == "frame_offset") return fmt_frame_offset(frame_offset(f.at(1), f.at(2), I(3), I(4), I(5)));
    if (c == "flank") {
        auto r = flank_start_offsets(f.at(1), f.at(2), I(3));
        return opt_str(r.first) + " " + opt_str(r.second);
    }
    if (c == "local") return fmt_local(local_start_offset(f.at(1), f.at(2), I(3)));
    if (c == "strand_flags") return fmt_flags(strand_window_flags(f.at(1), f.at(2), I(3)));
    if (c == "relative_strand") {
        KmerProfile a(f.at(1), I(3), I(4)), b(f.at(2), I(3), I(4));
        auto r = relative_strand(a, b);
        return std::string(1, std::get<0>(r)) + " " + std::to_string(std::get<1>(r)) + " " +
               std::to_string(std::get<2>(r));
    }
    if (c == "longest_flag_run") {
        std::vector<bool> fl;
        for (char x : f.at(1)) fl.push_back(x == '1');
        return std::to_string(longest_flag_run(fl, std::stoll(f.at(2)), I(3), I(4)));
    }
    if (c == "revcomp") return revcomp(f.at(1));
    if (c == "rotate") return rotate(f.at(1), std::stoll(f.at(2)));
    if (c == "acgtn") return acgtn(f.at(1));
    throw std::runtime_error("unknown batch command " + c);
}

int usage() {
    std::fprintf(stderr, "usage: kmers_cli COMMAND ARGS (see the source header)\n");
    return 1;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) return usage();
    const std::string cmd = argv[1];
    try {
        if (cmd == "auto_k") {
            std::vector<size_t> L;
            if (argc == 3 && std::string(argv[2]).find_first_not_of("0123456789") != std::string::npos) {
                for (const auto& r : read_fasta(argv[2])) L.push_back(r.seq.size());
            } else {
                for (int i = 2; i < argc; ++i) L.push_back(std::strtoull(argv[i], nullptr, 10));
            }
            std::printf("%d\n", auto_k(L));
        } else if (cmd == "distances" && argc >= 3) {
            auto recs = read_fasta(argv[2]);
            const int k = resolve_k(recs, arg_int(argc, argv, 3, 0));
            auto P = profiles_of(recs, k, arg_int(argc, argv, 4, 0));
            auto D = distance_matrix(P, arg_int(argc, argv, 5, 1));
            const size_t n = recs.size();
            std::printf("%d\n", k);
            for (size_t i = 0; i < n; ++i) {
                for (size_t j = 0; j < n; ++j) std::printf(j ? "\t%.17g" : "%.17g", D[i * n + j]);
                std::printf("\n");
            }
        } else if (cmd == "order" && argc >= 3) {
            auto recs = read_fasta(argv[2]);
            const std::string mode = argc > 3 ? argv[3] : "branch";
            const int k = resolve_k(recs, arg_int(argc, argv, 4, 0));
            auto P = profiles_of(recs, k, arg_int(argc, argv, 5, 0));
            auto D = distance_matrix(P, 4);
            std::vector<std::string> labels, names;
            for (size_t i = 0; i < recs.size(); ++i) {
                labels.push_back(std::to_string(i));
                names.push_back(recs[i].name);
            }
            std::unique_ptr<TreeNode> root;
            auto order = ladder_order(D, labels, mode, root);
            for (int i : order) std::printf("%s\n", names[i].c_str());
            std::printf("%s\n", newick_named(*root, labels, names).c_str());
        } else if (cmd == "frame_offset" && argc >= 4) {
            std::printf("%s\n", fmt_frame_offset(frame_offset(first_seq(argv[2]), first_seq(argv[3]),
                                                              arg_int(argc, argv, 4, 15), 64,
                                                              arg_int(argc, argv, 5, 20)))
                                    .c_str());
        } else if (cmd == "flank" && argc >= 4) {
            auto r = flank_start_offsets(first_seq(argv[2]), first_seq(argv[3]), arg_int(argc, argv, 4, 15));
            std::printf("%s %s\n", opt_str(r.first).c_str(), opt_str(r.second).c_str());
        } else if (cmd == "local" && argc >= 4) {
            std::printf("%s\n",
                        fmt_local(local_start_offset(first_seq(argv[2]), first_seq(argv[3]), arg_int(argc, argv, 4, 15)))
                            .c_str());
        } else if (cmd == "strand_flags" && argc >= 4) {
            std::printf("%s\n", fmt_flags(strand_window_flags(first_seq(argv[2]), first_seq(argv[3]),
                                                              arg_int(argc, argv, 4, 15)))
                                    .c_str());
        } else if (cmd == "relative_strand" && argc >= 4) {
            const int k = arg_int(argc, argv, 4, 15), s = arg_int(argc, argv, 5, 0);
            KmerProfile a(first_seq(argv[2]), k, s), b(first_seq(argv[3]), k, s);
            auto r = relative_strand(a, b);
            std::printf("%c %d %d\n", std::get<0>(r), std::get<1>(r), std::get<2>(r));
        } else if (cmd == "conserved_origin" && argc >= 4) {
            auto recs = read_fasta(argv[2]);
            const size_t idx = static_cast<size_t>(std::atoi(argv[3]));
            const int k = resolve_k(recs, arg_int(argc, argv, 4, 0));
            auto P = profiles_of(recs, k, 0);
            std::vector<const KmerProfile*> others;
            for (size_t j = 0; j < P.size(); ++j)
                if (j != idx) others.push_back(&P[j]);
            std::printf("%d\n", conserved_origin(acgtn(recs.at(idx).seq), others, k, arg_int(argc, argv, 5, 300)));
        } else if (cmd == "readfasta" && argc >= 3) {
            for (const auto& r : read_fasta(argv[2]))
                std::printf("%s\n%s\n%s\n", r.name.c_str(), r.description.c_str(), r.seq.c_str());
        } else if (cmd == "writefasta" && argc >= 4) {
            write_fasta(argv[3], read_fasta(argv[2]), arg_int(argc, argv, 4, 70));
        } else if (cmd == "batch" && argc >= 3) {
            std::ifstream in(argv[2]);
            if (!in) throw std::runtime_error(std::string(argv[2]) + ": cannot open");
            std::string line;
            while (std::getline(in, line)) {
                if (line.empty()) continue;
                std::string out = run_batch_line(split_tab(line));
                std::fwrite(out.data(), 1, out.size(), stdout);
                std::fputc('\n', stdout);
            }
        } else {
            return usage();
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "kmers_cli: error: %s\n", e.what());
        return 1;
    }
    return 0;
}
