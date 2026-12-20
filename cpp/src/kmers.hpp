// Port of src/pandia/kmers.py. Every function must give the same result as its Python
// counterpart (same arithmetic, thresholds and tie-breaking). Sequences passed in are working
// sequences (acgtn) unless stated otherwise; any non-ACGT character invalidates a k-mer.
#pragma once
#include <cstdint>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace pandia {

constexpr uint64_t BAD_KMER = 0xFFFFFFFFFFFFFFFFULL;

// kmers.auto_k (median of lengths; numpy median = mean of the two middle values for even n).
int auto_k(const std::vector<size_t>& lengths, double q = 0.01);

// kmers.kmer_codes: forward and reverse-complement 2-bit codes of all valid k-mers, in
// sequence order (circular: first k-1 bases appended when len >= k). 1 <= k <= 31.
void kmer_codes(const std::string& seq, int k, bool circular, std::vector<uint64_t>& fwd,
                std::vector<uint64_t>& rev);
// kmers.kmer_codes_positions: one code per start position of the circular sequence
// (length len(seq)); BAD_KMER where the k-mer contains a non-ACGT base.
void kmer_codes_positions(const std::string& seq, int k, std::vector<uint64_t>& fwd,
                          std::vector<uint64_t>& rev);
// splitmix64 finalizer (kmers._mix).
uint64_t mix64(uint64_t x);

struct KmerProfile {
    int k = 0;
    int sketch = 0;               // 0 = exact sets
    std::vector<uint64_t> canon;  // sorted unique (or bottom-s of mixed values)
    std::vector<uint64_t> fwd;
    std::vector<uint64_t> rev;
    KmerProfile() = default;
    KmerProfile(const std::string& seq, int k, int sketch = 0);
};

double jaccard(const std::vector<uint64_t>& a, const std::vector<uint64_t>& b, int sketch);
double mash_distance(double j, int k, double cap = 1.0);
// Symmetric n x n matrix, row-major (D[i*n+j]); rows computed on `threads` threads.
std::vector<double> distance_matrix(const std::vector<KmerProfile>& profiles, int threads);
// kmers.relative_strand: ('+'|'-', cis, trans).
std::tuple<char, int, int> relative_strand(const KmerProfile& a, const KmerProfile& b);

// kmers.conserved_origin: `others` = profiles of all OTHER sequences (sketched ones and those
// with a different k are skipped, as in Python).
int conserved_origin(const std::string& seq, const std::vector<const KmerProfile*>& others, int k,
                     int window = 300);

struct FrameOffset {
    char strand;  // '+' or '-'
    long long q0; // index in q ('+') or revcomp(q) ('-') of the base homologous to frame[0]
    int votes;
};
// kmers.frame_offset
std::optional<FrameOffset> frame_offset(const std::string& frame, const std::string& q, int k = 15,
                                        int bin_bp = 64, int min_votes = 20);
// kmers.strand_window_flags: nullopt where Python returns None; values +1/-1/0.
std::optional<std::vector<int8_t>> strand_window_flags(const std::string& seq, const std::string& other,
                                                       int k = 15, int window = 500, int step = 250,
                                                       int min_hits = 8);
// kmers.longest_flag_run
long long longest_flag_run(const std::vector<bool>& flags, long long L, int window = 500, int step = 250);
// kmers.local_start_offset: (offset, n_supporting) or nullopt.
std::optional<std::pair<long long, int>> local_start_offset(const std::string& ref, const std::string& q,
                                                            int k = 15, int window = 1500, int n_near = 20,
                                                            int tol = 25, int min_anchors = 5);
// kmers.flank_start_offsets: (left, right), each optional.
std::pair<std::optional<long long>, std::optional<long long>> flank_start_offsets(
    const std::string& ref, const std::string& q, int k = 15, int window = 1500, int n_side = 10, int tol = 25,
    int min_anchors = 3);

}  // namespace pandia
