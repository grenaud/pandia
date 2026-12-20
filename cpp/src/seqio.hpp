// FASTA I/O and sequence helpers (port of seqio.py, minus graph_seq).
#pragma once
#include <string>
#include <vector>

namespace pandia {

struct Record {
    std::string name;         // first whitespace-delimited token of the header
    std::string description;  // full header line without '>' (stripped)
    std::string seq;          // sequence as read (spaces removed), case and IUPAC kept
};

// Reads plain or gzip-compressed FASTA (zlib). Same rules as seqio.read_fasta: empty lines
// skipped, '\r' stripped, sequence before the first header is an error (std::runtime_error).
std::vector<Record> read_fasta(const std::string& path);
// 70 columns per line (width 0: one line).
void write_fasta(const std::string& path, const std::vector<Record>& recs, int width = 70);

// Reverse complement, IUPAC- and case-aware, same table as seqio._COMP
// ("ACGTUNRYKMSWBDHVacgtunrykmswbdhv-." -> "TGCAANYRMKSWVHDBtgcaanyrmkswvhdb-."); other
// characters are kept as is.
std::string revcomp(const std::string& s);
// s rotated so that s[start mod len] becomes the first character.
std::string rotate(const std::string& s, long long start);
// Uppercase, U -> T, every character other than ACGT -> N (working sequence for k-mers and
// alignment). Same as seqio.vg_safe except that U becomes T.
std::string acgtn(const std::string& s);

}  // namespace pandia
