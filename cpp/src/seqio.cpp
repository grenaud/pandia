// FASTA I/O and sequence helpers: port of src/pandia/seqio.py (read_fasta, write_fasta,
// revcomp, rotate) plus acgtn, the working-sequence normalization of pandia-cpp.
#include "seqio.hpp"

#include <zlib.h>

#include <array>
#include <cstdio>
#include <memory>
#include <stdexcept>

namespace pandia {

namespace {

// Whitespace as seen by Python's str.strip()/str.split() for ASCII text.
inline bool is_py_space(unsigned char c) {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\v' || c == '\f' ||
           (c >= 0x1c && c <= 0x1f);
}

std::string py_strip(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && is_py_space(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && is_py_space(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

// desc.split()[0] if desc.split() else "" (desc is already stripped).
std::string first_token(const std::string& desc) {
    size_t a = 0;
    while (a < desc.size() && is_py_space(static_cast<unsigned char>(desc[a]))) ++a;
    size_t b = a;
    while (b < desc.size() && !is_py_space(static_cast<unsigned char>(desc[b]))) ++b;
    return desc.substr(a, b - a);
}

// Complement table of seqio._COMP; identity for every other byte.
std::array<char, 256> make_comp() {
    std::array<char, 256> t{};
    for (int i = 0; i < 256; ++i) t[i] = static_cast<char>(i);
    const char* from = "ACGTUNRYKMSWBDHVacgtunrykmswbdhv-.";
    const char* to = "TGCAANYRMKSWVHDBtgcaanyrmkswvhdb-.";
    for (int i = 0; from[i]; ++i) t[static_cast<unsigned char>(from[i])] = to[i];
    return t;
}
const std::array<char, 256> kComp = make_comp();

struct GzCloser {
    void operator()(gzFile_s* f) const { gzclose(f); }
};

}  // namespace

std::vector<Record> read_fasta(const std::string& path) {
    // gzopen reads gzip-compressed and plain files alike (transparent mode).
    std::unique_ptr<gzFile_s, GzCloser> fh(gzopen(path.c_str(), "rb"));
    if (!fh) throw std::runtime_error(path + ": cannot open file");
    gzbuffer(fh.get(), 1 << 17);

    std::vector<Record> recs;
    bool have_header = false;
    std::string desc, seq, line;
    // Python reads in text mode with universal newlines ('\n', '\r\n' and '\r' all end a
    // line) and skips empty lines, so splitting on every '\r' or '\n' is equivalent.
    auto finish_line = [&]() {
        if (line.empty()) return;
        if (line[0] == '>') {
            if (have_header) recs.push_back(Record{first_token(desc), desc, std::move(seq)});
            desc = py_strip(line.substr(1));
            seq.clear();
            have_header = true;
        } else {
            if (!have_header) throw std::runtime_error(path + ": sequence data before first header");
            // line.strip().replace(" ", "")
            std::string s = py_strip(line);
            for (char c : s)
                if (c != ' ') seq.push_back(c);
        }
        line.clear();
    };

    std::vector<char> buf(1 << 17);
    for (;;) {
        int n = gzread(fh.get(), buf.data(), static_cast<unsigned>(buf.size()));
        if (n < 0) {
            int errnum = 0;
            const char* msg = gzerror(fh.get(), &errnum);
            throw std::runtime_error(path + ": read error: " + (msg ? msg : "?"));
        }
        if (n == 0) break;
        for (int i = 0; i < n; ++i) {
            char c = buf[i];
            if (c == '\n' || c == '\r')
                finish_line();
            else
                line.push_back(c);
        }
    }
    finish_line();
    if (have_header) recs.push_back(Record{first_token(desc), desc, std::move(seq)});
    return recs;
}

void write_fasta(const std::string& path, const std::vector<Record>& recs, int width) {
    std::FILE* fh = std::fopen(path.c_str(), "w");
    if (!fh) throw std::runtime_error(path + ": cannot open file for writing");
    std::string out;
    for (const Record& r : recs) {
        out.clear();
        out.reserve(r.seq.size() + r.seq.size() / 64 + r.description.size() + 4);
        out += '>';
        out += r.description;
        out += '\n';
        if (width > 0) {
            for (size_t i = 0; i < r.seq.size(); i += static_cast<size_t>(width)) {
                out.append(r.seq, i, static_cast<size_t>(width));
                out += '\n';
            }
        } else {
            out += r.seq;
            out += '\n';
        }
        if (std::fwrite(out.data(), 1, out.size(), fh) != out.size()) {
            std::fclose(fh);
            throw std::runtime_error(path + ": write error");
        }
    }
    if (std::fclose(fh) != 0) throw std::runtime_error(path + ": write error");
}

std::string revcomp(const std::string& s) {
    std::string r(s.size(), '\0');
    const size_t n = s.size();
    for (size_t i = 0; i < n; ++i) r[n - 1 - i] = kComp[static_cast<unsigned char>(s[i])];
    return r;
}

std::string rotate(const std::string& s, long long start) {
    if (s.empty()) return s;
    const long long n = static_cast<long long>(s.size());
    long long st = start % n;  // Python's modulo: result in [0, n)
    if (st < 0) st += n;
    std::string r;
    r.reserve(s.size());
    r.append(s, static_cast<size_t>(st), std::string::npos);
    r.append(s, 0, static_cast<size_t>(st));
    return r;
}

std::string acgtn(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        switch (s[i]) {
            case 'A': case 'a': r[i] = 'A'; break;
            case 'C': case 'c': r[i] = 'C'; break;
            case 'G': case 'g': r[i] = 'G'; break;
            case 'T': case 't': case 'U': case 'u': r[i] = 'T'; break;
            default: break;  // stays 'N'
        }
    }
    return r;
}

}  // namespace pandia
