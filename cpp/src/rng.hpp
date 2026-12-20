// Portable random variates.
//
// The C++ standard fixes the output of the engines (std::mt19937_64 gives the same numbers
// everywhere) but not the algorithms of the distributions: std::uniform_int_distribution,
// std::uniform_real_distribution and std::geometric_distribution give different numbers with
// libc++ (macOS) than with libstdc++, and libstdc++ itself changed uniform_int_distribution in
// GCC 11. Pandia draws random sequences to calibrate its alignment classes
// (align.cpp, calibrated_model), so these drop-in replacements reproduce, on every platform and
// compiler, the algorithms of libstdc++ 9 (GCC 9.4), the build used for the article.
//
// Only 64-bit engines (max() - min() = 2^64 - 1, e.g. std::mt19937_64) are supported.
#pragma once

#include <cmath>
#include <cstdint>
#include <limits>

namespace pandia {

template <class G>
constexpr void check_engine() {
    static_assert(G::min() == 0 && G::max() == std::numeric_limits<std::uint64_t>::max(),
                  "pandia random variates need a 64-bit engine such as std::mt19937_64");
}

// Uniform double in [0, 1): libstdc++ 9 generate_canonical<double, 53> with one 64-bit draw.
template <class G>
double canonical(G& g) {
    check_engine<G>();
    const double r = 18446744073709551616.0;  // 2^64
    double ret = static_cast<double>(g()) / r;
    if (ret >= 1.0) ret = std::nextafter(1.0, 0.0);
    return ret;
}

// libstdc++ 9 uniform_int_distribution (downscaling with rejection).
template <class IntType = int>
class uniform_int_distribution {
public:
    uniform_int_distribution(IntType a, IntType b) : a_(a), b_(b) {}
    template <class G>
    IntType operator()(G& g) const {
        check_engine<G>();
        const std::uint64_t urange = std::uint64_t(b_) - std::uint64_t(a_);
        const std::uint64_t urngrange = std::numeric_limits<std::uint64_t>::max();
        std::uint64_t ret;
        if (urange == urngrange) {
            ret = g();
        } else {
            const std::uint64_t uerange = urange + 1;
            const std::uint64_t scaling = urngrange / uerange;
            const std::uint64_t past = uerange * scaling;
            do ret = g();
            while (ret >= past);
            ret /= scaling;
        }
        return IntType(ret + std::uint64_t(a_));
    }

private:
    IntType a_, b_;
};

// libstdc++ 9 uniform_real_distribution: canonical() * (b - a) + a.
template <class RealType = double>
class uniform_real_distribution {
public:
    uniform_real_distribution(RealType a, RealType b) : a_(a), b_(b) {}
    template <class G>
    RealType operator()(G& g) const {
        return RealType(canonical(g)) * (b_ - a_) + a_;
    }

private:
    RealType a_, b_;
};

// libstdc++ 9 geometric_distribution (number of failures before the first success).
template <class IntType = int>
class geometric_distribution {
public:
    explicit geometric_distribution(double p) : log_1_p_(std::log(1.0 - p)) {}
    template <class G>
    IntType operator()(G& g) const {
        const double naf = (1 - std::numeric_limits<double>::epsilon()) / 2;
        const double thr = std::numeric_limits<IntType>::max() + naf;
        double cand;
        do cand = std::floor(std::log(1.0 - canonical(g)) / log_1_p_);
        while (cand >= thr);
        return IntType(cand + naf);
    }

private:
    double log_1_p_;
};

}  // namespace pandia
