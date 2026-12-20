// The portable random variates (src/rng.hpp) must give the same numbers on every platform and
// compiler: these are the values of libstdc++ 9 (GCC 9.4), the build used for the article.
#include <cstdio>
#include <random>

#include "rng.hpp"

int main() {
    std::mt19937_64 g(12345);
    pandia::uniform_int_distribution<int> B(0, 3);
    pandia::uniform_real_distribution<double> U(0, 1);
    pandia::geometric_distribution<int> G(1.0 / 3.0);
    const int want_b[8] = {1, 1, 2, 2, 2, 0, 0, 2};
    const double want_u[4] = {0.46934335909645619, 0.20715259577310696, 0.0039322523926723441,
                              0.013029711513380176};
    const int want_g[8] = {1, 2, 5, 1, 0, 0, 0, 1};
    int fail = 0;
    for (int i = 0; i < 8; ++i)
        if (B(g) != want_b[i]) ++fail;
    for (int i = 0; i < 4; ++i)
        if (U(g) != want_u[i]) ++fail;
    for (int i = 0; i < 8; ++i)
        if (G(g) != want_g[i]) ++fail;
    if (fail) {
        std::printf("test_rng: %d values differ from libstdc++ 9\n", fail);
        return 1;
    }
    std::printf("test_rng: all checks passed\n");
    return 0;
}
