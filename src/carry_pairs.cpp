// Exact cyclic autocorrelations of integer weights under the shortcut map.
// The caller reconstructs two moduli and checks a Cauchy--Schwarz bound.
#include "ntt.hpp"
#include <algorithm>
#include <iostream>
#include <vector>

using ntt::Word;
template <typename Plan> std::vector<Word> pairs(const std::vector<Word> &f) {
    auto result = f, g = f;
    std::reverse(g.begin() + 1, g.end());
    Plan::convolve(result, g);
    return result;
}
template <typename First> int calculate(int b) {
    std::vector<Word> weight(b + 1), f(1 << b);
    for (auto &w : weight)
        if (!(std::cin >> w) || w >= First::modulus)
            return 1;
    std::uint64_t bound = 0;
    for (int x = 0; x < (1 << b); ++x) {
        std::uint64_t z = x;
        int w = 0;
        for (int j = 0; j < b; ++j) {
            w += int(z & 1);
            z = z % 2 ? (3 * z + 1) / 2 : z / 2;
        }
        f[x] = weight[w];
        bound += std::uint64_t(f[x]) * f[x];
        if (bound >= std::uint64_t(First::modulus) * ntt::Long::modulus)
            return 1;
    }
    auto a = pairs<First>(f), c = pairs<ntt::Long>(f);
    // Output just one of each pair t,-t.
    const Word p = First::modulus, q = ntt::Long::modulus;
    const Word inv = ntt::Long::power(p, q - 2);
    for (int j = 0; j <= (1 << (b - 1)); ++j) {
        const std::uint64_t delta = (std::uint64_t(c[j]) + q - a[j]) % q;
        const std::uint64_t v = a[j] + std::uint64_t(p) * (delta * inv % q);
        if (v > bound)
            return 1;
        std::cout << v << '\n';
    }
    return 0;
}

int main() {
    std::ios::sync_with_stdio(false);
    int b;
    if (!(std::cin >> b) || b < 1 || b > 25)
        return 1;
    using Wide = ntt::Plan<2013265921, 31>; // 15 * 2^27 + 1
    return b <= 23 ? calculate<ntt::Short>(b) : calculate<Wide>(b);
}
