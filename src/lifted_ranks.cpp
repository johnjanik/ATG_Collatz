// Integer numerators of the correlations with the successive ternary averages.
// Read the output with lifted_profile.py. Each line is one unnormalized rank vector.
#include "ntt.hpp"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using ntt::Word;
using Plan = ntt::Short;

int main(int argc, char **argv) {
    std::ios::sync_with_stdio(false);
    if (argc != 3)
        throw std::invalid_argument("Use m k");
    int m = std::stoi(argv[1]), k = std::stoi(argv[2]);
    if (m < 1 || m > 19 || k < 1 || k > std::min(m, 12))
        throw std::invalid_argument("Unsupported length or weight");
    int q = 1 << m, d = 1;
    for (int i = 0; i < k; ++i)
        d *= 3;
    if (d < q)
        throw std::invalid_argument("Ineligible first weight");

    std::vector<Word> y(q);
    std::vector<int> t;
    std::vector<bool> seen(q);
    int ny = 0;
    // Scan in increasing order, retaining the least initial residue
    // representing each distinct endpoint modulo q.
    for (int a = 0; a < q; ++a) {
        u64 z = a, mult = 1;
        bool first = true, second = true;
        for (int j = 1; j <= m; ++j) {
            if (z & 1) {
                z = (3 * z + 1) / 2;
                mult *= 3;
            } else {
                z /= 2;
            }
            first &= mult >= (u64(1) << j);
            second &= mult * d >= (u64(1) << (m + j));
        }
        if (first && mult == u64(d) && !seen[z % q]) {
            if (z >= u64(2 * d))
                throw std::logic_error("Endpoint outside lift");
            t.push_back(int(z));
            seen[z % q] = true;
        }
        if (second) {
            y[a] = 1;
            ++ny;
        }
    }
    // Across the 3d slots, at most ceil(3d/q) entries contribute
    // at each residue and each one has mass at most |X|.
    u64 bound = ((3 * d + q - 1) / q) * u64(t.size()) * ny;
    if (bound >= Plan::modulus)
        throw std::invalid_argument("Insufficient transform modulus");
    Plan::transform(y, false);
    std::cout << t.size() << " " << ny << "\n";
    for (int step = 3 * d; step; step /= 3) {
        std::vector<Word> count(step), f(q);
        for (int x : t)
            ++count[x % step];
        for (int r = 0; r < step; ++r)
            if (count[r])
                for (int x = r; x < 3 * d; x += step)
                    f[(-x) & (q - 1)] += count[r];
        Plan::transform(f, false);
        for (int h = 0; h < q; ++h)
            f[h] = Word(u64(f[h]) * y[h] % Plan::modulus);
        Plan::transform(f, true);
        for (int h = 0; h < q; ++h)
            std::cout << f[h] << (h + 1 == q ? '\n' : ' ');
    }
}
