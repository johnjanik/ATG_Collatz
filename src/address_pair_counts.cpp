// Exploratory census. Visit starts directly and sort by block entrance.
// Only complete paired letters outside the block count toward A.
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <omp.h>
#include <stdexcept>
#include <vector>

namespace {
using U = std::uint64_t;
using Big = unsigned __int128;
struct Row {
    U end;
    unsigned n, lo, hi, high;
};
struct Totals {
    U pairs = 0, high = 0, far = 0, high_far = 0;
};

void shell(int m, int k, unsigned spacing) {
    if (m < 8 || m > 28 || m % 4)
        throw std::logic_error("Use multiples of four from 8 to 28.");
    int min_weight[57]{};
    for (int i = 1; i <= 2 * m; ++i)
        std::cin >> min_weight[i];
    const int len = m / 4;
    const unsigned mask = (1u << len) - 1;
    const unsigned Q = 1u << m;
    std::array<std::vector<std::vector<Row>>, 8> blocks;
    for (auto &block : blocks)
        block.resize(mask + 1);
    unsigned N = 0, B = 0;
    for (unsigned n = Q; n < 2 * Q; ++n) {
        U x = n;
        int w = 0;
        bool ok = true;
        for (int i = 1; i <= 2 * m; ++i) {
            w += x & 1;
            if (w < min_weight[i]) {
                ok = false;
                break;
            }
            x = x & 1 ? (3 * x + 1) / 2 : x / 2;
        }
        if (!ok || 5 * w >= 7 * m)
            continue;
        ++N;
        Big y = x;
        unsigned lo = 0, hi = 0, idx[8];
        int odds = 0;
        for (int i = 0; i < 2 * m; ++i) {
            if (i % len == 0)
                idx[i / len] = odds + 2 * m - i >= k ? unsigned(y) & mask : mask + 1;
            unsigned bit = y & 1;
            odds += bit;
            (i % 2 ? hi : lo) |= bit << (i / 2);
            y = bit ? (3 * y + 1) / 2 : y / 2;
        }
        if (y > std::numeric_limits<U>::max())
            throw std::overflow_error("terminal does not fit");
        unsigned high = odds >= k;
        B += high;
        for (int j = 0; j < 8; ++j)
            if (idx[j] <= mask)
                blocks[j][idx[j]].push_back({U(y), n, lo, hi, high});
    }
    std::cerr << "Pair census at m=" << m << " N=" << N << " B=" << B << '\n';
    std::array<std::array<Totals, 29>, 8> totals{};
    const int workers = std::min(8, omp_get_max_threads());
#pragma omp parallel for schedule(dynamic) num_threads(workers)
    for (int j = 0; j < 8; ++j) {
        unsigned outside = 0;
        for (int i = 0; i < m; ++i)
            if (2 * i + 1 < len * j || 2 * i >= len * (j + 1))
                outside |= 1u << i;
        auto &t = totals[j];
        for (const auto &group : blocks[j]) {
            for (size_t u = 0; u < group.size(); ++u) {
                const Row &a = group[u];
                for (size_t v = u + 1; v < group.size(); ++v) {
                    const Row &b = group[v];
                    unsigned agree = outside & ~((a.lo ^ b.lo) | (a.hi ^ b.hi));
                    auto &cell = t[__builtin_popcount(agree)];
                    unsigned hh = a.high & b.high;
                    U dz = a.end > b.end ? a.end - b.end : b.end - a.end;
                    unsigned far = unsigned(b.n - a.n > spacing) & unsigned(dz > (1u << len));
                    cell.pairs += 2;
                    cell.high += 2 * hh;
                    cell.far += 2 * far;
                    cell.high_far += 2 * (hh & far);
                }
            }
        }
    }
    for (int j = 0; j < 8; ++j) {
        int outside = m - ((j + 1) * len + 1) / 2 + j * len / 2;
        for (int a = 0; a <= outside; ++a) {
            auto c = totals[j][a];
            std::cout << m << ',' << j << ',' << outside << ',' << a << ',' << c.pairs
                      << ',' << c.high << ',' << c.far << ',' << c.high_far << '\n';
        }
    }
}
} // namespace

int main() {
    int m, k;
    unsigned s;
    std::cout << "m,block,outside,A,pairs,high,far,high_far\n";
    while (std::cin >> m >> k >> s)
        shell(m, k, s);
}
