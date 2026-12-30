// Independent per-anchor verification for the smallest pair shell.
// Iterate every start directly, grouping by the entrance integer modulo 2^ell.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using U = std::uint64_t;
using Wide = unsigned __int128;
struct Row {
    U n, end, bits;
    int word;
};
int main() {
    int m, k, need[51]{};
    U di, dt;
    if (!(std::cin >> m >> k >> di >> dt) || m != 25)
        return 1;
    for (int i = 1; i <= 2 * m; ++i)
        std::cin >> need[i];
    std::vector<std::vector<Row>> groups[8];
    for (int j = 0; j < 8; ++j)
        groups[j].resize(1 << (m * (j + 1) / 4 - m * j / 4));
    for (U n = 1u << m; n < 2u << m; ++n) {
        Wide x = n;
        int w = 0;
        bool survive = true;
        for (int i = 1; i <= 2 * m; ++i) {
            w += x & 1;
            if (w < need[i]) {
                survive = false;
                break;
            }
            x = (x & 1) ? (3 * x + 1) / 2 : x / 2;
        }
        if (!survive || 5 * w >= 7 * m)
            continue;
        U bits = 0;
        int index[8];
        w = 0;
        for (int j = 0; j < 8; ++j) {
            int a = m * j / 4, e = m * (j + 1) / 4;
            index[j] = w + 2 * m - a >= k ? int(x % groups[j].size()) : -1;
            for (int i = a; i < e; ++i) {
                w += x & 1;
                bits |= U(x & 1) << i;
                x = (x & 1) ? (3 * x + 1) / 2 : x / 2;
            }
        }
        if (x > std::numeric_limits<U>::max())
            throw std::overflow_error("terminal");
        for (int j = 0; j < 8; ++j)
            if (index[j] >= 0)
                groups[j][index[j]].push_back(
                    {n, U(x), bits, int((bits >> (m * j / 4)) % groups[j].size())});
    }
    std::cout << "m,block,word,residue,n,sum,peak,anchor,terminal\n";
    for (int j = 0; j < 8; ++j) {
        U mask = 0;
        for (int i = 0; i < 2 * m; i += 2)
            if (i + 1 < m * j / 4 || i >= m * (j + 1) / 4)
                mask |= U(1) << i;
        for (size_t e = 0; e < groups[j].size(); ++e) {
            const auto &g = groups[j][e];
            if (g.empty())
                continue;
            std::vector<U> d(g.size());
            for (size_t i = 0; i < g.size(); ++i) {
                if (g[i].word != g[0].word)
                    return 2;
                for (size_t h = 0; h < i; ++h) {
                    if (g[i].n - g[h].n <= di ||
                        std::max(g[i].end, g[h].end) - std::min(g[i].end, g[h].end) <= dt)
                        continue;
                    U diff = g[i].bits ^ g[h].bits;
                    int a = __builtin_popcountll(mask & ~(diff | (diff >> 1)));
                    if (256 * m <= 1000 * a && 1000 * a < 745 * m) {
                        U val = a * (a - 1) / 2;
                        d[i] += val;
                        d[h] += val;
                    }
                }
            }
            auto p = std::max_element(d.begin(), d.end());
            const auto &z = g[p - d.begin()];
            U sum = 0;
            for (U v : d)
                sum += v;
            std::cout << m << ',' << j << ',' << z.word << ',' << e << ',' << g.size() << ',' << sum
                      << ',' << *p << ',' << z.n << ',' << z.end << '\n';
        }
    }
}
