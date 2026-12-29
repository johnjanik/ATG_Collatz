// Paired Collatz parities. Input thresholds come from run_agreements.py.
// The joint histogram is quadratic through m=28. At larger m use short
// projection tables to compute every one- and two-position collision count.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
using U = std::uint64_t;
using Big = unsigned __int128;
constexpr int Max = 34;
constexpr U even = 0x5555555555555555ULL;
struct Record {
    Big terminal;
    U word;
    unsigned high;
    bool operator<(const Record &r) const { return terminal < r.terminal; }
};
std::vector<Record> rows;
U powers[Max + 1], eligible, heavy, kept_heavy;
int m, barrier[2 * Max + 1], floor_w[2 * Max + 1], target;

void lift(int t, int w, U x) {
    // x is the endpoint for the representative in [0,2^t).
    if (t < m) {
        for (int d = 0; d <= 1; ++d) {
            if (w + d < barrier[t + 1]) continue;
            U y = x + ((x ^ d) & 1) * powers[w];
            lift(t + 1, w + d, d ? (3 * y + 1) / 2 : y / 2);
        }
        return;
    }
    // y+1 <= 2^(m+1) (3/2)^(4m) throughout, also at m=34.
    Big y = x + powers[w];
    for (int j = m + 1; j <= 2 * m; ++j) {
        const int d = y & 1;
        w += d;
        if (w < barrier[j]) return;
        y = d ? (3 * y + 1) / 2 : y / 2;
    }
    if (5 * w >= 7 * m) return;
    ++eligible;
    Big bits = 0;
    bool keep = true;
    int a = 0;
    for (int j = 0; j < 2 * m; ++j) {
        Big d = y & 1;
        bits |= d << j;
        a += d;
        keep &= w + a >= floor_w[j + 1];
        y = d ? (3 * y + 1) / 2 : y / 2;
    }
    heavy += a >= target;
    if (keep) {
        kept_heavy += a >= target;
        rows.push_back({y, U(bits), unsigned(bits >> 64)});
    }
}

constexpr int stride = Max + 1, cells = (2 * Max + 1) * stride;
using Hist = std::array<U, cells>;
// A counts agreeing bits and C counts agreeing adjacent pairs of bits.
inline int bucket(U x, unsigned h = 0) {
    int a = 2 * m - __builtin_popcountll(x) - __builtin_popcount(h);
    int c = m - __builtin_popcountll((x | (x >> 1)) & even) -
            __builtin_popcount((h | (h >> 1)) & 0x55);
    return a * stride + c;
}
struct Tables {
    Hist distinct{}, same{};
    std::array<U, 2 * Max> within{};
};
void count_pairs(bool full) {
    const int n = rows.size(), width = std::max(1, m / 10);
    std::sort(rows.begin(), rows.end());
    std::vector<int> end(n);
    std::vector<U> words(n);
    for (int i = 0; i < n;) {
        int k = i + 1;
        while (k < n && rows[k].terminal == rows[i].terminal)
            ++k;
        for (int j = i; j < k; ++j) {
            end[j] = k;
            words[j] = rows[j].word;
        }
        i = k;
    }
    Tables total{};
#pragma omp parallel
    {
        Tables local{};
#pragma omp for schedule(dynamic, 128)
        for (int i = 0; i < n; ++i) {
            const U u = words[i];
            for (int j = i + 1; j < end[i]; ++j) {
                U low = u ^ words[j];
                unsigned high = rows[i].high ^ rows[j].high;
                ++local.same[bucket(low, high)];
                Big x = (Big(high) << 64) | low;
                for (int t = 0; t <= 2 * m - width; ++t)
                    local.within[t] += ((x >> t) & ((1 << width) - 1)) == 0;
            }
            if (full) {
                for (int j = end[i]; j < n; ++j)
                    ++local.distinct[bucket(u ^ words[j])];
            }
        }
#pragma omp critical
        {
            for (int i = 0; i < cells; ++i) {
                total.distinct[i] += 2 * local.distinct[i];
                total.same[i] += 2 * local.same[i];
            }
            for (int t = 0; t <= 2 * m - width; ++t)
                total.within[t] += 2 * local.within[t];
        }
    }
    total.same[bucket(0)] += n;
    for (int a = 0; a <= 2 * m; ++a)
        for (int c = 0; c <= m; ++c) {
            int i = stride * a + c;
            if (total.same[i] || total.distinct[i])
                std::cout << "H " << a << " " << c << " " << total.distinct[i] << " "
                          << total.same[i] << "\n";
        }
    // Direct collisions of runs of width consecutive bits, at each cut.
    std::vector<U> freq((2 * m - width + 1) << width);
    for (auto &r : rows) {
        Big x = (Big(r.high) << 64) | r.word;
        for (int t = 0; t <= 2 * m - width; ++t)
            ++freq[(t << width) + int((x >> t) & ((1 << width) - 1))];
    }
    for (int t = 0; t <= 2 * m - width; ++t) {
        U all = 0, same = n + total.within[t];
        for (int d = 0; d < (1 << width); ++d) {
            U v = freq[(t << width) + d];
            all += v * v;
        }
        std::cout << "R " << t << " " << width << " " << all - same << " " << same << "\n";
    }
}

// Split the m symbols into groups of four. For each pair of groups,
// a 16-bit table produces all two-symbol projections exactly.
void projections() {
    int groups = (m + 3) / 4;
    std::vector<std::vector<unsigned char>> bytes(groups,
                                                  std::vector<unsigned char>(rows.size()));
    for (std::size_t i = 0; i < rows.size(); ++i) {
        auto &r = rows[i];
        Big word = (Big(r.high) << 64) | r.word;
        for (int g = 0; g < groups; ++g)
            bytes[g][i] = (word >> (8 * g)) & 255;
    }
    U out[Max][Max] = {};
#pragma omp parallel for schedule(dynamic)
    for (int g = 0; g < groups; ++g)
        for (int h = g; h < groups; ++h) {
            std::vector<unsigned> joint(65536);
            for (std::size_t j = 0; j < rows.size(); ++j)
                ++joint[bytes[g][j] + (int(bytes[h][j]) << 8)];
            for (int a = 4 * g; a < std::min(4 * g + 4, m); ++a)
                for (int b = std::max(4 * h, a); b < std::min(4 * h + 4, m); ++b) {
                    U mass[16] = {};
                    for (int v = 0; v < 65536; ++v) {
                        int p = (v >> (2 * (a % 4))) & 3;
                        int q = (v >> (8 + 2 * (b % 4))) & 3;
                        mass[p + 4 * q] += joint[v];
                    }
                    for (auto value : mass)
                        out[a][b] += value * value;
                }
        }
    for (int a = 0; a < m; ++a)
        for (int b = a; b < m; ++b)
            std::cout << "P " << a << " " << b << " " << out[a][b] << "\n";
}
} // namespace

int main() {
    int top, quad;
    if (!(std::cin >> top >> quad) || top < 8 || top > Max || quad > 28 || quad < 0) return 1;
    powers[0] = 1;
    for (int i = 1; i <= top; ++i)
        powers[i] = 3 * powers[i - 1];
    for (m = 8; m <= top; ++m) {
        if (!(std::cin >> target)) return 1;
        for (int j = 1; j <= 2 * m; ++j)
            if (!(std::cin >> barrier[j] >> floor_w[j])) return 1;
        eligible = heavy = kept_heavy = 0;
        rows.clear();
        lift(0, 0, 0);
        std::cout << "M " << m << " " << eligible << " " << heavy << " " << rows.size() << " "
                  << kept_heavy << "\n";
        count_pairs(m <= quad);
        projections();
        std::cout << std::flush;
    }
}
