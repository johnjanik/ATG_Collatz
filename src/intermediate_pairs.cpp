// Complete agreement histograms. Input thresholds come from integer comparisons.
// Count all pairs per parity block, then subtract the union of the two short ranges.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <omp.h>
#include <sstream>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
using Wide = unsigned __int128;
using Hist = std::array<U, 33>;

namespace {
struct Row {
    U parity, Z;
    unsigned n; // offset in the shell, preserves all pair differences
};

struct Shell {
    int m, k, need[65];
    U start_radius, end_radius;
    U power[33]{1};
    std::vector<Row> rows;
    U high = 0;
    void visit(int i, unsigned n, int w, U x) {
        if (i < m) {
            for (int e = 0; e < 2; ++e) {
                if (w + e < need[i + 1])
                    continue;
                // Supply bit i of n. X_i changes by 3^w, so the two
                // possible parities determine the two input lifts.
                unsigned bit = (x & 1) ^ e;
                U state = x + bit * power[w];
                visit(i + 1, n + (bit << i), w + e, e ? (3 * state + 1) / 2 : state / 2);
            }
            return;
        }
        Wide y = x + power[w]; // the shell bit
        for (; i < 2 * m; ++i) {
            bool e = y & 1;
            w += e;
            if (w < need[i + 1])
                return;
            y = e ? (3 * y + 1) / 2 : y / 2;
        }
        if (5 * w >= 7 * m)
            return;
        U parity = 0;
        for (int h = 0; h < 2 * m; ++h) {
            U e = y & 1;
            parity |= e << h;
            y = e ? (3 * y + 1) / 2 : y / 2;
        }
        if (y > std::numeric_limits<U>::max())
            throw std::overflow_error("endpoint");
        rows.push_back({parity, U(y), n});
        high += (__builtin_popcountll(parity) >= k);
    }
};

struct Counts {
    Hist all{}, near_start{}, near_end{}, both{};
    U viable = 0, squares = 0, peak = 0;
};

// Tile the hot loop so that both word lists fit in L1. Each unordered
// pair contributes twice in the CSV. Each packed letter uses two bits.
static void all_pairs(const std::vector<Row> &group, U mask, Hist &result) {
    const int n = int(group.size());
    std::vector<U> p(n);
    for (int i = 0; i < n; ++i)
        p[i] = group[i].parity;
    constexpr int tile = 1024;
    for (int v = 0; v < n; v += tile) {
        int end = std::min(v + tile, n);
        for (int i = 0; i < end; ++i) {
            U a = p[i];
            int j = std::max(i + 1, v);
            for (; j < end; ++j) {
                U t = a ^ p[j];
                ++result[__builtin_popcountll(~(t | (t >> 1)) & mask)];
            }
        }
    }
}

static int agreement(const Row &a, const Row &b, U mask) {
    U t = a.parity ^ b.parity;
    return __builtin_popcountll(mask & ~(t | (t >> 1)));
}

static void subtract_ranges(std::vector<Row> &g, U mask, const Shell &s, Counts &c) {
    std::sort(g.begin(), g.end(), [](auto &a, auto &b) { return a.n < b.n; });
    for (size_t i = 0; i < g.size(); ++i)
        for (size_t k = i + 1; k < g.size() && g[k].n - g[i].n <= s.start_radius; ++k) {
            int a = agreement(g[i], g[k], mask);
            ++c.near_start[a];
            U dz = std::max(g[k].Z, g[i].Z) - std::min(g[k].Z, g[i].Z);
            c.both[a] += dz <= s.end_radius;
        }
    std::sort(g.begin(), g.end(), [](auto &a, auto &b) { return a.Z < b.Z; });
    for (size_t i = 0; i < g.size(); ++i)
        for (size_t k = i + 1; k < g.size() && g[k].Z - g[i].Z <= s.end_radius; ++k)
            ++c.near_end[agreement(g[i], g[k], mask)];
}

void run(const Shell &s, int j) {
    const int m = s.m, left = 2 * m * j / 8, right = 2 * m * (j + 1) / 8;
    U mask = 0;
    for (int i = 0; i < m; ++i)
        if (2 * i + 1 < left || 2 * i >= right)
            mask |= U(1) << (2 * i);
    int outside = __builtin_popcountll(mask);
    int bins = 1 << (right - left);
    Counts c;
    std::vector<std::vector<Row>> groups(bins);
    for (const Row &row : s.rows) {
        if (__builtin_popcountll(row.parity & ((U(1) << left) - 1)) + 2 * m - left < s.k)
            continue;
        // The entire block parity word is a bijection of the entrance residue.
        groups[(row.parity >> left) & (bins - 1)].push_back(row);
    }
    for (auto &g : groups) {
        U n = g.size();
        c.viable += n;
        c.squares += n * n;
        c.peak = std::max(c.peak, n);
        all_pairs(g, mask, c.all);
        subtract_ranges(g, mask, s, c);
    }
    std::ostringstream output;
    U total = 0;
    for (int a = 0; a <= outside; ++a) {
        U all = c.all[a], x = c.near_start[a], y = c.near_end[a], z = c.both[a];
        if (x + y > all + z || z > x || z > y)
            throw std::logic_error("inclusion-exclusion");
        total += 2 * all;
        output << m << ',' << j << ',' << left << ',' << right - left << ',' << outside << ','
               << s.rows.size() << ',' << s.high << ',' << c.viable << ',' << c.peak << ',' << a
               << ',' << 2 * all << ',' << 2 * x << ',' << 2 * y << ',' << 2 * z << ','
               << 2 * (all + z - x - y) << '\n';
    }
    if (total + c.viable != c.squares)
        throw std::logic_error("bin sums");
#pragma omp ordered
    std::cout << output.str();
}
} // namespace

int main() {
    std::cout
        << "m,block,left,length,outside,N,B,viable,peak,A,pairs,near_start,near_end,both,far\n";
    for (;;) {
        Shell s{};
        if (!(std::cin >> s.m >> s.k >> s.start_radius >> s.end_radius))
            break;
        if (s.m < 8 || s.m > 32)
            return 1;
        for (int i = 1; i <= s.m; ++i)
            s.power[i] = 3 * s.power[i - 1];
        for (int i = 1; i <= 2 * s.m; ++i)
            if (!(std::cin >> s.need[i]))
                return 1;
        double start = omp_get_wtime();
        s.visit(0, 0, 0, 0);
        std::cerr << "m=" << s.m << " N=" << s.rows.size() << " B=" << s.high << '\n';
        // Static pairs of consecutive blocks limit memory to two copies.
        for (int j = 0; j < 8; j += 2) {
#pragma omp parallel for ordered num_threads(2)
            for (int k = j; k < j + 2; ++k) {
                run(s, k);
            }
            std::cout.flush();
            std::cerr << "  through block " << j + 1 << " in " << omp_get_wtime() - start
                      << "s\n";
        }
    }
}
