// Exact ordered pairs on the fixed shell. The driver supplies all thresholds
// from integer powers. The largest shell has fewer than 2^56 ordered pairs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
using U = std::uint64_t;
using Big = unsigned __int128;
constexpr int limit = 28;
using Counts = std::array<U, 2 * limit + 1>;
struct History {
    Big terminal;
    U word;
    bool operator<(const History &other) const { return terminal < other.terminal; }
};

int m, cut, barrier[2 * limit + 1], floor_weight[2 * limit + 1];
U p3[limit + 1], eligible, heavy, deep_hits, deep;
std::vector<History> kept, late;

// As in four_block.cpp, x=T^t(a) for the low t-bit address a.
void lift(int t, int w, U x) {
    if (t < m) {
        for (int d = 0; d < 2; ++d) {
            if (w + d < barrier[t + 1]) continue;
            U y = x + ((x ^ d) & 1) * p3[w];
            lift(t + 1, w + d, d ? (3 * y + 1) / 2 : y / 2);
        }
        return;
    }
    Big y = x + p3[w];  // Set the shell digit once and for all.
    for (int j = m + 1; j <= 2 * m; ++j) {
        const int d = y & 1;
        w += d;
        if (w < barrier[j]) return;
        y = d ? (3 * y + 1) / 2 : y / 2;
    }
    if (5 * w >= 7 * m) return;
    ++eligible;
    U word = 0;
    int a = 0;
    bool dip = false, early = false;
    History at_cut{};
    for (int j = 0; j < 2 * m; ++j) {
        const U d = y & 1;
        a += d;
        word |= d << j;
        dip |= w + a < floor_weight[j + 1];
        y = d ? (3 * y + 1) / 2 : y / 2;
        if (j + 1 == 27 * m / 20) {
            at_cut = {y, word};
            early = dip;
        }
    }
    heavy += a >= cut;
    if (dip) {
        if (!early) late.push_back(at_cut);
        ++deep;
        deep_hits += a >= cut;
    } else {
        // Even the all-odd bound (3/2)^(4m) * 2^(m+1) fits in 128 bits.
        kept.push_back({y, word});
    }
}

void pairs(std::vector<History> &group, int length) {
    std::sort(group.begin(), group.end());
    const int count = static_cast<int>(group.size());
    std::vector<U> word(count);
    std::vector<int> end(count);
    for (int i = 0; i < count;) {
        int next = i + 1;
        while (next < count && group[next].terminal == group[i].terminal) ++next;
        for (int j = i; j < next; ++j) {
            end[j] = next;
            word[j] = group[j].word;
        }
        i = next;
    }
    Counts distinct{}, merged{};
    // Compute the upper triangle once. Bin by total agreements.
    // Separate equal terminal states, even for different starting words.
#pragma omp parallel
    {
        Counts diff{}, same{};
#pragma omp for schedule(dynamic, 128)
        for (int i = 0; i < count; ++i) {
            const U x = word[i];
            for (int j = i + 1; j < end[i]; ++j)
                ++same[length - __builtin_popcountll(x ^ word[j])];
            for (int j = end[i]; j < count; ++j)
                ++diff[length - __builtin_popcountll(x ^ word[j])];
        }
#pragma omp critical
        {
            for (int a = 0; a <= length; ++a) {
                distinct[a] += 2 * diff[a];
                merged[a] += 2 * same[a];
            }
        }
    }
    merged[length] += count;
    for (int a = 0; a <= length; ++a)
        std::cout << m << ' ' << a << ' ' << distinct[a] << ' ' << merged[a] << '\n';
    std::cout << std::flush;
}
}  // namespace

int main() {
    int top;
    if (!(std::cin >> top) || top < 8 || top > limit) return 1;
    p3[0] = 1;
    for (int j = 1; j <= top; ++j) p3[j] = 3 * p3[j - 1];
    for (m = 8; m <= top; ++m) {
        if (!(std::cin >> cut)) return 1;
        for (int j = 1; j <= 2 * m; ++j)
            if (!(std::cin >> barrier[j] >> floor_weight[j])) return 1;
        eligible = heavy = deep_hits = deep = 0;
        kept.clear();
        late.clear();
        lift(0, 0, 0);
        std::cout << m << " -1 " << eligible << ' ' << heavy << ' ' << deep << ' '
                  << deep_hits << ' ' << late.size() << '\n';
        pairs(kept, 2 * m);
        pairs(late, 27 * m / 20);
    }
}
