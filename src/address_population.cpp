// Complete positive shells for the aggregate address and projection tests.
// Thresholds are supplied as integers. Only the final tally uses a projection.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <memory>
#include <omp.h>
#include <stdexcept>
#include <vector>

namespace {
using U = std::uint64_t;
using Big = unsigned __int128;
constexpr int bins = 512, width = 1024;
int m, need[161], threshold, max_u, shift, sigma, t, d;
U three[41], inv[41];

struct Chunk {
    unsigned factor, offset, weight, minimum;
};
struct Table {
    int len, mask;
    std::vector<Chunk> entries;
    void init(int start, int length) {
        len = length;
        mask = (1 << len) - 1;
        entries.clear();
        for (int r = 0; r <= mask; ++r) {
            unsigned x = r, w = 0;
            int a = 0;
            for (int i = 1; i <= len; ++i) {
                w += x & 1;
                x = x & 1 ? (3 * x + 1) / 2 : x / 2;
                a = std::max(a, need[start + i] - int(w));
            }
            entries.push_back({unsigned(three[w]), x, w, unsigned(a)});
        }
    }
    // Incoming weight suffices to check every prefix within the block.
    bool apply(Big &x, unsigned &w) const {
        const auto &e = entries[U(x) & mask];
        if (w < e.minimum)
            return false;
        w += e.weight;
        x = (x >> len) * e.factor + e.offset;
        return true;
    }
};
Table last, first, suffix[3], blocks[8];
std::vector<int> choices[41];
int cut;
struct Row {
    U key, addr, n;
};
struct Counter {
    U count[4][8][width]{}, N = 0, B = 0, H = 0, clipped = 0, total = 0;
    std::vector<Row> groups[bins];
    void finish(Big x, int v, int u, U s, U n, int w, U xs) {
        // After the weight cutoff X_(2m) < 2^(1.22m+3). Even an
        // all-odd continuation fits comfortably in 128 bits.
        ++N;
        unsigned weight = v;
        bool safe = true;
        unsigned r[8];
        for (int j = 0; j < 8; ++j) {
            const auto &tab = blocks[j];
            r[j] = U(x) & tab.mask;
            const auto &e = tab.entries[r[j]];
            // Exploratory. The continuation can still pass on weight alone.
            if (int(weight) - v + 2 * m - 2 * m * j / 8 >= threshold)
                ++count[3][j][r[j]];
            safe &= weight >= e.minimum;
            weight += e.weight;
            x = (x >> tab.len) * e.factor + e.offset;
            ++count[0][j][r[j]];
        }
        if (int(weight) - v < threshold)
            return;
        ++B;
        for (int j = 0; j < 8; ++j)
            ++count[1][j][r[j]];
        if (!safe)
            return;
        ++H;
        for (int j = 0; j < 8; ++j)
            ++count[2][j][r[j]];
        if (u > max_u)
            return;
        ++clipped;
        int j = w + u - shift;
        if (j < 0 || j > 40)
            throw std::logic_error("trit depth");
        U key = (((s * 64 + w) * 64 + u) * 64 + v);
        U addr = (xs + three[w] * (n >> sigma)) % three[j];
        groups[(key * 11400714819323198485ULL) >> 55].push_back({key, addr, n});
    }
    void extend(int i, int v, U n, U y, int w, U xs) {
        if (i == sigma) {
            w = v;
            xs = y;
        }
        if (i < cut) {
            for (int p = 0; p <= 1; ++p) {
                if (v + p < need[i + 1])
                    continue;
                U bit = (y & 1) ^ p, z = y + bit * three[v];
                extend(i + 1, v + p, n + (bit << i), p ? (3 * z + 1) / 2 : z / 2, w, xs);
            }
            return;
        }
        // Vary the remaining low bits in order of the residue of X_cut.
        // three[v] is odd. Add the shell bit separately, once.
        total += choices[v].size();
        for (int a : choices[v]) {
            U q = ((a - y) * inv[v] & last.mask) + (U(1) << last.len);
            const auto &e = last.entries[a];
            unsigned weight = v + e.weight;
            Big x = ((y + Big(three[v]) * q) >> last.len) * e.factor + e.offset;
            if (!first.apply(x, weight))
                continue;
            int u = weight;
            U s = U(x) & ((U(1) << d) - 1);
            if (!suffix[0].apply(x, weight) || !suffix[1].apply(x, weight) ||
                !suffix[2].apply(x, weight) || 5 * int(weight) >= 7 * m)
                continue;
            finish(x, weight, u, s, n + (q << i), w, xs);
        }
    }
};

void shell() {
    d = (69 * m) / 100;
    t = 2 * m - d;
    sigma = (62 * m) / 100;
    cut = std::max(sigma, m - 9);
    last.init(cut, m - cut);
    first.init(m, t - m);
    for (int i = 0; i < 3; ++i)
        suffix[i].init(t + d * i / 3, d * (i + 1) / 3 - d * i / 3);
    for (int j = 0; j < 8; ++j)
        blocks[j].init(2 * m + 2 * m * j / 8, 2 * m * (j + 1) / 8 - 2 * m * j / 8);
    for (int v = 0; v <= cut; ++v) {
        choices[v].clear();
        for (int a = 0; a <= last.mask; ++a)
            if (int(last.entries[a].minimum) <= v)
                choices[v].push_back(a);
    }
    int split = std::min(12, sigma);
    Table start;
    start.init(0, split);
    int workers = std::min(2, omp_get_max_threads());
    auto cs = std::make_unique<Counter[]>(workers);
#pragma omp parallel for schedule(dynamic) num_threads(workers)
    for (int n = 0; n <= start.mask; ++n) {
        auto e = start.entries[n];
        if (e.minimum == 0)
            cs[omp_get_thread_num()].extend(split, e.weight, n, e.offset, 0, 0);
    }
    auto &r = cs[0];
    for (int k = 1; k < workers; ++k) {
        auto &q = cs[k];
        r.N += q.N;
        r.B += q.B;
        r.H += q.H;
        r.clipped += q.clipped;
        r.total += q.total;
        for (int p = 0; p < 4; ++p)
            for (int j = 0; j < 8; ++j)
                for (int i = 0; i <= blocks[j].mask; ++i)
                    r.count[p][j][i] += q.count[p][j][i];
    }
    std::cout << "S " << m << ' ' << r.total << ' ' << r.N << ' ' << r.B << ' ' << r.H << ' '
              << r.clipped << '\n';
    for (int p = 0; p < 4; ++p)
        for (int j = 0; j < 8; ++j) {
            std::cout << "K " << m << ' ' << p << ' ' << j;
            for (int i = 0; i <= blocks[j].mask; ++i)
                std::cout << ' ' << r.count[p][j][i];
            std::cout << '\n';
        }
    // Only groups with at least three distinct addresses can pass.
    for (int b = 0; b < bins; ++b) {
        auto &g = cs[0].groups[b];
        for (int k = 1; k < workers; ++k) {
            auto &z = cs[k].groups[b];
            g.insert(g.end(), z.begin(), z.end());
            std::vector<Row>().swap(z);
        }
        std::sort(g.begin(), g.end(), [](const Row &a, const Row &b) {
            return a.key != b.key ? a.key < b.key : a.n < b.n;
        });
        for (size_t i = 0, end = 0; i < g.size(); i = end) {
            U second = ~U(0);
            bool ok = false;
            for (end = i + 1; end < g.size() && g[end].key == g[i].key; ++end) {
                U x = g[end].addr;
                if (x == g[i].addr)
                    continue;
                if (second == ~U(0))
                    second = x;
                if (second != x)
                    ok = true;
            }
            if (!ok)
                continue;
            std::cout << "G " << m << ' ' << g[i].key;
            for (size_t a = i; a < end; ++a)
                std::cout << ' ' << g[a].n << ' ' << g[a].addr;
            std::cout << '\n';
        }
        std::vector<Row>().swap(g);
    }
    std::cout << "E " << m << std::endl;
    std::cerr << "Completed shell " << m << '\n';
}
} // namespace
int main() {
    std::ios_base::sync_with_stdio(false);
    three[0] = 1;
    for (int i = 0; i <= 40; ++i) {
        if (i)
            three[i] = three[i - 1] * 3;
        inv[i] = 1;
        for (int k = 0; k < 6; ++k)
            inv[i] *= 2 - inv[i] * three[i];
    }
    while (std::cin >> m >> threshold >> max_u >> shift) {
        if (m < 8 || m > 40)
            return 1;
        for (int i = 1; i <= 4 * m; ++i)
            if (!(std::cin >> need[i]))
                return 1;
        shell();
    }
}
