// Complete integer shells. The low input lifts and step tables follow
// exceptional_lists.cpp. Each survivor contributes once after mergers.
// The binary stream is an intermediate, consumed by parity_split_count.cpp.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using U = std::uint64_t;
using Big = unsigned __int128;
using Code = std::uint32_t;
int m, k, need[85];
U power[34], inverse[34];

// Based on intermediate_spectrum.cpp. Each lookup is the exact map on
// the low input bits. On lifting, the quotient contributes factor * high.
struct Step {
    unsigned factor, add, odds, need, bits;
};
struct Table {
    int len, mask;
    std::vector<Step> data;
    void init(int start, int length) {
        len = length;
        mask = (1 << len) - 1;
        data.clear();
        for (int a = 0; a <= mask; ++a) {
            unsigned y = a, w = 0, bits = 0;
            int limit = 0;
            for (int t = 0; t < length; ++t) {
                unsigned bit = y & 1;
                bits |= bit << t;
                w += bit;
                y = bit ? (3 * y + 1) / 2 : y / 2;
                if (start >= 0)
                    limit = std::max(limit, need[start + t + 1] - int(w));
            }
            data.push_back({unsigned(power[w]), y, w, unsigned(limit), bits});
        }
    }
};
Table last, past[4], block[8];
std::vector<int> allowed[34];

struct Mass {
    U n = 0, high = 0;
};
struct Worker {
    std::vector<Mass> bins[8];
    std::vector<U> left, right;
    U N = 0, high = 0, sumY = 0, sumZ = 0;
    void finish(Big y) {
        ++N;
        sumY += U(y);
        int w = 0;
        unsigned idx[8];
        Big word = 0;
        for (int j = 0; j < 8; ++j) {
            int a = m * j / 4;
            auto &table = block[j];
            auto &s = table.data[U(y) & table.mask];
            idx[j] = w + 2 * m - a >= k ? s.bits : unsigned(table.mask + 1);
            word |= Big(s.bits) << a;
            w += s.odds;
            y = (y >> table.len) * s.factor + s.add;
        }
        sumZ += U(y);
        const bool hit = w >= k;
        high += hit;
        // One extra unreported cell holds the ineligible rows.
        for (int j = 0; j < 8; ++j) {
            auto &h = bins[j][idx[j]];
            ++h.n;
            h.high += hit;
        }
        if (!left.empty()) {
            const U inc = 1 + (U(hit) << 32);
            unsigned a = unsigned(word) & ((1u << 26) - 1);
            unsigned b = unsigned(word >> (2 * m - 26));
            left[a] += inc;
            if (w - __builtin_popcount(b) + 26 >= k)
                right[b] += inc;
        }
    }
    void visit(int i, unsigned w, U y) {
        if (i < m - last.len) {
            for (int e = 0; e < 2; ++e) {
                if (int(w) + e < need[i + 1])
                    continue;
                U x = y + ((y & 1) ^ e) * power[w];
                visit(i + 1, w + e, e ? (3 * x + 1) / 2 : x / 2);
            }
            return;
        }
        for (int a : allowed[w]) {
            U q = (((a - y) * inverse[w]) & last.mask) + (U(1) << last.len);
            const auto &s = last.data[a];
            Big x = ((y + Big(q) * power[w]) >> last.len) * s.factor + s.add;
            unsigned count = w + s.odds;
            bool ok = true;
            for (auto &tab : past) {
                const auto &step = tab.data[U(x) & tab.mask];
                if (count < step.need) {
                    ok = false;
                    break;
                }
                x = (x >> tab.len) * step.factor + step.add;
                count += step.odds;
            }
            if (ok && 5 * int(count) < 7 * m)
                finish(x);
        }
    }
};

void emit(U value) { std::cout.write(reinterpret_cast<const char *>(&value), sizeof value); }
void shell(bool windows) {
    double start = omp_get_wtime();
    int cut = m - 9;
    last.init(cut, 9);
    for (int i = 0; i < 4; ++i)
        past[i].init(m + m * i / 4, m * (i + 1) / 4 - m * i / 4);
    for (int j = 0; j < 8; ++j) {
        int l = m * j / 4, r = m * (j + 1) / 4;
        block[j].init(-1, r - l);
    }
    for (int v = 0; v <= cut; ++v) {
        allowed[v].clear();
        for (int a = 0; a <= last.mask; ++a)
            if (int(last.data[a].need) <= v)
                allowed[v].push_back(a);
    }
    Table first;
    int split = std::min(cut, 12);
    first.init(0, split);
    int nt = std::min(2, omp_get_max_threads());

    std::vector<Worker> workers(nt);
    for (auto &w : workers) {
        for (int j = 0; j < 8; ++j)
            w.bins[j].resize(block[j].mask + 2);
        if (windows) {
            w.left.resize(1u << 26);
            w.right.resize(1u << 26);
        }
    }
#pragma omp parallel num_threads(nt)
    {
        auto &w = workers[omp_get_thread_num()];
#pragma omp for schedule(dynamic)
        for (int h = 0; h <= first.mask; ++h) {
            const auto &s = first.data[h];
            if (!s.need)
                w.visit(split, s.odds, s.add);
        }
    }
    U N = 0, B = 0, Y = 0, Z = 0;
    for (auto &w : workers) {
        N += w.N;
        B += w.high;
        Y += w.sumY;
        Z += w.sumZ;
    }
    if (windows && N > std::numeric_limits<Code>::max())
        throw std::overflow_error("packed counter");
    emit(m);
    emit(N);
    emit(B);
    emit(Y);
    emit(Z);
    emit(windows);
    for (int j = 0; j < 8; ++j) {
        U all = 0, good = 0;
        for (int x = 0; x <= block[j].mask + 1; ++x) {
            U n = 0, b = 0;
            for (auto &w : workers) {
                n += w.bins[j][x].n;
                b += w.bins[j][x].high;
            }
            if (x <= block[j].mask) {
                emit(n);
                emit(b);
                good += b;
            }
            all += n;
        }
        if (all != N || good != B)
            throw std::logic_error("ineligible high row");
    }
    if (windows) {
        for (int h = 0; h < 2; ++h) {
            auto &v = h ? workers[0].right : workers[0].left;
            for (int i = 1; i < nt; ++i) {
                auto &other = h ? workers[i].right : workers[i].left;
                for (size_t p = 0; p < v.size(); ++p)
                    v[p] += other[p];
            }
            std::cout.write(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(U));
        }
    }
    std::cout.flush();
    if (!std::cout)
        throw std::runtime_error("output");
    std::cerr << "m=" << m << " N=" << N << " B=" << B << " time=" << omp_get_wtime() - start
              << " s\n";
}
} // namespace
int main(int argc, char **argv) {
    const bool force = argc == 2 && std::string(argv[1]) == "--windows";
    if (argc > 1 && !force)
        return 1;
    U one = 1;
    if (*reinterpret_cast<unsigned char *>(&one) != 1)
        return 2;
    for (int i = 0; i <= 33; ++i) {
        power[i] = i ? 3 * power[i - 1] : 1;
        inverse[i] = 1;
        for (int s = 0; s < 6; ++s)
            inverse[i] *= 2 - inverse[i] * power[i];
    }
    if (!(std::cin >> m >> k) || m < 13 || m > 42)
        return 1;
    for (int i = 1; i <= 2 * m; ++i)
        if (!(std::cin >> need[i]))
            return 1;
    shell(force || (m >= 32 && m <= 40));
}
