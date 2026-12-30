// Enumerate S once. Keep each input as a separate observation through 4m.
// The low and high halves of a counter count all eligible and high rows.
#include <algorithm>
#include <array>
#include <cstdint>
#include <immintrin.h>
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
constexpr int batch = 1024;
int m, k, need[83];
U power[33], inverse[33];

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
std::vector<int> allowed[33];

template <int B> struct Bin {
    static constexpr int zsize = 1 << (2 * B);
    U count[10 * zsize]{};
    Code buf[batch];
    int used = 0;
    void flush() {
        constexpr Code mask = zsize - 1;
        constexpr Code stripe = B == 2 ? (3u | (3u << 10)) : (3u | (3u << 10) | (3u << 20));
        for (int h = 0; h < used; ++h) {
            Code u = buf[h];
            U inc = 1 + (U(u >> 31) << 32);
            for (int i = 0; i < 5; ++i) {
                count[i * zsize + ((u >> (2 * B * i)) & mask)] += inc;
#if defined(__BMI2__)
                unsigned z = _pext_u32(u >> (2 * i), stripe);
#else
                unsigned z = 0;
                for (int a = 0; a < B; ++a)
                    z |= ((u >> (2 * i + 10 * a)) & 3u) << (2 * a);
#endif
                count[(5 + i) * zsize + z] += inc;
            }
        }
        used = 0;
    }
    void push(Code x) {
        buf[used++] = x;
        if (used == batch)
            flush();
    }
};
template <int B> struct Worker {
    std::vector<Bin<B>> bins[8];
    U N = 0, high = 0;
    void finish(Big y) {
        ++N;
        int w = 0, idx[8];
        Big word = 0;
        for (int j = 0; j < 8; ++j) {
            int left = m * j / 4;
            auto &t = block[j];
            const Step &s = t.data[U(y) & t.mask];
            idx[j] = w + 2 * m - left >= k ? int(s.bits) : -1;
            word |= Big(s.bits) << left;
            w += s.odds;
            y = (y >> t.len) * s.factor + s.add;
        }
        high += w >= k;
        // Double the parity word for cyclic reading, using the low 128 bits.
        // The last possible bit read is below 2m + 10B <= 112.
        word |= word << (2 * m);
        for (int j = 0; j < 8; ++j)
            if (idx[j] >= 0) {
                int right = m * (j + 1) / 4;
                int pos = right + (right & 1);
                Code list = Code(word >> pos) & ((1u << (10 * B)) - 1);
                bins[j][idx[j]].push(list | (Code(w >= k) << 31));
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

template <int B> void shell() {
    double start = omp_get_wtime();
    int cut = m - 9;
    last.init(cut, 9);
    for (int i = 0; i < 4; ++i)
        past[i].init(m + m * i / 4, m * (i + 1) / 4 - m * i / 4);
    for (int j = 0; j < 8; ++j) {
        int l = m * j / 4, r = m * (j + 1) / 4;
        if (l / 2 + m - (r + 1) / 2 < 5 * B)
            throw std::logic_error("short outside");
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
    std::vector<Worker<B>> workers(nt);
    for (auto &w : workers)
        for (int j = 0; j < 8; ++j)
            w.bins[j].resize(block[j].mask + 1);
#pragma omp parallel num_threads(nt)
    {
        auto &w = workers[omp_get_thread_num()];
#pragma omp for schedule(dynamic) nowait
        for (int h = 0; h <= first.mask; ++h) {
            const auto &s = first.data[h];
            if (!s.need)
                w.visit(split, s.odds, s.add);
        }
        for (auto &v : w.bins)
            for (auto &x : v)
                x.flush();
    }
    U N = 0, high = 0;
    for (auto &w : workers) {
        N += w.N;
        high += w.high;
    }
    if (N > std::numeric_limits<Code>::max())
        throw std::overflow_error("counter width");
    constexpr int width = Bin<B>::zsize;
    // Binary records are little endian. Each word has 10 consecutive
    // vectors of 4^B counters, in consecutive then interlaced order.
    std::cout.write(reinterpret_cast<const char *>(&N), sizeof N);
    std::cout.write(reinterpret_cast<const char *>(&high), sizeof high);
    for (int j = 0; j < 8; ++j)
        for (int x = 0; x <= block[j].mask; ++x) {
            U cells[10 * width]{};
            for (auto &w : workers)
                for (int c = 0; c < 10 * width; ++c)
                    cells[c] += w.bins[j][x].count[c];
            std::cout.write(reinterpret_cast<const char *>(cells), sizeof cells);
        }
    std::cout.flush();
    if (!std::cout)
        throw std::runtime_error("output");
    std::cerr << "m=" << m << " N=" << N << " B=" << high << " seconds=" << omp_get_wtime() - start
              << '\n';
}
} // namespace
int main(int argc, char **argv) {
    const bool three_test = argc == 2 && std::string(argv[1]) == "--test-three";
    if (argc > 1 && !three_test)
        return 1;
    U one = 1;
    if (*reinterpret_cast<unsigned char *>(&one) != 1)
        return 2;
    for (int i = 0; i <= 32; ++i) {
        power[i] = i ? 3 * power[i - 1] : 1;
        inverse[i] = 1;
        for (int t = 0; t < 6; ++t)
            inverse[i] *= 2 - inverse[i] * power[i];
    }
    while (std::cin >> m >> k) {
        if (m < 21 || m > 41)
            return 1;
        for (int i = 1; i <= 2 * m; ++i)
            if (!(std::cin >> need[i]))
                return 1;
        if (m == 41 || three_test)
            shell<3>();
        else
            shell<2>();
    }
}
