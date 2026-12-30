// Exact shell lifting used by the agreement and interval censuses.
#pragma once
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace lifted {
using U = std::uint64_t;
using Wide = unsigned __int128;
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
} // namespace lifted
