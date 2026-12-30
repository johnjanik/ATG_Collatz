// Test all closed value intervals through each eligible row in three orders.
// Prefixes end only at tie boundaries. An interval may include one value.
#include "intermediate_shell.h"
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>

namespace {
using lifted::Shell;
using lifted::U;
using I = __int128;
using Id = std::uint32_t;

struct Mark {
    Id id, before, after;
};
struct Point {
    Id first, stop;
    I left;
};

void sweep(const std::vector<Id> &order, const std::vector<U> &keys, const std::vector<int> &words,
           int q, U threshold, int flag, std::vector<int> &pass) {
    std::vector<std::vector<Mark>> byword(q);
    Id total = 0;
    for (size_t i = 0; i < order.size();) {
        size_t e = i + 1;
        while (e < order.size() && keys[order[e]] == keys[order[i]])
            ++e;
        Id before = total;
        for (size_t h = i; h < e; ++h)
            total += words[order[h]] >= 0;
        for (size_t h = i; h < e; ++h) {
            Id z = order[h];
            if (words[z] >= 0)
                byword[words[z]].push_back({z, before, total});
        }
        i = e;
    }
    // q * word count - threshold * total count, in units of 10^-16.
    auto value = [&](Id n, Id count) {
        return I(q) * n * 10000000000000000LL - I(threshold) * count;
    };
    std::vector<Point> pts;
    for (auto &g : byword) {
        pts.clear();
        I high = 0;
        for (Id i = 0; i < g.size();) {
            Id e = i + 1;
            while (e < g.size() && g[e].before == g[i].before)
                ++e;
            pts.push_back({i, e, high});
            high = std::max(high, value(e, g[i].after));
            i = e;
        }
        I low = value(g.size(), total);
        for (auto it = pts.rbegin(); it != pts.rend(); ++it) {
            if (low >= it->left)
                for (Id k = it->first; k < it->stop; ++k)
                    pass[g[k].id] |= flag;
            low = std::min(low, value(it->first, g[it->first].before));
        }
    }
}
void scan(const Shell &s, U threshold) {
    size_t N = s.rows.size();
    if (N >= std::numeric_limits<Id>::max())
        throw std::overflow_error("row id");
    std::array<std::vector<U>, 3> keys;
    std::array<std::vector<Id>, 3> orders;
    for (auto &r : s.rows) {
        lifted::Wide y = r.n + (U(1) << s.m);
        for (int i = 0; i < 2 * s.m; ++i)
            y = (y & 1) ? (3 * y + 1) / 2 : y / 2;
        if (y > std::numeric_limits<U>::max())
            throw std::overflow_error("middle");
        keys[0].push_back(r.n);
        keys[1].push_back(U(y));
        keys[2].push_back(r.Z);
    }
    for (int i = 0; i < 3; ++i) {
        auto &v = orders[i];
        v.resize(N);
        std::iota(v.begin(), v.end(), 0);
        std::sort(v.begin(), v.end(), [&](Id a, Id b) { return keys[i][a] < keys[i][b]; });
    }
    for (int j = 0; j < 8; ++j) {
        int a = s.m * j / 4, q = 1 << (s.m * (j + 1) / 4 - a);
        std::vector<int> words(N, -1), pass(N);
        for (Id i = 0; i < N; ++i) {
            U w = s.rows[i].parity;
            if (__builtin_popcountll(w & ((U(1) << a) - 1)) + 2 * s.m - a >= s.k)
                words[i] = (w >> a) & (q - 1);
        }
        for (int i = 0; i < 3; ++i)
            sweep(orders[i], keys[i], words, q, threshold, 1 << i, pass);
        std::vector<std::array<Id, 7>> result(q);
        for (Id i = 0; i < N; ++i)
            if (words[i] >= 0) {
                auto &r = result[words[i]];
                ++r[0];
                bool high = __builtin_popcountll(s.rows[i].parity) >= s.k;
                r[1] += high;
                for (int k = 0; k < 3; ++k)
                    r[k + 2] += (pass[i] >> k) & 1;
                r[5] += pass[i] == 7;
                r[6] += pass[i] == 7 && high;
            }
        for (int x = 0; x < q; ++x) {
            std::cout << s.m << ',' << j << ',' << x;
            for (auto z : result[x])
                std::cout << ',' << z;
            std::cout << '\n';
        }
    }
    std::cout.flush();
}
} // namespace
int main() {
    std::cout << "m,block,word,n,high,initial,middle,terminal,all_three,high_three\n";
    Shell s{};
    U threshold;
    while (std::cin >> threshold >> s.m >> s.k >> s.start_radius >> s.end_radius) {
        if (s.m < 8 || s.m > 31)
            return 1;
        for (int i = 1; i <= s.m; ++i)
            s.power[i] = 3 * s.power[i - 1];
        for (int i = 1; i <= 2 * s.m; ++i)
            if (!(std::cin >> s.need[i]))
                return 1;
        s.rows.clear();
        s.high = 0;
        s.visit(0, 0, 0, 0);
        scan(s, threshold);
    }
}
