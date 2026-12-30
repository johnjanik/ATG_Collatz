// Exhaust H on even shells. Preserve the input, all three boundary states,
// and every continuation letter. Only the final comparison uses masks.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
using U = std::uint64_t;
using Big = unsigned __int128;
constexpr int Max = 34;
struct Row {
    Big end;
    U n, middle, low, high;
    Big cut;
    int v, a, w;
    U key;
};
std::vector<Row> rows;
int m, need[2 * Max + 1], floor_at[2 * Max + 1], tail;
U power[Max + 1], eligible;
U hist[Max + 1][Max + 1][Max + 1][2];

void visit(int t, int v, U n, U y) {
    // For the t-bit input n, y = T^t(n). A lift changes y by 3^v.
    if (t < m) {
        for (int p = 0; p < 2; ++p) {
            if (v + p < need[t + 1]) continue;
            U bit = (y & 1) ^ p, u = y + bit * power[v];
            visit(t + 1, v + p, n + (bit << t), p ? (3 * u + 1) >> 1 : u >> 1);
        }
        return;
    }
    n += U(1) << m;
    Big x = y + power[v];
    // T^t(n)+1 <= (3/2)^t (n+1) < 2^115 for m<=34 and t<=4m.
    for (int i = m + 1; i <= 2 * m; ++i) {
        int p = x & 1;
        v += p;
        if (v < need[i]) return;
        x = p ? (3 * x + 1) >> 1 : x >> 1;
    }
    if (5 * v >= 7 * m) return;
    ++eligible;
    // The survival and weight bounds give x < 2^(1.22m+3) here.
    Row a{};
    a.n = n;
    a.middle = U(x);
    a.v = v;
    for (int i = 0; i < 2 * m; ++i) {
        U p = x & 1;
        (i & 1 ? a.high : a.low) |= p << (i / 2);
        a.w += p;
        if (v + a.w < floor_at[i + 1]) return;
        x = p ? (3 * x + 1) >> 1 : x >> 1;
        if (i + 1 == m) {
            a.cut = x;
            a.a = a.w;
        }
    }
    if (a.w < tail) return;
    a.end = x;
    rows.push_back(a);
}

void measure(int e) {
    int M = e == 0 ? 1 : e == 1 ? 6 : 36;
    for (auto &a : rows) {
        U k = (a.v * 80 + a.a) * 80 + a.w;
        for (Big x : {Big(a.n), Big(a.middle), a.cut, a.end})
            k = M * k + U(x % M);
        a.key = k;
    }
    std::sort(rows.begin(), rows.end(), [](const Row &a, const Row &b) {
        return a.key < b.key;
    });
    int b = (m + 19) / 20;
    U cells = 0, largest = 0, active = 0;
    for (U first = 0; first < rows.size();) {
        U last = first + 1;
        while (last < rows.size() && rows[last].key == rows[first].key) ++last;
        ++cells;
        largest = std::max(largest, last - first);
        active += last - first > 1;
        for (U i = first; i < last; ++i) {
            auto &x = rows[i];
            for (U j = first; j < i; ++j) {
                auto &y = rows[j];
                U match = ~((x.low ^ y.low) | (x.high ^ y.high)) & ((U(1) << m) - 1);
                int c = __builtin_popcountll(match);
                auto &h = hist[c];
                int same = x.end == y.end;
                ++h[m][m][same]; // All unordered, distinct-start pairs.
                for (U v = match; v; v &= v - 1) {
                    int a = __builtin_ctzll(v);
                    if (b == 1) ++h[a][m][same];
                    else for (U u = v & (v - 1); u; u &= u - 1)
                        ++h[a][__builtin_ctzll(u)][same];
                }
            }
        }
        first = last;
    }
    std::cout << "H " << m << ' ' << e << ' ' << eligible << ' ' << rows.size()
              << ' ' << cells << ' ' << active << ' ' << largest << '\n';
    for (int c = 0; c <= m; ++c)
        for (int i = 0; i <= m; ++i)
            for (int j = 0; j <= m; ++j) {
                auto &h = hist[c][i][j];
                if (h[0] || h[1])
                    std::cout << "C " << m << ' ' << e << ' ' << c << ' '
                              << i << ' ' << j << ' ' << h[0] << ' ' << h[1] << '\n';
                h[0] = h[1] = 0;
            }
    std::cout.flush();
}
} // namespace

int main() {
    power[0] = 1;
    for (int i = 1; i <= Max; ++i) power[i] = power[i - 1] * 3;
    while (std::cin >> m >> tail) {
        if (m < 10 || m % 2 || m > Max) return 1;
        for (int i = 1; i <= 2 * m; ++i)
            if (!(std::cin >> need[i] >> floor_at[i])) return 1;
        eligible = 0;
        rows.clear();
        visit(0, 0, 0, 0);
        for (int e = (m > 24); e <= 2; ++e) measure(e);
    }
}
