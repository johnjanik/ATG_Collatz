// Exact counts on rows supplied by scatter.py. Each bit of the agreement
// mask tests both parities of an aligned letter on a single ordered pair.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
using U = std::uint64_t;
using Word = unsigned __int128;
constexpr int Max = 126, K = 7;
struct Row {
    Word low, high;
    int end, pass;
};
using Pair = std::array<U, 2>;
using Tally = std::array<U, 4>;
U choose[Max + 1][K + 1];
Pair splits[Max][K + 1];
Tally runs[K + 1];
int m, k;
std::vector<int> order, rankof;
unsigned count(Word w) { return __builtin_popcountll(w) + __builtin_popcountll(w >> 64); }
int trailing(Word w) { return U(w) ? __builtin_ctzll(w) : 64 + __builtin_ctzll(w >> 64); }

void add(const Row &a, const Row &b, U factor) {
    Word agree = ~((a.low ^ b.low) | (a.high ^ b.high)) & ((Word(1) << m) - 1);
    int c = count(agree);
    if (c < k) return;
    int same = a.end == b.end;
    bool heavy = a.pass && b.pass;
    // For every nonempty fixed prefix that matches, sum over all remaining
    // k-r positions. The empty prefix has the same answer at every start.
    splits[0][0][same] += factor * choose[c][k];
    for (Word v = agree; v; v &= v - 1) {
        int start = rankof[trailing(v)];
        for (int r = 1; r <= k; ++r) {
            if (r > 1 && !(agree & (Word(1) << order[start + r - 1]))) break;
            splits[start][r][same] += factor * choose[c - r][k - r];
        }
    }
    // For a run with length l there are binom(l,i) ways to select i
    // letters, hitting exactly one new run whenever i is positive.
    U dp[K + 1][K + 1] = {};
    dp[0][0] = 1;
    int degree = 0;
    while (agree) {
        agree >>= trailing(agree);
        int len = trailing(~agree);
        agree >>= len;
        for (int i = std::min(degree, k - 1); i >= 0; --i) {
            for (int j = 0; j <= i; ++j) {
                if (!dp[i][j]) continue;
                for (int t = 1; t <= std::min(len, k - i); ++t)
                    dp[i + t][j + 1] += dp[i][j] * choose[len][t];
            }
        }
        degree += len;
    }
    for (int h = 1; h <= k; ++h) {
        U value = factor * dp[k][h];
        runs[h][0] += value;
        if (same) runs[h][1] += value;
        if (heavy) runs[h][2] += value;
        if (heavy && same) runs[h][3] += value;
    }
}
} // namespace
int main() {
    int sample, n;
    if (!(std::cin >> m >> k >> sample >> n) || m < 1 || m > Max || k < 1 ||
        k > std::min(K, m) || n < 0 || n > 20000)
        return 1;
    for (int i = 0; i <= m; ++i) {
        choose[i][0] = 1;
        for (int j = 1; j <= std::min(i, K); ++j)
            choose[i][j] = choose[i - 1][j - 1] + choose[i - 1][j];
    }
    // Read down columns after writing in rows of 25. Duplicate the
    // start of this cyclic order for windows across the last position.
    for (int h = 0; h < 25; ++h)
        for (int i = h; i < m; i += 25)
            order.push_back(i);
    rankof.resize(m);
    for (int i = 0; i < m; ++i)
        rankof[order[i]] = i;
    for (int i = 0; i < k; ++i)
        order.push_back(order[i]);
    std::vector<Row> rows(n);
    for (auto &r : rows) {
        U a, b, c, d;
        if (!(std::cin >> a >> b >> c >> d >> r.end >> r.pass)) return 1;
        r.low = (Word(a) << 64) | b;
        r.high = (Word(c) << 64) | d;
    }
    if (Word(n) * n * choose[m][k] > ~U(0)) return 1;
    for (int i = 0; i < n; ++i) {
        if (!sample) add(rows[i], rows[i], 1);
        for (int j = 0; j < i; ++j)
            add(rows[i], rows[j], 2);
    }
    for (int h = 1; h <= k; ++h) {
        std::cout << "H " << h;
        for (U v : runs[h])
            std::cout << " " << v;
        std::cout << "\n";
    }
    for (int start = 0; start < m; ++start) {
        for (int r = 0; r <= k; ++r) {
            auto t = splits[r ? start : 0][r];
            std::cout << "P " << start << " " << r << " " << t[0] + t[1] << " " << t[1] << "\n";
        }
    }
}
