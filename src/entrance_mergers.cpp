// Enumerate first mergers of two surviving parity addresses at equal weight.
// Arithmetic of the cuts uses a common denominator 3^T throughout.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
using I = __int128;
using U = std::uint64_t;
constexpr int max_t = 50;
int T, need[51], last[51];
I three[51], bound[51][51][51];
U count_by_time[51], nodes[51], minimum[51], residues[256];
int common_bits = max_t;
U first = 0;
constexpr I impossible = -(I(1) << 100);

void init() {
    three[0] = 1;
    for (int r = 1; r <= T; ++r)
        three[r] = three[r - 1] * 3;
    for (int r = 0; r <= T; ++r) {
        minimum[r] = U(1) << T;
        while (three[need[r]] < (I(1) << r))
            ++need[r];
        while ((I(2) << last[r]) <= three[r])
            ++last[r];
    }
    for (int r = 0; r <= T; ++r) {
        for (int a = need[r]; a <= r; ++a) {
            for (int b = need[r]; b <= r; ++b) {
                I best = impossible;
                for (int u = std::max({a, b, need[T]}); u <= T - r + std::min(a, b); ++u) {
                    I s = 0;
                    for (int k = a; k < u; ++k)
                        s += three[T - k - 1] << std::min(last[k], T - u + k);
                    for (int k = b; k < u; ++k)
                        s -= three[T - k - 1] << (r + k - b);
                    best = std::max(best, s);
                }
                bound[r][a][b] = best;
            }
        }
    }
    if (bound[0][0][0] >= 8 * three[T])
        throw std::logic_error("the possible gap is no longer unique");
}

// x = T^r(n), y = T^r(n+4), e = 3^T times (4 + error_y - error_x).
void search(int r, int a, int b, U n, I x, I y, I e) {
    ++nodes[r];
    if (e > bound[r][a][b])
        return;
    if (a == b && x == y) {
        if (e != 0)
            throw std::logic_error("error identity");
        if (!first)
            first = n;
        if (first != n)
            common_bits = std::min(common_bits, __builtin_ctzll(first ^ n));
        common_bits = std::min(r, common_bits);
        ++count_by_time[r];
        ++residues[n & 255];
        minimum[r] = std::min(minimum[r], n);
        return;
    }
    if (r == T)
        return;
    for (int j = 0; j < 2; ++j) {
        I z = x + j * three[a], w = y + j * three[b];
        int p = z & 1, q = w & 1;
        if (std::min(a + p, b + q) < need[r + 1])
            continue;
        I f = e;
        if (p)
            f -= three[T - a - 1] << r;
        if (q)
            f += three[T - b - 1] << r;
        search(r + 1, a + p, b + q, n + (U(j) << r), (p ? 3 * z + 1 : z) / 2,
               (q ? 3 * w + 1 : w) / 2, f);
    }
}

int main(int argc, char **argv) {
    T = argc == 2 ? std::stoi(argv[1]) : max_t;
    if (T < 8 || T > max_t)
        return 1;
    init();
    search(0, 0, 0, 0, 0, 4, 4 * three[T]);
    std::cout << "time,addresses,least,visited\n";
    for (int i = 0; i <= T; ++i)
        std::cout << i << ',' << count_by_time[i] << ',' << (count_by_time[i] ? minimum[i] : 0)
                  << ',' << nodes[i] << '\n';
    std::cerr << "Common bits " << common_bits << " first " << first << "\n";
    for (int i = 0; i < 256; ++i)
        if (residues[i])
            std::cerr << i << ' ' << residues[i] << '\n';
}
