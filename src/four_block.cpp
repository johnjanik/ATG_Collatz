// Genuine shortcut prefixes in [2^m,2^(m+1)). The Python driver supplies
// two tables of exact thresholds. No randomness enters the continuation.
#include <cstdint>
#include <iostream>

using U = std::uint64_t;
using Big = unsigned __int128;
constexpr int limit = 34;
int m, required[4 * limit + 1], future[limit + 1];
U power3[limit + 1];
U one, two[2 * limit + 1], three[2 * limit + 1], four[2 * limit + 1];
U heavy[2 * limit + 1], steps[2 * limit][2 * limit][2];

// For the implicit t-bit address a, y = T^t(a) and r counts odd inputs.
// At t=m, set the next bit to 1 and all higher bits to zero, permanently.
void extend(int t, int r, U y) {
    if (t < m) {
        for (int parity = 0; parity <= 1; ++parity) {
            if (r + parity < required[t + 1]) continue;
            U digit = (y & 1) ^ parity;
            U lifted = y + digit * power3[r];
            extend(t + 1, r + parity, parity ? (3 * lifted + 1) / 2 : lifted / 2);
        }
        return;
    }
    ++one;
    Big x = y + power3[r];
    for (int j = m + 1; j <= 2 * m; ++j) {
        int odd = x & 1;
        r += odd;
        if (r < required[j]) return;
        x = odd ? (3 * x + 1) / 2 : x / 2;
    }
    ++two[r];
    int extra = 0;
    bool survives = true;
    const bool low = 5 * r < 7 * m;
    // Continue after a failed prefix for the final-weight test, even through 1.
    // T^j(n)+1 <= (3/2)^j * (n+1) < 2^115 for m<=34, j<=4m.
    for (int j = 0; j < 2 * m; ++j) {
        int odd = x & 1;
        if (low) ++steps[j][extra][odd];
        extra += odd;
        if (r + extra < required[2 * m + j + 1]) survives = false;
        x = odd ? (3 * x + 1) / 2 : x / 2;
        if (j + 1 == m && survives) ++three[r];
    }
    four[r] += survives;
    heavy[r] += (extra >= future[m]);
}

int main() {
    int top;
    if (!(std::cin >> top) || top < 8 || top > limit) return 1;
    for (int j = 1; j <= 4 * top; ++j)
        if (!(std::cin >> required[j])) return 1;
    for (int j = 1; j <= top; ++j)
        if (!(std::cin >> future[j])) return 1;
    power3[0] = 1;
    for (int j = 1; j <= top; ++j) power3[j] = 3 * power3[j - 1];
    for (m = 8; m <= top; ++m) {
        one = 0;
        extend(0, 0, 0);
        std::cout << m << " 0 " << one << " 0 0 0\n";
        for (int r = 1; r <= 2 * m; ++r) {
            if (two[r]) std::cout << m << ' ' << r << ' ' << two[r] << ' '
                                  << three[r] << ' ' << four[r] << ' ' << heavy[r] << '\n';
            two[r] = three[r] = four[r] = heavy[r] = 0;
        }
        // Negative row numbers -(j+1) give even/odd counts by current weight.
        for (int j = 0; j < 2 * m; ++j) {
            std::cout << m << ' ' << -j - 1;
            for (int a = 0; a <= j; ++a) {
                auto &counts = steps[j][a];
                std::cout << ' ' << counts[0] << ' ' << counts[1];
                counts[0] = counts[1] = 0;
            }
            std::cout << '\n';
        }
    }
}
