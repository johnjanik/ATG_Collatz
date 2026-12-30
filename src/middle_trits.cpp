// Exhaustive positive-shell and middle-interval census for the trit experiment.
// One continuation per integer, even if several pasts reach it.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using U = std::uint64_t;
using Wide = unsigned __int128;
constexpr int block = 12;
constexpr int size = 1 << block;
constexpr int max_m = 24;
int m, tail, need[2 * max_m + 1], barrier[2 * max_m + 1];
U pow3[2 * max_m + 1];
struct Jump {
    U end, slope;
    int odd, minimum;
};
Jump jump[4][size];

void prepare() {
    // At an offset t, a 12-bit residue fixes all local parities.
    // minimum is the least *total* incoming odd count that clears every floor.
    for (int t = 0; t < 2 * m; t += block) {
        for (int i = 0; i < size; ++i) {
            U y = i;
            int n = 0, required = 0;
            for (int j = 1; j <= block && t + j <= 2 * m; ++j) {
                int d = y & 1;
                n += d;
                y = d ? (3 * y + 1) >> 1 : y >> 1;
                required = std::max(required, barrier[t + j] - n);
            }
            // A short final block only needs its weights, never its endpoint.
            jump[t / block][i] = {y, pow3[n], n, required};
        }
    }
}

bool accepts(U y, int v) {
    // y < 2^33 here. Even (3/2)^48 * (y+1) is below 2^62.
    int w = 0;
    for (int t = 0; t < 2 * m; t += block) {
        const Jump &j = jump[t / block][y & (size - 1)];
        if (v + w < j.minimum) return false;
        w += j.odd;
        if (t + block < 2 * m) y = j.end + j.slope * (y >> block);
    }
    return w >= tail;
}

void census() {
    U Q = U(1) << m;
    std::vector<U> starts[2 * max_m + 1];
    for (U n = Q; n < 2 * Q; ++n) {
        U x = n;
        int v = 0;
        for (int t = 1; t <= 2 * m; ++t) {
            int d = x & 1;
            v += d;
            if (v < need[t] || 5 * v >= 7 * m) break;
            x = d ? (3 * x + 1) >> 1 : x >> 1;
            if (t == 2 * m) {
                starts[v].push_back(x);
                std::cout << "P " << m << ' ' << v << ' ' << n << ' ' << x << '\n';
            }
        }
    }
    prepare();
    for (int v = 0; v <= 2 * m; ++v) {
        if (starts[v].empty()) continue;
        U lo = (pow3[v] + Q - 1) / Q;
        U hi = Wide(pow3[v]) * (3 * (2 * Q - 1) + v) / (3 * Q * Q);
        U width = hi - lo + 1;
        // At m<=24 width is below 2^29. Count downwards by combining
        // residue classes of y-lo. Emit all cells with a genuine past.
        std::vector<std::uint32_t> count(width);
        for (U i = 0; i < width; ++i) count[i] = accepts(lo + i, v);
        int a = 0;
        while (pow3[a] < width) ++a;
        for (; a >= 0; --a) {
            std::vector<U> present;
            for (U y : starts[v]) present.push_back((y - lo) % pow3[a]);
            std::sort(present.begin(), present.end());
            present.erase(std::unique(present.begin(), present.end()), present.end());
            for (U r : present)
                std::cout << "C " << m << ' ' << v << ' ' << a << ' ' << r
                          << ' ' << count[r] << '\n';
            if (!a) break;
            U step = pow3[a - 1], length = count.size();
            for (U i = step; i < length; ++i) count[i % step] += count[i];
            count.resize(step);
        }
    }
    std::cout.flush();
}

int main() {
    pow3[0] = 1;
    for (int i = 1; i <= 40; ++i) pow3[i] = 3 * pow3[i - 1];
    while (std::cin >> m >> tail) {
        if (m < 10 || m > max_m) return 1;
        for (int t = 1; t <= 2 * m; ++t)
            if (!(std::cin >> need[t] >> barrier[t])) return 1;
        census();
    }
}
