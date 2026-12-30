// Worst even-step cost for an inverse block on every ternary unit.
// At i odd and e even inversions the remaining modulus is 3^(h-i+closed).
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using Bytes = std::vector<unsigned char>;
constexpr int inf = 255;

void cover(int h, int closed, int relaxed) {
    int limit = 4 * h + 2;
    // Initial slack relaxed*(log2(3)-1). At a cut after i odd
    // inversions we need e >= ceil((i-relaxed)*(log2(3)-1)).
    auto minimum = [relaxed](int i) {
        int e = 0;
        std::uint64_t a = 1, b = 1;
        for (int j = relaxed; j < i; ++j) {
            a *= 3;
            b *= 2;
        }
        while (b < a) {
            ++e;
            b *= 2;
        }
        return e;
    };
    int mod = closed ? 3 : 1;
    std::vector<Bytes> next(limit + 1);
    for (int e = 0; e <= limit; ++e) {
        next[e].assign(mod, e >= minimum(h) ? e : inf);
        if (closed)
            next[e][0] = inf;
    }
    for (int i = h - 1; i >= 0; --i) {
        mod *= 3;
        std::vector<Bytes> cur(limit + 1);
        Bytes dead(mod, inf);
        for (int e = limit; e >= 0; --e) {
            auto &now = cur[e];
            now.resize(mod);
            if (e < minimum(i)) {
                std::fill(now.begin(), now.end(), inf);
                continue;
            }
            const auto &even = e == limit ? dead : cur[e + 1];
            for (int x = 0; x < mod; ++x)
                now[x] = even[2 * x < mod ? 2 * x : 2 * x - mod];
            const auto &odd = next[e];
            for (int x = 2; x < mod; x += 3) {
                int z = 2 * x - 1;
                now[x] = std::min(now[x], odd[(z < mod ? z : z - mod) / 3]);
            }
            if (i == 0 && e < limit)
                Bytes().swap(cur[e + 1]);
        }
        next = std::move(cur);
    }
    int cost = 0, bad = 0, first = 0;
    for (int x = 0; x < mod; ++x) {
        int v = next[0][x];
        if (x % 3 == 0) {
            if (v != inf)
                throw std::logic_error("multiple of three");
            continue;
        }
        if (v > cost) {
            cost = v;
            bad = 0;
            first = x;
        }
        if (v == cost)
            ++bad;
    }
    if (cost == inf)
        throw std::logic_error("increase budget");
    std::cout << h << ',' << closed << ',' << relaxed << ',' << mod << ',' << cost << ',' << bad
              << ',' << first << '\n';
}
// An independent calculation without the survival floor. Sweep the units in
// reverse doubling order. One lap seeds the cost through the wraparound,
// the second gives the minimum over all possible first odd inversions.
void cyclic_cost() {
    Bytes prev{inf, 0, 0};
    int mod = 3;
    for (int h = 1; h <= 17; ++h) {
        mod *= 3;
        Bytes now(mod, inf);
        int x = 1, c = inf, worst = 0, bad = 0, least = mod;
        for (int lap = 0; lap < 2; ++lap) {
            for (int j = 0; j < 2 * (mod / 3); ++j) {
                x = (x + (x & 1) * mod) / 2;
                c = std::min(c + 1, inf);
                if (x % 3 == 2) {
                    int y = 2 * x - 1;
                    c = std::min(c, int(prev[(y < mod ? y : y - mod) / 3]));
                }
                if (lap) {
                    if (c >= inf || now[x] != inf)
                        throw std::logic_error("missing or repeated unit");
                    now[x] = c;
                    if (c > worst) {
                        worst = c;
                        bad = 0;
                        least = mod;
                    }
                    if (c == worst) {
                        ++bad;
                        least = std::min(least, x);
                    }
                }
            }
            if (x != 1)
                throw std::logic_error("unit cycle");
        }
        // Check the Bellman equation separately in increasing residue order.
        for (int r = 1; r < mod; ++r) {
            if (r % 3 == 0)
                continue;
            int value = 1 + now[(2 * r) % mod];
            if (r % 3 == 2)
                value = std::min(value, int(prev[((2 * r - 1) / 3) % (mod / 3)]));
            if (value != now[r])
                throw std::logic_error("minimum cost identity");
        }
        std::cout << h << ",1," << h << ',' << mod << ',' << worst << ',' << bad << ',' << least
                  << std::endl;
        prev = std::move(now);
    }
}

int main(int argc, char **argv) {
    std::cout << "h,closed,relaxed,modulus,max_even,attainers,least\n";
    if (argc == 2 && std::string(argv[1]) == "--cyclic") {
        cyclic_cost();
        return 0;
    }
    if (argc != 1)
        return 1;
    for (int h = 1; h <= 14; ++h) {
        cover(h, 0, 0);
        cover(h, 1, 0);
        if (h <= 7)
            cover(h, 0, 1);
        cover(h, 1, h);
    }
}
